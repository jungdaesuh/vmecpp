// SPDX-FileCopyrightText: 2024-present Proxima Fusion GmbH
// <info@proximafusion.com>
//
// SPDX-License-Identifier: MIT
#include "vmecpp/vmec/ideal_mhd_model/fft_toroidal.h"

#ifdef VMECPP_USE_POCKETFFT
// Must precede the PocketFFT include: no nested OpenMP threads, no threading
// runtime dependency. All transforms are strictly IEEE-754 FP64.
#define POCKETFFT_NO_MULTITHREADING
#include "pocketfft_hdronly.h"
#else
// Without PocketFFT the constructor leaves plan_ == nullptr, so
// kernels_available() is false and ideal_mhd_model.cc falls back to the
// partial-DFT path. A complete empty stub still lets the unique_ptr member
// destructor compile without the real header.
namespace pocketfft {
namespace detail {
template <typename T0>
class pocketfft_r {};
}  // namespace detail
}  // namespace pocketfft
#endif

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "absl/algorithm/container.h"
#include "vmecpp/vmec/radial_partitioning/radial_partitioning.h"

namespace vmecpp {
namespace {

using Cd = std::complex<double>;
using RowMatrixXd = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic,
                                  Eigen::RowMajor>;

// ---------------------------------------------------------------------------
// Half-spectrum packing. The c2r input is X[nhalf, n_batch], row-major. X is
// zeroed once up front, so each slot only visits the modes it actually packs.
// ---------------------------------------------------------------------------
enum class SpecKind { kDct, kDst, kDctDeriv, kDstDeriv };

template <SpecKind kKind, bool kNegate>
inline void PackSlot(const double* __restrict__ spec,
                     const double* __restrict__ nscale, int ntor, int nZeta,
                     int nfp, int nhalf, int n_batch, int col,
                     Cd* __restrict__ X) {
  const bool even = (nZeta % 2 == 0);
  constexpr double kSign = kNegate ? -1.0 : 1.0;
  if constexpr (kKind == SpecKind::kDct) {
    X[col] = Cd(kSign * spec[0] * nscale[0], 0.0);
  }
  const int nmax = std::min(ntor, nhalf - 1);
  for (int n = 1; n <= nmax; ++n) {
    Cd* xn = X + static_cast<Eigen::Index>(n) * n_batch + col;
    const bool nyquist = even && (2 * n == nZeta);
    const double w = nyquist ? 1.0 : 0.5;
    const double a = kSign * spec[n] * nscale[n];
    if constexpr (kKind == SpecKind::kDct) {
      *xn = Cd(w * a, 0.0);
    } else if constexpr (kKind == SpecKind::kDst) {
      if (!nyquist) *xn = Cd(0.0, -0.5 * a);
    } else if constexpr (kKind == SpecKind::kDctDeriv) {
      if (!nyquist) *xn = Cd(0.0, 0.5 * a * (n * nfp));
    } else {
      *xn = Cd(w * a * (n * nfp), 0.0);
    }
  }
}

// ---------------------------------------------------------------------------
// GEMM-poloidal helpers. The batched FFT output is [K, n_batch]; every
// quantity occupies 2*M consecutive columns ordered [X_j, Y_j] so that the
// K x 2M slice times B[2M, L] is exactly X*cos + Y*sin.
// ---------------------------------------------------------------------------
struct PoloidalBasis {
  // [2M, L] RowMajor: top M rows cos, bottom M rows sin (or mum variants).
  RowMatrixXd cs;          // cosmu / sinmu
  RowMatrixXd cs_xmpq;     // xmpq * (cosmu / sinmu)
  RowMatrixXd cm;          // cosmum / sinmum
  RowMatrixXd cm_swapped;  // sinmum / cosmum
};

void BuildBasis(const FourierBasisFastPoloidal& fb, const Sizes& s,
                const Eigen::VectorXd& xmpq, const int* modes, int M,
                PoloidalBasis& b) {
  const int L = s.nThetaReduced;
  b.cs.resize(2 * M, L);
  b.cs_xmpq.resize(2 * M, L);
  b.cm.resize(2 * M, L);
  b.cm_swapped.resize(2 * M, L);
  for (int j = 0; j < M; ++j) {
    const int m = modes[j];
    const double xm = xmpq[m];
    const int off = m * L;
    for (int l = 0; l < L; ++l) {
      const double c = fb.cosmu[off + l];
      const double sn = fb.sinmu[off + l];
      b.cs(j, l) = c;
      b.cs(M + j, l) = sn;
      b.cs_xmpq(j, l) = xm * c;
      b.cs_xmpq(M + j, l) = xm * sn;
      const double cm = fb.cosmum[off + l];
      const double sm = fb.sinmum[off + l];
      b.cm(j, l) = cm;
      b.cm(M + j, l) = sm;
      b.cm_swapped(j, l) = sm;
      b.cm_swapped(M + j, l) = cm;
    }
  }
}

}  // namespace

// ---------------------------------------------------------------------------
// ToroidalFftPlans
// ---------------------------------------------------------------------------

ToroidalFftPlans::ToroidalFftPlans(int n_in, int nfp_in, int mpol_in)
    : n(n_in), nhalf(n_in / 2 + 1), nfp(nfp_in), mpol(mpol_in) {
#ifdef VMECPP_USE_POCKETFFT
  if (n >= 2) {
    plan_ = std::make_unique<pocketfft::detail::pocketfft_r<double>>(
        static_cast<size_t>(n));
  }
#endif
}

ToroidalFftPlans::~ToroidalFftPlans() = default;

#ifdef VMECPP_USE_POCKETFFT
namespace {
using Vd = pocketfft::detail::vtype_t<double>;

template <typename Plan>
void BatchC2RImpl(const Plan& plan, const Cd* X, double* out, int n, int nhalf,
                  int n_batch) {
  const int vlen = static_cast<int>(pocketfft::detail::VLEN<double>::val);
  thread_local std::vector<double> scalar;
  thread_local std::vector<Vd> vec;
  if (static_cast<int>(scalar.size()) < n) scalar.resize(n);
  if (static_cast<int>(vec.size()) < n) vec.resize(n);
  int j0 = 0;
  for (; j0 + vlen <= n_batch; j0 += vlen) {
    vec[0][0] = 0.0;
    for (int j = 0; j < vlen; ++j) {
      vec[0][j] = X[j0 + j].real();
    }
    const bool even_n = (n % 2 == 0);
    const int ilast = even_n ? nhalf - 1 : nhalf;
    for (int i = 1; i < ilast; ++i) {
      const Cd* x = X + static_cast<Eigen::Index>(i) * n_batch + j0;
      Vd& a = vec[2 * i - 1];
      Vd& b = vec[2 * i];
      for (int j = 0; j < vlen; ++j) {
        a[j] = x[j].real();
        b[j] = x[j].imag();
      }
    }
    if (even_n && n >= 2) {
      const Cd* x = X + static_cast<Eigen::Index>(nhalf - 1) * n_batch + j0;
      for (int j = 0; j < vlen; ++j) {
        vec[n - 1][j] = x[j].real();
      }
    }
    plan.exec(vec.data(), 1.0, false);
    for (int k = 0; k < n; ++k) {
      double* d = out + static_cast<Eigen::Index>(k) * n_batch + j0;
      for (int j = 0; j < vlen; ++j) {
        d[j] = vec[k][j];
      }
    }
  }
  for (; j0 < n_batch; ++j0) {
    scalar[0] = X[j0].real();
    const bool even_n = (n % 2 == 0);
    const int ilast = even_n ? nhalf - 1 : nhalf;
    for (int i = 1; i < ilast; ++i) {
      const Cd x = X[static_cast<Eigen::Index>(i) * n_batch + j0];
      scalar[2 * i - 1] = x.real();
      scalar[2 * i] = x.imag();
    }
    if (even_n && n >= 2) {
      scalar[n - 1] =
          X[static_cast<Eigen::Index>(nhalf - 1) * n_batch + j0].real();
    }
    plan.exec(scalar.data(), 1.0, false);
    for (int k = 0; k < n; ++k) {
      out[static_cast<Eigen::Index>(k) * n_batch + j0] = scalar[k];
    }
  }
}

template <typename Plan>
void BatchR2CImpl(const Plan& plan, const double* in, Cd* out, int n, int nhalf,
                  int n_batch) {
  const int vlen = static_cast<int>(pocketfft::detail::VLEN<double>::val);
  thread_local std::vector<double> scalar;
  thread_local std::vector<Vd> vec;
  if (static_cast<int>(scalar.size()) < n) scalar.resize(n);
  if (static_cast<int>(vec.size()) < n) vec.resize(n);
  int j0 = 0;
  for (; j0 + vlen <= n_batch; j0 += vlen) {
    for (int k = 0; k < n; ++k) {
      const double* src = in + static_cast<Eigen::Index>(k) * n_batch + j0;
      for (int j = 0; j < vlen; ++j) {
        vec[k][j] = src[j];
      }
    }
    plan.exec(vec.data(), 1.0, true);
    for (int i = 0; i < nhalf; ++i) {
      Cd* d = out + static_cast<Eigen::Index>(i) * n_batch + j0;
      if (i == 0) {
        for (int j = 0; j < vlen; ++j) d[j] = Cd(vec[0][j], 0.0);
      } else if (i == nhalf - 1 && n % 2 == 0) {
        for (int j = 0; j < vlen; ++j) d[j] = Cd(vec[n - 1][j], 0.0);
      } else {
        for (int j = 0; j < vlen; ++j)
          d[j] = Cd(vec[2 * i - 1][j], vec[2 * i][j]);
      }
    }
  }
  for (; j0 < n_batch; ++j0) {
    for (int k = 0; k < n; ++k) {
      scalar[k] = in[static_cast<Eigen::Index>(k) * n_batch + j0];
    }
    plan.exec(scalar.data(), 1.0, true);
    out[j0] = Cd(scalar[0], 0.0);
    for (int i = 1; i < nhalf; ++i) {
      Cd* d = out + static_cast<Eigen::Index>(i) * n_batch + j0;
      if (i == nhalf - 1 && n % 2 == 0) {
        *d = Cd(scalar[n - 1], 0.0);
      } else {
        *d = Cd(scalar[2 * i - 1], scalar[2 * i]);
      }
    }
  }
}
}  // namespace
#endif  // VMECPP_USE_POCKETFFT

void ToroidalFftPlans::ExecBatchedC2R(const Cd* X, double* out,
                                      int n_batch) const {
#ifdef VMECPP_USE_POCKETFFT
  BatchC2RImpl(*plan_, X, out, n, nhalf, n_batch);
#else
  (void)X;
  (void)out;
  (void)n_batch;
  // Never reached: kernels_available() is false without PocketFFT.
  std::abort();
#endif
}

void ToroidalFftPlans::ExecBatchedR2C(const double* in, Cd* out,
                                      int n_batch) const {
#ifdef VMECPP_USE_POCKETFFT
  BatchR2CImpl(*plan_, in, out, n, nhalf, n_batch);
#else
  (void)in;
  (void)out;
  (void)n_batch;
  // Never reached: kernels_available() is false without PocketFFT.
  std::abort();
#endif
}

// ---------------------------------------------------------------------------
// FourierToReal (synthesis), symmetric and asymmetric
// ---------------------------------------------------------------------------

namespace {

// Shared driver: `asym` selects the cos<->sin mirror. Every unique toroidal
// spectrum is packed once (12 per mode), transformed by one batched C2R, then
// the poloidal synthesis is two stacked GEMMs per parity.
void FourierToRealFftImpl(const FourierGeometry& physical_x,
                          const Eigen::VectorXd& xmpq,
                          const RadialPartitioning& r, const Sizes& s,
                          const RadialProfiles& rp,
                          const FourierBasisFastPoloidal& fb,
                          const ToroidalFftPlans& plans, RealSpaceGeometry& g,
                          bool asym) {
  const int nsMinF1 = r.nsMinF1;
  const int nsMinF = r.nsMinF;
  const int ntor = s.ntor;
  const int nhalf = plans.nhalf;
  const int nfp = plans.nfp;
  const int nZeta = s.nZeta;
  const int L = s.nThetaReduced;
  const int stride = s.nThetaEff;
  const int K = nZeta;
  const int mpol = s.mpol;
  const int ne = (mpol + 1) / 2;
  const int no = mpol / 2;

  // In the standard packed case every element of all 18 geometry arrays is
  // overwritten by the synthesis below, so the 18 full-array clears (and their
  // memory traffic) are redundant. Keep them for padded / mpol == 1 layouts.
  const bool full_overwrite = (stride == L && ne > 0 && no > 0);
  if (!full_overwrite) {
    absl::c_fill(g.r1_e, 0);
    absl::c_fill(g.r1_o, 0);
    absl::c_fill(g.ru_e, 0);
    absl::c_fill(g.ru_o, 0);
    absl::c_fill(g.rv_e, 0);
    absl::c_fill(g.rv_o, 0);
    absl::c_fill(g.z1_e, 0);
    absl::c_fill(g.z1_o, 0);
    absl::c_fill(g.zu_e, 0);
    absl::c_fill(g.zu_o, 0);
    absl::c_fill(g.zv_e, 0);
    absl::c_fill(g.zv_o, 0);
    absl::c_fill(g.lu_e, 0);
    absl::c_fill(g.lu_o, 0);
    absl::c_fill(g.lv_e, 0);
    absl::c_fill(g.lv_o, 0);
    absl::c_fill(g.rCon, 0);
    absl::c_fill(g.zCon, 0);
  }

  thread_local std::vector<int> even_modes, odd_modes;
  thread_local PoloidalBasis be, bo;
  thread_local RowMatrixXd Ctmp;
  thread_local std::vector<Cd> Xbuf;
  thread_local std::vector<double> Ybuf;

  even_modes.resize(ne);
  odd_modes.resize(no);
  for (int j = 0; j < ne; ++j) even_modes[j] = 2 * j;
  for (int j = 0; j < no; ++j) odd_modes[j] = 2 * j + 1;
  if (ne > 0) BuildBasis(fb, s, xmpq, even_modes.data(), ne, be);
  if (no > 0) BuildBasis(fb, s, xmpq, odd_modes.data(), no, bo);

  const int maxM = std::max(ne, no);
  const int nbatch = 12 * maxM;
  if (static_cast<int>(Xbuf.size()) < nhalf * nbatch) {
    Xbuf.resize(static_cast<size_t>(nhalf) * nbatch);
  }
  if (static_cast<int>(Ybuf.size()) < K * nbatch) {
    Ybuf.resize(static_cast<size_t>(K) * nbatch);
  }
  using StridedRowMap = Eigen::Map<RowMatrixXd, 0, Eigen::OuterStride<>>;

  for (int jF = nsMinF1; jF < r.nsMaxF1; ++jF) {
    const double sqrtSF = rp.sqrtSF[jF - nsMinF1];
    const bool con_active = (nsMinF <= jF && jF < r.nsMaxFIncludingLcfs);

    for (int parity = 0; parity < 2; ++parity) {
      const bool is_even = (parity == 0);
      const int M = is_even ? ne : no;
      if (M <= 0) continue;

      std::vector<int>& modes = is_even ? even_modes : odd_modes;
      PoloidalBasis& b = is_even ? be : bo;
      const int nb = 12 * M;

      // Pack the 12 unique scalar toroidal spectra per poloidal mode.
      std::memset(static_cast<void*>(Xbuf.data()), 0,
                  sizeof(Cd) * nhalf * nb);
      for (int j = 0; j < M; ++j) {
        const int m = modes[j];
        if (jF < ((m == 0 || m == 1) ? 0 : 1)) continue;
        const int idx = ((jF - nsMinF1) * mpol + m) * (ntor + 1);

        auto pack = [&]<SpecKind kKind, bool kNegate>(int q,
                                                      const double* spec) {
          PackSlot<kKind, kNegate>(spec, fb.nscale.data(), ntor, nZeta, nfp,
                                   nhalf, nb, q * M + j, Xbuf.data());
        };
        if (!asym) {
          // Only touch the symmetric-parity spectra here: the asymmetric ones
          // are empty on symmetric runs, so `data() + idx` would offset a null
          // pointer (UBSan).
          const double* rmncc = physical_x.rmncc.data() + idx;
          const double* rmnss = physical_x.rmnss.data() + idx;
          const double* zmnsc = physical_x.zmnsc.data() + idx;
          const double* zmncs = physical_x.zmncs.data() + idx;
          const double* lmnsc = physical_x.lmnsc.data() + idx;
          const double* lmncs = physical_x.lmncs.data() + idx;
          pack.template operator()<SpecKind::kDct, false>(0, rmncc);
          pack.template operator()<SpecKind::kDst, false>(1, rmnss);
          pack.template operator()<SpecKind::kDst, false>(2, zmncs);
          pack.template operator()<SpecKind::kDct, false>(3, zmnsc);
          pack.template operator()<SpecKind::kDctDeriv, false>(4, rmncc);
          pack.template operator()<SpecKind::kDstDeriv, false>(5, rmnss);
          pack.template operator()<SpecKind::kDstDeriv, false>(6, zmncs);
          pack.template operator()<SpecKind::kDctDeriv, false>(7, zmnsc);
          pack.template operator()<SpecKind::kDct, false>(8, lmnsc);
          pack.template operator()<SpecKind::kDst, false>(9, lmncs);
          pack.template operator()<SpecKind::kDstDeriv, true>(10, lmncs);
          pack.template operator()<SpecKind::kDctDeriv, true>(11, lmnsc);
        } else {
          // Mirror case: symmetric-parity spectra are empty on asymmetric runs.
          const double* rmnsc = physical_x.rmnsc.data() + idx;
          const double* rmncs = physical_x.rmncs.data() + idx;
          const double* zmncc = physical_x.zmncc.data() + idx;
          const double* zmnss = physical_x.zmnss.data() + idx;
          const double* lmncc = physical_x.lmncc.data() + idx;
          const double* lmnss = physical_x.lmnss.data() + idx;
          pack.template operator()<SpecKind::kDst, false>(0, rmncs);
          pack.template operator()<SpecKind::kDct, false>(1, rmnsc);
          pack.template operator()<SpecKind::kDct, false>(2, zmncc);
          pack.template operator()<SpecKind::kDst, false>(3, zmnss);
          pack.template operator()<SpecKind::kDstDeriv, false>(4, rmncs);
          pack.template operator()<SpecKind::kDctDeriv, false>(5, rmnsc);
          pack.template operator()<SpecKind::kDctDeriv, false>(6, zmncc);
          pack.template operator()<SpecKind::kDstDeriv, false>(7, zmnss);
          pack.template operator()<SpecKind::kDst, false>(8, lmnss);
          pack.template operator()<SpecKind::kDct, false>(9, lmncc);
          pack.template operator()<SpecKind::kDctDeriv, true>(10, lmncc);
          pack.template operator()<SpecKind::kDstDeriv, true>(11, lmnss);
        }
      }

      plans.ExecBatchedC2R(Xbuf.data(), Ybuf.data(), nb);

      const Eigen::Map<const RowMatrixXd> Ymat(Ybuf.data(), K, nb);
      const auto P0 = Ymat.middleCols(0 * M, 2 * M);
      const auto P1 = Ymat.middleCols(2 * M, 2 * M);
      const auto P2 = Ymat.middleCols(4 * M, 2 * M);
      const auto P3 = Ymat.middleCols(6 * M, 2 * M);
      const auto P4 = Ymat.middleCols(8 * M, 2 * M);
      const auto P5 = Ymat.middleCols(10 * M, 2 * M);

      auto& r1 = is_even ? g.r1_e : g.r1_o;
      auto& ru = is_even ? g.ru_e : g.ru_o;
      auto& rv = is_even ? g.rv_e : g.rv_o;
      auto& z1 = is_even ? g.z1_e : g.z1_o;
      auto& zu = is_even ? g.zu_e : g.zu_o;
      auto& zv = is_even ? g.zv_e : g.zv_o;
      auto& lu = is_even ? g.lu_e : g.lu_o;
      auto& lv = is_even ? g.lv_e : g.lv_o;

      const Eigen::Index off =
          static_cast<Eigen::Index>(jF - nsMinF1) * K * stride;
      auto dst = [&](auto& arr) {
        return StridedRowMap(arr.data() + off, K, L,
                             Eigen::OuterStride<>(stride));
      };
      dst(r1).noalias() = P0 * b.cs;
      dst(z1).noalias() = P1 * b.cs;
      dst(rv).noalias() = P2 * b.cs;
      dst(zv).noalias() = P3 * b.cs;
      dst(lv).noalias() = P5 * b.cs;
      dst(ru).noalias() = P0 * b.cm_swapped;
      dst(zu).noalias() = P1 * b.cm_swapped;
      dst(lu).noalias() = P4 * b.cm;

      if (con_active) {
        // rCon/zCon are sized from nsMinF (not nsMinF1), so they must use
        // their own offset; using `off` writes one surface past the end when
        // nsMinF1 < nsMinF (multi-threaded rows).
        const Eigen::Index con_off =
            static_cast<Eigen::Index>(jF - nsMinF) * K * stride;
        auto con_dst = [&](auto& arr) {
          return StridedRowMap(arr.data() + con_off, K, L,
                               Eigen::OuterStride<>(stride));
        };
        if (is_even) {
          con_dst(g.rCon).noalias() = P0 * b.cs_xmpq;
          con_dst(g.zCon).noalias() = P1 * b.cs_xmpq;
        } else {
          Ctmp.resize(K, L);
          Ctmp.noalias() = P0 * b.cs_xmpq;
          if (ne > 0) {
            con_dst(g.rCon) += sqrtSF * Ctmp;
          } else {
            con_dst(g.rCon) = sqrtSF * Ctmp;
          }
          Ctmp.noalias() = P1 * b.cs_xmpq;
          if (ne > 0) {
            con_dst(g.zCon) += sqrtSF * Ctmp;
          } else {
            con_dst(g.zCon) = sqrtSF * Ctmp;
          }
        }
      }
    }  // parity
  }  // jF
}

}  // namespace

void FourierToReal3DSymmFastPoloidalFft(
    const FourierGeometry& physical_x, const Eigen::VectorXd& xmpq,
    const RadialPartitioning& r, const Sizes& s, const RadialProfiles& rp,
    const FourierBasisFastPoloidal& fb, const ToroidalFftPlans& plans,
    RealSpaceGeometry& m_geometry) {
  FourierToRealFftImpl(physical_x, xmpq, r, s, rp, fb, plans, m_geometry,
                       /*asym=*/false);
}

void FourierToReal3DAsymFastPoloidalFft(
    const FourierGeometry& physical_x, const Eigen::VectorXd& xmpq,
    const RadialPartitioning& r, const Sizes& s, const RadialProfiles& rp,
    const FourierBasisFastPoloidal& fb, const ToroidalFftPlans& plans,
    RealSpaceGeometry& m_geometry) {
  FourierToRealFftImpl(physical_x, xmpq, r, s, rp, fb, plans, m_geometry,
                       /*asym=*/true);
}

// ---------------------------------------------------------------------------
// ForcesToFourier (analysis)
// ---------------------------------------------------------------------------

namespace {

inline int models_index(int parity, int j) { return 2 * j + parity; }

void BuildForceBasis(const FourierBasisFastPoloidal& fb, const Sizes& s,
                     const Eigen::VectorXd& xmpq, const int* modes, int M,
                     RowMatrixXd& B1, RowMatrixXd& B1_xmpq,
                     RowMatrixXd& B2) {
  const int L = s.nThetaReduced;
  B1.resize(L, 2 * M);
  B1_xmpq.resize(L, 2 * M);
  B2.resize(L, 2 * M);
  for (int j = 0; j < M; ++j) {
    const int off = modes[j] * L;
    const double xm = xmpq[modes[j]];
    for (int l = 0; l < L; ++l) {
      const double c = fb.cosmui[off + l];
      const double sn = fb.sinmui[off + l];
      B1(l, j) = c;
      B1(l, M + j) = sn;
      B1_xmpq(l, j) = xm * c;
      B1_xmpq(l, M + j) = xm * sn;
      B2(l, j) = fb.cosmumi[off + l];
      B2(l, M + j) = fb.sinmumi[off + l];
    }
  }
}

void ForcesToFourierFftImpl(const RealSpaceForces& d,
                            const Eigen::VectorXd& xmpq,
                            const RadialPartitioning& rp,
                            const FlowControl& fc, const Sizes& s,
                            const FourierBasisFastPoloidal& fb,
                            const ToroidalFftPlans& plans,
                            VacuumPressureState vacuum_pressure_state,
                            FourierForces& f, bool asym) {
  if (!asym) {
    f.setZero();
  } else {
    // Only the asymmetric-parity outputs are written by this pass; keep the
    // symmetric-parity outputs from the preceding symmetric pass intact.
    absl::c_fill(f.frsc, 0.0);
    absl::c_fill(f.frcs, 0.0);
    absl::c_fill(f.fzcc, 0.0);
    absl::c_fill(f.fzss, 0.0);
    absl::c_fill(f.flcc, 0.0);
    absl::c_fill(f.flss, 0.0);
  }

  int jMaxRZ = std::min(rp.nsMaxF, fc.ns - 1);
  if (fc.lfreeb && vacuum_pressure_state >= VacuumPressureState::kInitialized) {
    jMaxRZ = std::min(rp.nsMaxF, fc.ns);
  }
  const int jMinL = 1;
  const int ntor = s.ntor;
  const int nhalf = plans.nhalf;
  const int nfp = plans.nfp;
  const int nZeta = s.nZeta;
  const int L = s.nThetaReduced;
  const int stride = s.nThetaEff;
  const int K = nZeta;
  const int mpol = s.mpol;
  const int ne = (mpol + 1) / 2;
  const int no = mpol / 2;
  const int ntorp1 = ntor + 1;

  thread_local std::vector<int> even_modes, odd_modes, axis_mode;
  thread_local RowMatrixXd B1e, B1e_x, B2e, B1o, B1o_x, B2o, B1e0, B1e0_x,
      B2e0;
  thread_local RowMatrixXd Cr, Cz, Cbr, Cbz, Ccr, Ccz, Cbl, Ccl, C1, C2;
  thread_local std::vector<double> Rbuf;
  thread_local std::vector<Cd> Fbuf;

  const int maxM = std::max(ne, no);
  const int nbmax = 12 * maxM;
  if (static_cast<int>(Rbuf.size()) < K * nbmax) {
    Rbuf.resize(static_cast<size_t>(K) * nbmax);
  }
  if (static_cast<int>(Fbuf.size()) < nhalf * nbmax) {
    Fbuf.resize(static_cast<size_t>(nhalf) * nbmax);
  }

  even_modes.resize(ne);
  odd_modes.resize(no);
  for (int j = 0; j < ne; ++j) even_modes[j] = 2 * j;
  for (int j = 0; j < no; ++j) odd_modes[j] = 2 * j + 1;
  if (ne > 0) {
    BuildForceBasis(fb, s, xmpq, even_modes.data(), ne, B1e, B1e_x, B2e);
    axis_mode.resize(1);
    axis_mode[0] = 0;
    BuildForceBasis(fb, s, xmpq, axis_mode.data(), 1, B1e0, B1e0_x, B2e0);
  }
  if (no > 0) {
    BuildForceBasis(fb, s, xmpq, odd_modes.data(), no, B1o, B1o_x, B2o);
  }

  auto lambda_tail = [&](int jF, int parity, int M, const RowMatrixXd& Bt,
                         const RowMatrixXd& Bm) {
    const bool m_even = (parity == 0);
    const auto& blmn = m_even ? d.blmn_e : d.blmn_o;
    const auto& clmn = m_even ? d.clmn_e : d.clmn_o;
    const Eigen::Index base =
        static_cast<Eigen::Index>(jF - rp.nsMinF) * K * stride;
    const Eigen::Map<const RowMatrixXd, 0, Eigen::OuterStride<>> Acl(
        clmn.data() + base, K, L, Eigen::OuterStride<>(stride));
    const Eigen::Map<const RowMatrixXd, 0, Eigen::OuterStride<>> Abl(
        blmn.data() + base, K, L, Eigen::OuterStride<>(stride));
    C1.resize(K, 2 * M);
    C2.resize(K, 2 * M);
    C1.noalias() = Acl * Bt;  // clmn * [cosmui^T, sinmui^T]
    C2.noalias() = Abl * Bm;  // blmn * [cosmumi^T, sinmumi^T]
    const int nb = 4 * M;
    for (int k = 0; k < K; ++k) {
      double* row = Rbuf.data() + static_cast<Eigen::Index>(k) * nb;
      for (int j = 0; j < M; ++j) {
        if (!asym) {
          row[0 * M + j] = C2(k, j);       // lmksc
          row[1 * M + j] = C2(k, M + j);   // lmkcs
          row[2 * M + j] = -C1(k, M + j);  // lmksc_n
          row[3 * M + j] = -C1(k, j);      // lmkcs_n
        } else {
          row[0 * M + j] = C2(k, M + j);   // lmkcc
          row[1 * M + j] = C2(k, j);       // lmkss
          row[2 * M + j] = -C1(k, j);      // lmkcc_n
          row[3 * M + j] = -C1(k, M + j);  // lmkss_n
        }
      }
    }
    plans.ExecBatchedR2C(Rbuf.data(), Fbuf.data(), nb);
    for (int j = 0; j < M; ++j) {
      const int m = models_index(parity, j);
      if (jF < ((m == 0 || m == 1) ? 0 : 1)) continue;
      const int idx = ((jF - rp.nsMinF) * mpol + m) * ntorp1;
      auto F = [&](int q) {
        return Fbuf.data() + static_cast<Eigen::Index>(q * M + j);
      };
      for (int n = 0; n <= ntor; ++n) {
        const double nfp_n = static_cast<double>(n) * nfp;
        const double ns = fb.nscale[n];
        const Eigen::Index ni = static_cast<Eigen::Index>(n) * nb;
        const double a = ns * (F(0)[ni].real() + nfp_n * F(2)[ni].imag());
        const double b = ns * (-F(1)[ni].imag() + nfp_n * F(3)[ni].real());
        if (!asym) {
          f.flsc[idx + n] += a;
          f.flcs[idx + n] += b;
        } else {
          f.flcc[idx + n] += a;
          f.flss[idx + n] += b;
        }
      }
    }
  };

  auto run_surface = [&](int jF) {
    for (int parity = 0; parity < 2; ++parity) {
      const int M = (jF == 0) ? ((parity == 0) ? 1 : 0)
                              : ((parity == 0) ? ne : no);
      if (M <= 0) continue;
      const std::vector<int>& modes = (parity == 0) ? even_modes : odd_modes;
      const RowMatrixXd& B1 =
          (jF == 0) ? B1e0 : ((parity == 0) ? B1e : B1o);
      const RowMatrixXd& B2 =
          (jF == 0) ? B2e0 : ((parity == 0) ? B2e : B2o);
      const bool m_even = (parity == 0);
      const auto& armn = m_even ? d.armn_e : d.armn_o;
      const auto& frcon = m_even ? d.frcon_e : d.frcon_o;
      const auto& azmn = m_even ? d.azmn_e : d.azmn_o;
      const auto& fzcon = m_even ? d.fzcon_e : d.fzcon_o;
      const auto& brmn = m_even ? d.brmn_e : d.brmn_o;
      const auto& bzmn = m_even ? d.bzmn_e : d.bzmn_o;
      const auto& crmn = m_even ? d.crmn_e : d.crmn_o;
      const auto& czmn = m_even ? d.czmn_e : d.czmn_o;
      const auto& blmn = m_even ? d.blmn_e : d.blmn_o;
      const auto& clmn = m_even ? d.clmn_e : d.clmn_o;

      using ConstStridedRowMap =
          Eigen::Map<const RowMatrixXd, 0, Eigen::OuterStride<>>;
      const Eigen::Index base =
          static_cast<Eigen::Index>(jF - rp.nsMinF) * K * stride;
      auto src = [&](const auto& arr) {
        return ConstStridedRowMap(arr.data() + base, K, L,
                                  Eigen::OuterStride<>(stride));
      };
      const RowMatrixXd& B1x =
          (jF == 0) ? B1e0_x : ((parity == 0) ? B1e_x : B1o_x);

      Cr.resize(K, 2 * M);
      Cr.noalias() = src(armn) * B1;
      Cr.noalias() += src(frcon) * B1x;
      Cz.resize(K, 2 * M);
      Cz.noalias() = src(azmn) * B1;
      Cz.noalias() += src(fzcon) * B1x;
      Cbr.resize(K, 2 * M);
      Cbr.noalias() = src(brmn) * B2;
      Cbz.resize(K, 2 * M);
      Cbz.noalias() = src(bzmn) * B2;
      Ccr.resize(K, 2 * M);
      Ccr.noalias() = src(crmn) * B1;
      Ccz.resize(K, 2 * M);
      Ccz.noalias() = src(czmn) * B1;
      Cbl.resize(K, 2 * M);
      Cbl.noalias() = src(blmn) * B2;
      Ccl.resize(K, 2 * M);
      Ccl.noalias() = src(clmn) * B1;

      const int nb = 12 * M;
      if (!asym) {
        for (int k = 0; k < K; ++k) {
          double* row = Rbuf.data() + static_cast<Eigen::Index>(k) * nb;
          for (int j = 0; j < M; ++j) {
            const double tempR_cos = Cr(k, j);
            const double tempR_sin = Cr(k, M + j);
            const double tempZ_cos = Cz(k, j);
            const double tempZ_sin = Cz(k, M + j);
            row[0 * M + j] = tempR_cos + Cbr(k, M + j);   // rmkcc
            row[1 * M + j] = tempR_sin + Cbr(k, j);       // rmkss
            row[2 * M + j] = -Ccr(k, j);                  // rmkcc_n
            row[3 * M + j] = -Ccr(k, M + j);              // rmkss_n
            row[4 * M + j] = tempZ_sin + Cbz(k, j);       // zmksc
            row[5 * M + j] = tempZ_cos + Cbz(k, M + j);   // zmkcs
            row[6 * M + j] = -Ccz(k, M + j);              // zmksc_n
            row[7 * M + j] = -Ccz(k, j);                  // zmkcs_n
            row[8 * M + j] = Cbl(k, j);                   // lmksc
            row[9 * M + j] = Cbl(k, M + j);               // lmkcs
            row[10 * M + j] = -Ccl(k, M + j);             // lmksc_n
            row[11 * M + j] = -Ccl(k, j);                 // lmkcs_n
          }
        }
      } else {
        for (int k = 0; k < K; ++k) {
          double* row = Rbuf.data() + static_cast<Eigen::Index>(k) * nb;
          for (int j = 0; j < M; ++j) {
            const double tempR_cos = Cr(k, j);
            const double tempR_sin = Cr(k, M + j);
            const double tempZ_cos = Cz(k, j);
            const double tempZ_sin = Cz(k, M + j);
            row[0 * M + j] = tempR_sin + Cbr(k, j);       // rmksc
            row[1 * M + j] = tempR_cos + Cbr(k, M + j);   // rmkcs
            row[2 * M + j] = -Ccr(k, M + j);              // rmksc_n
            row[3 * M + j] = -Ccr(k, j);                  // rmkcs_n
            row[4 * M + j] = tempZ_cos + Cbz(k, M + j);   // zmkcc
            row[5 * M + j] = tempZ_sin + Cbz(k, j);       // zmkss
            row[6 * M + j] = -Ccz(k, j);                  // zmkcc_n
            row[7 * M + j] = -Ccz(k, M + j);              // zmkss_n
            row[8 * M + j] = Cbl(k, M + j);               // lmkcc
            row[9 * M + j] = Cbl(k, j);                   // lmkss
            row[10 * M + j] = -Ccl(k, j);                 // lmkcc_n
            row[11 * M + j] = -Ccl(k, M + j);             // lmkss_n
          }
        }
      }
      plans.ExecBatchedR2C(Rbuf.data(), Fbuf.data(), nb);
      for (int j = 0; j < M; ++j) {
        const int m = modes[j];
        if (jF < ((m == 0 || m == 1) ? 0 : 1)) continue;
        const int idx = ((jF - rp.nsMinF) * mpol + m) * ntorp1;
        auto F = [&](int q) {
          return Fbuf.data() + static_cast<Eigen::Index>(q * M + j);
        };
        for (int n = 0; n <= ntor; ++n) {
          const double nfp_n = static_cast<double>(n) * nfp;
          const double ns = fb.nscale[n];
          const Eigen::Index ni = static_cast<Eigen::Index>(n) * nb;
          if (!asym) {
            f.frcc[idx + n] += ns * (F(0)[ni].real() + nfp_n * F(2)[ni].imag());
            f.frss[idx + n] += ns * (-F(1)[ni].imag() + nfp_n * F(3)[ni].real());
            f.fzsc[idx + n] += ns * (F(4)[ni].real() + nfp_n * F(6)[ni].imag());
            f.fzcs[idx + n] += ns * (-F(5)[ni].imag() + nfp_n * F(7)[ni].real());
            if (jMinL <= jF) {
              f.flsc[idx + n] += ns * (F(8)[ni].real() + nfp_n * F(10)[ni].imag());
              f.flcs[idx + n] += ns * (-F(9)[ni].imag() + nfp_n * F(11)[ni].real());
            }
          } else {
            f.frsc[idx + n] += ns * (F(0)[ni].real() + nfp_n * F(2)[ni].imag());
            f.frcs[idx + n] += ns * (-F(1)[ni].imag() + nfp_n * F(3)[ni].real());
            f.fzcc[idx + n] += ns * (F(4)[ni].real() + nfp_n * F(6)[ni].imag());
            f.fzss[idx + n] += ns * (-F(5)[ni].imag() + nfp_n * F(7)[ni].real());
            if (jMinL <= jF) {
              f.flcc[idx + n] += ns * (F(8)[ni].real() + nfp_n * F(10)[ni].imag());
              f.flss[idx + n] += ns * (-F(9)[ni].imag() + nfp_n * F(11)[ni].real());
            }
          }
        }
      }
    }  // parity
  };

  for (int jF = rp.nsMinF; jF < jMaxRZ; ++jF) {
    run_surface(jF);
  }

  for (int jF = jMaxRZ; jF < rp.nsMaxFIncludingLcfs; ++jF) {
    for (int parity = 0; parity < 2; ++parity) {
      const int M = (parity == 0) ? ne : no;
      if (M <= 0) continue;
      const RowMatrixXd& Bt = (parity == 0) ? B1e : B1o;
      const RowMatrixXd& Bm = (parity == 0) ? B2e : B2o;
      lambda_tail(jF, parity, M, Bt, Bm);
    }
  }
}

}  // namespace

void ForcesToFourier3DSymmFastPoloidalFft(
    const RealSpaceForces& d, const Eigen::VectorXd& xmpq,
    const RadialPartitioning& rp, const FlowControl& fc, const Sizes& s,
    const FourierBasisFastPoloidal& fb, const ToroidalFftPlans& plans,
    VacuumPressureState vacuum_pressure_state,
    FourierForces& m_physical_forces) {
  ForcesToFourierFftImpl(d, xmpq, rp, fc, s, fb, plans, vacuum_pressure_state,
                         m_physical_forces, /*asym=*/false);
}

void ForcesToFourier3DAsymFastPoloidalFft(
    const RealSpaceForces& d, const Eigen::VectorXd& xmpq,
    const RadialPartitioning& rp, const FlowControl& fc, const Sizes& s,
    const FourierBasisFastPoloidal& fb, const ToroidalFftPlans& plans,
    VacuumPressureState vacuum_pressure_state,
    FourierForces& m_physical_forces) {
  ForcesToFourierFftImpl(d, xmpq, rp, fc, s, fb, plans, vacuum_pressure_state,
                         m_physical_forces, /*asym=*/true);
}

}  // namespace vmecpp
