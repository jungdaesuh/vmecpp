// SPDX-FileCopyrightText: 2024-present Proxima Fusion GmbH
// <info@proximafusion.com>
//
// SPDX-License-Identifier: MIT
#include "vmecpp/free_boundary/laplace_solver/laplace_solver.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <mutex>
#include <unordered_map>
#include <vector>

#include "absl/log/check.h"

#ifdef VMECPP_USE_LAPACK
#if defined(__unix__) || defined(__APPLE__)
#include <dlfcn.h>
#endif

extern "C" {
void dgetrf_(const int* m, const int* n, double* a, const int* lda, int* ipiv,
             int* info);
void dgetrs_(const char* trans, const int* n, const int* nrhs, const double* a,
             const int* lda, const int* ipiv, double* b, const int* ldb,
             int* info);
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
__attribute__((weak)) void openblas_set_num_threads(int num_threads);
__attribute__((weak)) int openblas_get_num_threads();
#endif
}
#endif

namespace vmecpp {

struct LaplaceTeamState {
  std::vector<LaplaceSolver*> solvers;
#ifdef VMECPP_USE_LAPACK
  std::vector<double> lu_matrix;
  std::vector<int> ipiv;
  int lu_dim = 0;
#endif
  // Lazily sized on the legacy staged BuildMatrix() path when the caller
  // supplies a compact reduce_slots_ span sized only for the fused path.
  Eigen::VectorXd legacy_matrix_reduce_slots;
};

namespace {

std::mutex g_team_mutex;
std::unordered_map<const void*, std::weak_ptr<LaplaceTeamState>> g_teams;

#ifdef VMECPP_USE_LAPACK
using SetNumThreadsFn = void (*)(int);
using GetNumThreadsFn = int (*)();

std::mutex g_openblas_threads_mutex;

SetNumThreadsFn ResolveOpenBlasSetNumThreads() {
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
  if (openblas_set_num_threads != nullptr) {
    return &openblas_set_num_threads;
  }
#endif
#if defined(__unix__) || defined(__APPLE__)
  return reinterpret_cast<SetNumThreadsFn>(
      dlsym(RTLD_DEFAULT, "openblas_set_num_threads"));
#else
  return nullptr;
#endif
}

GetNumThreadsFn ResolveOpenBlasGetNumThreads() {
#if defined(__ELF__) && (defined(__GNUC__) || defined(__clang__))
  if (openblas_get_num_threads != nullptr) {
    return &openblas_get_num_threads;
  }
#endif
#if defined(__unix__) || defined(__APPLE__)
  return reinterpret_cast<GetNumThreadsFn>(
      dlsym(RTLD_DEFAULT, "openblas_get_num_threads"));
#else
  return nullptr;
#endif
}

// Raises OpenBLAS' thread count only while this object is alive. The guard
// serializes process-wide OpenBLAS thread-count adjustments across threads and
// restores the caller's previous thread count on exit, so control never returns
// to an OpenMP loop with an oversubscribed BLAS pool.
class OpenBlasThreadGuard {
 public:
  explicit OpenBlasThreadGuard(int num_threads)
      : lock_(g_openblas_threads_mutex) {
    set_fn_ = ResolveOpenBlasSetNumThreads();
    get_fn_ = ResolveOpenBlasGetNumThreads();
    if (set_fn_ != nullptr) {
      prev_threads_ = (get_fn_ != nullptr) ? std::max(1, get_fn_()) : 1;
      set_fn_(std::max(1, num_threads));
    }
  }
  ~OpenBlasThreadGuard() {
    if (set_fn_ != nullptr) {
      set_fn_(prev_threads_);
    }
  }
  OpenBlasThreadGuard(const OpenBlasThreadGuard&) = delete;
  OpenBlasThreadGuard& operator=(const OpenBlasThreadGuard&) = delete;

 private:
  std::unique_lock<std::mutex> lock_;
  SetNumThreadsFn set_fn_ = nullptr;
  GetNumThreadsFn get_fn_ = nullptr;
  int prev_threads_ = 1;
};
#endif

}  // namespace

LaplaceSolver::LaplaceSolver(
    const Sizes* s, const FourierBasisFastToroidal* fb,
    const TangentialPartitioning* tp, int nf, int mf,
    std::span<double> matrixShare,
    Eigen::PartialPivLU<Eigen::MatrixXd>* lu_decomposition,
    std::span<double> bvecShare, std::span<double> reduce_slots)
    : s_(*s),
      fb_(*fb),
      tp_(*tp),
      nf(nf),
      mf(mf),
      matrixShare(matrixShare),
      lu_decomposition_(lu_decomposition),
      bvecShare(bvecShare),
      reduce_slots_(reduce_slots),
      thread_id_(tp_.get_thread_id()) {
  numLocal = tp_.ztMax - tp_.ztMin;

  const int mnpd = (2 * nf + 1) * (mf + 1);
  const int mnpd_dim = s_.lasym ? 2 * mnpd : mnpd;

  // Small per-thread arrays that the fused path needs every iteration.
  gstore_symm.setZero(s_.nThetaReduced * s_.nZeta);
  if (s_.lasym) {
    gstore_asym.setZero(s_.nThetaReduced * s_.nZeta);
  }

  const int size_b = s_.nThetaReduced * (2 * nf + 1);
  bcos.setZero(size_b);
  bsin.setZero(size_b);
  if (s_.lasym) {
    bcos_asym.setZero(size_b);
    bsin_asym.setZero(size_b);
  }

  bvec_sin.setZero(mnpd);
  if (s_.lasym) {
    bvec_cos.setZero(mnpd);
  }

  src_result_.setZero(mf + 1);
  src_bcos_mat_.setZero(nf + 1, s_.nThetaReduced);
  src_bsin_mat_.setZero(nf + 1, s_.nThetaReduced);
  if (s_.lasym) {
    src_bcos_mat_asym_.setZero(nf + 1, s_.nThetaReduced);
    src_bsin_mat_asym_.setZero(nf + 1, s_.nThetaReduced);
  }
  solution_.setZero(mnpd_dim);

  // Pre-compute scaled Fourier basis matrices for efficient matrix operations.
  cosnv_scaled.resize(nf + 1, s_.nZeta);
  sinnv_scaled.resize(nf + 1, s_.nZeta);
  cosnv_scaled_t_.resize(s_.nZeta, nf + 1);
  sinnv_scaled_t_.resize(s_.nZeta, nf + 1);
  for (int n = 0; n < nf + 1; ++n) {
    const double scale = 1.0 / fb_.nscale[n];
    for (int k = 0; k < s_.nZeta; ++k) {
      const int idx_nk = n * s_.nZeta + k;
      const double cv = fb_.cosnv[idx_nk] * scale;
      const double sv = fb_.sinnv[idx_nk] * scale;
      cosnv_scaled(n, k) = cv;
      sinnv_scaled(n, k) = sv;
      cosnv_scaled_t_(k, n) = cv;
      sinnv_scaled_t_(k, n) = sv;
    }
  }

  cosmui_scaled.resize(s_.nThetaReduced, mf + 1);
  sinmui_scaled.resize(s_.nThetaReduced, mf + 1);
  for (int l = 0; l < s_.nThetaReduced; ++l) {
    for (int m = 0; m < mf + 1; ++m) {
      const int idx_lm = l * (s_.mnyq2 + 1) + m;
      const double scale = 1.0 / fb_.mscale[m];
      cosmui_scaled(l, m) = fb_.cosmui[idx_lm] * scale;
      sinmui_scaled(l, m) = fb_.sinmui[idx_lm] * scale;
    }
  }

  // Owned poloidal rows.
  if (numLocal > 0) {
    l_min_ = tp_.ztMin / s_.nZeta;
    l_max_ = (tp_.ztMax - 1) / s_.nZeta;
    num_l_owned_ = l_max_ - l_min_ + 1;
  }

  // Full-range poloidal projection weights. For lasym, the sin-observation
  // takes the odd fold of actemp and the even fold of astemp; the
  // cos-observation takes the complementary folds.
  const int weight_rows = s_.lasym ? s_.nThetaEven : s_.nThetaReduced;
  w_sin_odd_.setZero(weight_rows, mf + 1);
  w_cos_even_.setZero(weight_rows, mf + 1);
  if (!s_.lasym) {
    w_sin_odd_ = sinmui_scaled;
    w_cos_even_ = cosmui_scaled;
  } else {
    for (int l = 0; l < s_.nThetaReduced; ++l) {
      const int rl = (s_.nThetaEven - l) % s_.nThetaEven;
      if (rl == l) {
        w_sin_odd_.row(l).setZero();
        w_cos_even_.row(l) = cosmui_scaled.row(l);
      } else {
        w_sin_odd_.row(l) = 0.5 * sinmui_scaled.row(l);
        w_sin_odd_.row(rl) = -0.5 * sinmui_scaled.row(l);
        w_cos_even_.row(l) = 0.5 * cosmui_scaled.row(l);
        w_cos_even_.row(rl) = 0.5 * cosmui_scaled.row(l);
      }
    }
  }

  // Fused-path scratch.
  kernel_odd_.setZero(s_.nThetaReduced, s_.nZeta);
  if (s_.lasym) {
    kernel_even_.setZero(s_.nThetaReduced, s_.nZeta);
  }
  g1_mat_.setZero(s_.nThetaReduced, nf + 1);
  g2_mat_.setZero(s_.nThetaReduced, nf + 1);
  gc_mat_.setZero(mf + 1, nf + 1);
  gs_mat_.setZero(mf + 1, nf + 1);

  grpmn_sin_row_l_.setZero(mnpd, s_.nZeta);
  if (s_.lasym) {
    grpmn_cos_row_l_.setZero(mnpd, s_.nZeta);
  }

  ac_owned_.resize(num_l_owned_);
  as_owned_.resize(num_l_owned_);
  if (s_.lasym) {
    ac_cos_owned_.resize(num_l_owned_);
    as_cos_owned_.resize(num_l_owned_);
  }
  for (int l_local = 0; l_local < num_l_owned_; ++l_local) {
    ac_owned_[l_local].setZero(mnpd, nf + 1);
    as_owned_[l_local].setZero(mnpd, nf + 1);
    if (s_.lasym) {
      ac_cos_owned_[l_local].setZero(mnpd, nf + 1);
      as_cos_owned_[l_local].setZero(mnpd, nf + 1);
    }
  }

  // Row partition of the assembled matrix, aligned to 8-double cache-line
  // blocks and balanced across the team like TangentialPartitioning.
  const int num_blocks = (mnpd + 7) / 8;
  const int num_threads = tp_.get_num_threads();
  const int thread_id = tp_.get_thread_id();
  const int per_thread = num_blocks / num_threads;
  const int remainder = num_blocks % num_threads;
  const int block_start =
      thread_id * per_thread + std::min(thread_id, remainder);
  const int block_end =
      block_start + per_thread + (thread_id < remainder ? 1 : 0);
  row_start_ = std::min(mnpd, block_start * 8);
  row_end_ = std::min(mnpd, block_end * 8);
  n_rows_ = row_end_ - row_start_;

  ac_n_.setZero(n_rows_, s_.nThetaEff);
  as_n_.setZero(n_rows_, s_.nThetaEff);
  p_sc_.setZero(n_rows_, mf + 1);
  p_cs_.setZero(n_rows_, mf + 1);
  if (s_.lasym) {
    p_cc_.setZero(n_rows_, mf + 1);
    p_ss_.setZero(n_rows_, mf + 1);
  }

  // Shared team state, keyed by the LU object shared by all vacuum threads.
  team_key_ = static_cast<const void*>(lu_decomposition_);
  {
    std::lock_guard<std::mutex> lock(g_team_mutex);
    std::weak_ptr<LaplaceTeamState>& slot = g_teams[team_key_];
    team_ = slot.lock();
    if (!team_) {
      team_ = std::make_shared<LaplaceTeamState>();
      slot = team_;
    }
    if (static_cast<int>(team_->solvers.size()) != num_threads) {
      team_->solvers.assign(num_threads, nullptr);
#ifdef VMECPP_USE_LAPACK
      team_->lu_matrix.clear();
      team_->ipiv.clear();
      team_->lu_dim = 0;
#endif
      team_->legacy_matrix_reduce_slots.resize(0);
    }
    team_->solvers[thread_id] = this;
  }
}

LaplaceSolver::~LaplaceSolver() {
  {
    std::lock_guard<std::mutex> lock(g_team_mutex);
    if (team_ != nullptr) {
      if (thread_id_ >= 0 &&
          thread_id_ < static_cast<int>(team_->solvers.size()) &&
          team_->solvers[thread_id_] == this) {
        team_->solvers[thread_id_] = nullptr;
      }
    }
  }
  team_.reset();
  {
    std::lock_guard<std::mutex> lock(g_team_mutex);
    const auto it = g_teams.find(team_key_);
    if (it != g_teams.end() && it->second.expired()) {
      g_teams.erase(it);
    }
  }
}

void LaplaceSolver::EnsureLegacyGrpmn() {
  const int mnpd = (2 * nf + 1) * (mf + 1);
  if (grpmn_sin.size() != mnpd * numLocal) {
    grpmn_sin.setZero(mnpd * numLocal);
  }
  if (s_.lasym && grpmn_cos.size() != mnpd * numLocal) {
    grpmn_cos.setZero(mnpd * numLocal);
  }
}

void LaplaceSolver::EnsureLegacyKernelScratch() {
  const int size_a_temp =
      (mf + 1) * (2 * nf + 1) * (2 * nf + 1) * s_.nThetaEff;
  if (actemp.size() != size_a_temp) {
    actemp.setZero(size_a_temp);
    astemp.setZero(size_a_temp);
  }
  if (s_.lasym && actemp_cos.size() != size_a_temp) {
    actemp_cos.setZero(size_a_temp);
    astemp_cos.setZero(size_a_temp);
  }
}

void LaplaceSolver::EnsureLegacyAmats() {
  const int mnpd = (2 * nf + 1) * (mf + 1);
  if (amat_sin_sin.size() != mnpd * mnpd) {
    amat_sin_sin.setZero(mnpd * mnpd);
  }
  if (s_.lasym) {
    if (amat_sin_cos.size() != mnpd * mnpd) {
      amat_sin_cos.setZero(mnpd * mnpd);
      amat_cos_sin.setZero(mnpd * mnpd);
      amat_cos_cos.setZero(mnpd * mnpd);
    }
  }
}

// ---------------------------------------------------------------------------
// Fused full-update path.
// ---------------------------------------------------------------------------

void LaplaceSolver::TransformGreensFunctionDerivativeForKlp(
    int k_local, std::span<const double> greenp_row) {
  for (int l = 0; l < s_.nThetaReduced; ++l) {
    const int lRev = (s_.nThetaEven - l) % s_.nThetaEven;
    for (int k = 0; k < s_.nZeta; ++k) {
      const int kRev = (s_.nZeta - k) % s_.nZeta;
      const int kl = l * s_.nZeta + k;
      const int klRev = lRev * s_.nZeta + kRev;
      kernel_odd_(l, k) = (greenp_row[kl] - greenp_row[klRev]) * 0.5;
      if (s_.lasym) {
        kernel_even_(l, k) = (greenp_row[kl] + greenp_row[klRev]) * 0.5;
      }
    }
  }

  g1_mat_.noalias() = kernel_odd_ * cosnv_scaled_t_;
  g2_mat_.noalias() = kernel_odd_ * sinnv_scaled_t_;
  gc_mat_.noalias() = sinmui_scaled.transpose() * g1_mat_;
  gs_mat_.noalias() = cosmui_scaled.transpose() * g2_mat_;
  for (int n = 0; n <= nf; ++n) {
    const int idx_pos = (nf + n) * (mf + 1);
    const int idx_neg = (nf - n) * (mf + 1);
    for (int m = 0; m <= mf; ++m) {
      const double gc = gc_mat_(m, n);
      const double gs = gs_mat_(m, n);
      grpmn_sin_row_l_(idx_pos + m, k_local) = gc - gs;
      if (n > 0) {
        grpmn_sin_row_l_(idx_neg + m, k_local) = gc + gs;
      }
    }
  }

  if (s_.lasym) {
    g1_mat_.noalias() = kernel_even_ * cosnv_scaled_t_;
    g2_mat_.noalias() = kernel_even_ * sinnv_scaled_t_;
    gc_mat_.noalias() = cosmui_scaled.transpose() * g1_mat_;
    gs_mat_.noalias() = sinmui_scaled.transpose() * g2_mat_;
    for (int n = 0; n <= nf; ++n) {
      const int idx_pos = (nf + n) * (mf + 1);
      const int idx_neg = (nf - n) * (mf + 1);
      for (int m = 0; m <= mf; ++m) {
        const double gc = gc_mat_(m, n);
        const double gs = gs_mat_(m, n);
        grpmn_cos_row_l_(idx_pos + m, k_local) = gc + gs;
        if (n > 0) {
          grpmn_cos_row_l_(idx_neg + m, k_local) = gc - gs;
        }
      }
    }
  }
}

void LaplaceSolver::FinishLpToroidalTransform(int lp, int k_start,
                                              int k_count) {
  const int l_local = lp - l_min_;
  ac_owned_[l_local].noalias() =
      grpmn_sin_row_l_.leftCols(k_count) *
      cosnv_scaled_t_.middleRows(k_start, k_count);
  as_owned_[l_local].noalias() =
      grpmn_sin_row_l_.leftCols(k_count) *
      sinnv_scaled_t_.middleRows(k_start, k_count);
  if (s_.lasym) {
    ac_cos_owned_[l_local].noalias() =
        grpmn_cos_row_l_.leftCols(k_count) *
        cosnv_scaled_t_.middleRows(k_start, k_count);
    as_cos_owned_[l_local].noalias() =
        grpmn_cos_row_l_.leftCols(k_count) *
        sinnv_scaled_t_.middleRows(k_start, k_count);
  }
}

void LaplaceSolver::ComputeSourceBvec() {
  bcos.setZero();
  bsin.setZero();
  if (s_.lasym) {
    bcos_asym.setZero();
    bsin_asym.setZero();
  }

  Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic,
                                 Eigen::RowMajor>>
      gstore_mat(gstore_symm.data(), s_.nThetaReduced, s_.nZeta);
  src_bcos_mat_.noalias() = cosnv_scaled * gstore_mat.transpose();
  src_bsin_mat_.noalias() = sinnv_scaled * gstore_mat.transpose();
  if (s_.lasym) {
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic,
                                   Eigen::RowMajor>>
        gstore_asym_mat(gstore_asym.data(), s_.nThetaReduced, s_.nZeta);
    src_bcos_mat_asym_.noalias() =
        cosnv_scaled * gstore_asym_mat.transpose();
    src_bsin_mat_asym_.noalias() =
        sinnv_scaled * gstore_asym_mat.transpose();
  }

  for (int n = 0; n < nf + 1; ++n) {
    for (int l = 0; l < s_.nThetaReduced; ++l) {
      const int idx_l_posn = (nf + n) * s_.nThetaReduced + l;
      bcos[idx_l_posn] = src_bcos_mat_(n, l);
      bsin[idx_l_posn] = src_bsin_mat_(n, l);
      if (n > 0) {
        const int idx_l_negn = (nf - n) * s_.nThetaReduced + l;
        bcos[idx_l_negn] = src_bcos_mat_(n, l);
        bsin[idx_l_negn] = -src_bsin_mat_(n, l);
      }
      if (s_.lasym) {
        bcos_asym[idx_l_posn] = src_bcos_mat_asym_(n, l);
        bsin_asym[idx_l_posn] = src_bsin_mat_asym_(n, l);
        if (n > 0) {
          const int idx_l_negn = (nf - n) * s_.nThetaReduced + l;
          bcos_asym[idx_l_negn] = src_bcos_mat_asym_(n, l);
          bsin_asym[idx_l_negn] = -src_bsin_mat_asym_(n, l);
        }
      }
    }  // l
  }  // n

  for (int all_n = 0; all_n < 2 * nf + 1; ++all_n) {
    Eigen::Map<const Eigen::VectorXd> bcos_n(
        bcos.data() + all_n * s_.nThetaReduced, s_.nThetaReduced);
    Eigen::Map<const Eigen::VectorXd> bsin_n(
        bsin.data() + all_n * s_.nThetaReduced, s_.nThetaReduced);
    src_result_.noalias() = sinmui_scaled.transpose() * bcos_n;
    src_result_.noalias() -= cosmui_scaled.transpose() * bsin_n;
    bvec_sin.segment(all_n * (mf + 1), mf + 1) = src_result_;

    if (s_.lasym) {
      Eigen::Map<const Eigen::VectorXd> bcos_asym_n(
          bcos_asym.data() + all_n * s_.nThetaReduced, s_.nThetaReduced);
      Eigen::Map<const Eigen::VectorXd> bsin_asym_n(
          bsin_asym.data() + all_n * s_.nThetaReduced, s_.nThetaReduced);
      src_result_.noalias() = cosmui_scaled.transpose() * bcos_asym_n;
      src_result_.noalias() += sinmui_scaled.transpose() * bsin_asym_n;
      bvec_cos.segment(all_n * (mf + 1), mf + 1) = src_result_;
    }
  }
}

void LaplaceSolver::AssembleMatrixRowPartitioned() {
#ifdef _OPENMP
#pragma omp barrier
#endif  // _OPENMP

  if (n_rows_ > 0) {
    const int mnpd = (2 * nf + 1) * (mf + 1);
    const int mnpd_dim = s_.lasym ? 2 * mnpd : mnpd;
    const int num_threads = tp_.get_num_threads();

    const auto assemble = [&](bool is_cos_source) {
      for (int n = 0; n <= nf; ++n) {
        ac_n_.setZero();
        as_n_.setZero();
        for (int u = 0; u < num_threads; ++u) {
          const LaplaceSolver* src = team_->solvers[u];
          CHECK(src != nullptr)
              << "missing LaplaceSolver team member " << u << " of "
              << num_threads;
          for (int l_local = 0; l_local < src->num_l_owned_; ++l_local) {
            const int l = src->l_min_ + l_local;
            if (l >= s_.nThetaEff) {
              continue;
            }
            const Eigen::MatrixXd& ac =
                is_cos_source ? src->ac_cos_owned_[l_local]
                              : src->ac_owned_[l_local];
            const Eigen::MatrixXd& as =
                is_cos_source ? src->as_cos_owned_[l_local]
                              : src->as_owned_[l_local];
            ac_n_.col(l) += ac.col(n).segment(row_start_, n_rows_);
            as_n_.col(l) += as.col(n).segment(row_start_, n_rows_);
          }
        }

        p_sc_.noalias() = ac_n_ * w_sin_odd_;
        p_cs_.noalias() = as_n_ * w_cos_even_;

        const int row_off = (is_cos_source ? mnpd : 0) + row_start_;
        for (int m = 0; m <= mf; ++m) {
          const int col_pos = (nf + n) * (mf + 1) + m;
          Eigen::Map<Eigen::VectorXd>(
              matrixShare.data() + row_off + col_pos * mnpd_dim, n_rows_) =
              p_sc_.col(m) - p_cs_.col(m);
          if (n > 0) {
            const int col_neg = (nf - n) * (mf + 1) + m;
            Eigen::Map<Eigen::VectorXd>(
                matrixShare.data() + row_off + col_neg * mnpd_dim, n_rows_) =
                p_sc_.col(m) + p_cs_.col(m);
          }
        }

        if (s_.lasym) {
          p_cc_.noalias() = ac_n_ * w_cos_even_;
          p_ss_.noalias() = as_n_ * w_sin_odd_;
          for (int m = 0; m <= mf; ++m) {
            const int col_pos = mnpd + (nf + n) * (mf + 1) + m;
            Eigen::Map<Eigen::VectorXd>(
                matrixShare.data() + row_off + col_pos * mnpd_dim, n_rows_) =
                p_cc_.col(m) + p_ss_.col(m);
            if (n > 0) {
              const int col_neg = mnpd + (nf - n) * (mf + 1) + m;
              Eigen::Map<Eigen::VectorXd>(
                  matrixShare.data() + row_off + col_neg * mnpd_dim,
                  n_rows_) = p_cc_.col(m) - p_ss_.col(m);
            }
          }
        }
      }  // n
    };

    assemble(/*is_cos_source=*/false);
    if (s_.lasym) {
      assemble(/*is_cos_source=*/true);
    }

    // Zero the dummy m = 0 rows of all n < 0 modes (row-partitioned).
    for (int all_n = 0; all_n < nf; ++all_n) {
      const int row = all_n * (mf + 1);
      if (row >= row_start_ && row < row_end_) {
        for (int col = 0; col < mnpd_dim; ++col) {
          matrixShare[row + col * mnpd_dim] = 0.0;
          if (s_.lasym) {
            matrixShare[(row + mnpd) + col * mnpd_dim] = 0.0;
          }
        }
      }
    }

    // Diagonal +0.5 (and the extra +0.5 at (0, 0) of the cos-cos block).
    for (int i = row_start_; i < row_end_; ++i) {
      matrixShare[i + i * mnpd_dim] += 0.5;
      if (s_.lasym) {
        matrixShare[(i + mnpd) + (i + mnpd) * mnpd_dim] += 0.5;
      }
    }
    if (s_.lasym) {
      const int mn0 = nf * (mf + 1);
      if (mn0 >= row_start_ && mn0 < row_end_) {
        matrixShare[(mn0 + mnpd) + (mn0 + mnpd) * mnpd_dim] += 0.5;
      }
    }
  }

#ifdef _OPENMP
#pragma omp barrier
#endif  // _OPENMP
}

// ---------------------------------------------------------------------------
// Legacy staged path.
// ---------------------------------------------------------------------------

void LaplaceSolver::TransformGreensFunctionDerivative(
    const Eigen::VectorXd& greenp) {
  EnsureLegacyGrpmn();
  grpmn_sin.setZero();
  if (s_.lasym) {
    grpmn_cos.setZero();
  }

  Eigen::VectorXd g1_symm(nf + 1);
  Eigen::VectorXd g2_symm(nf + 1);
  Eigen::VectorXd kernel_odd(s_.nZeta);
  Eigen::VectorXd g1_asym(nf + 1);
  Eigen::VectorXd g2_asym(nf + 1);
  Eigen::VectorXd kernel_even(s_.nZeta);

  for (int klp = tp_.ztMin; klp < tp_.ztMax; ++klp) {
    const int klpRel = klp - tp_.ztMin;
    const int klpOff = klpRel * s_.nThetaEven * s_.nZeta;

    for (int l = 0; l < s_.nThetaReduced; ++l) {
      const int lRev = (s_.nThetaEven - l) % s_.nThetaEven;

      for (int k = 0; k < s_.nZeta; ++k) {
        const int kRev = (s_.nZeta - k) % s_.nZeta;
        const int kl = l * s_.nZeta + k;
        const int klRev = lRev * s_.nZeta + kRev;
        kernel_odd[k] = (greenp[klpOff + kl] - greenp[klpOff + klRev]) * 0.5;
        if (s_.lasym) {
          kernel_even[k] = (greenp[klpOff + kl] + greenp[klpOff + klRev]) * 0.5;
        }
      }

      g1_symm.noalias() = cosnv_scaled * kernel_odd;
      g2_symm.noalias() = sinnv_scaled * kernel_odd;
      if (s_.lasym) {
        g1_asym.noalias() = cosnv_scaled * kernel_even;
        g2_asym.noalias() = sinnv_scaled * kernel_even;
      }

      for (int m = 0; m < mf + 1; ++m) {
        const double cosmui = cosmui_scaled(l, m);
        const double sinmui = sinmui_scaled(l, m);

        for (int n = 0; n < nf + 1; ++n) {
          const int idx_m_posn = (nf + n) * (mf + 1) + m;
          const int idx_m_negn = (nf - n) * (mf + 1) + m;

          const double gcos_symm = g1_symm[n] * sinmui;
          const double gsin_symm = g2_symm[n] * cosmui;

          grpmn_sin[idx_m_posn * numLocal + klpRel] += gcos_symm - gsin_symm;
          if (n > 0) {
            grpmn_sin[idx_m_negn * numLocal + klpRel] += gcos_symm + gsin_symm;
          }

          if (s_.lasym) {
            const double gcos_asym = g1_asym[n] * cosmui;
            const double gsin_asym = g2_asym[n] * sinmui;

            grpmn_cos[idx_m_posn * numLocal + klpRel] += gcos_asym + gsin_asym;
            if (n > 0) {
              grpmn_cos[idx_m_negn * numLocal + klpRel] +=
                  gcos_asym - gsin_asym;
            }
          }
        }  // n
      }  // m
    }  // l
  }  // klp
}  // TransformGreensFunctionDerivative

void LaplaceSolver::SymmetriseSourceTerm(const Eigen::VectorXd& gstore) {
  for (int l = 0; l < s_.nThetaReduced; ++l) {
    const int lRev = (s_.nThetaEven - l) % s_.nThetaEven;
    for (int k = 0; k < s_.nZeta; ++k) {
      const int kRev = (s_.nZeta - k) % s_.nZeta;

      const int kl = l * s_.nZeta + k;
      const int klRev = lRev * s_.nZeta + kRev;

      gstore_symm[kl] = (gstore[kl] - gstore[klRev]) * 0.5;
      if (s_.lasym) {
        gstore_asym[kl] = (gstore[kl] + gstore[klRev]) * 0.5;
      }
    }  // k
  }  // l
}  // SymmetriseSourceTerm

void LaplaceSolver::AccumulateFullGrpmn(
    const Eigen::VectorXd& grpmn_sin_singular,
    const Eigen::VectorXd& grpmn_cos_singular) {
  EnsureLegacyGrpmn();
  const int mnpd = (mf + 1) * (2 * nf + 1);
  const double inv_nfp = 1.0 / s_.nfp;

  Eigen::Map<const Eigen::VectorXd> sin_singular(grpmn_sin_singular.data(),
                                                 mnpd * numLocal);
  grpmn_sin += sin_singular * inv_nfp;

  if (s_.lasym) {
    Eigen::Map<const Eigen::VectorXd> cos_singular(grpmn_cos_singular.data(),
                                                   mnpd * numLocal);
    grpmn_cos += cos_singular * inv_nfp;
  }
}  // AccumulateFullGrpmn

void LaplaceSolver::PerformToroidalFourierTransforms() {
  EnsureLegacyGrpmn();
  EnsureLegacyKernelScratch();
  bcos.setZero();
  bsin.setZero();
  if (s_.lasym) {
    bcos_asym.setZero();
    bsin_asym.setZero();
  }

  Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic,
                                 Eigen::RowMajor>>
      gstore_mat(gstore_symm.data(), s_.nThetaReduced, s_.nZeta);

  Eigen::MatrixXd bcos_mat = cosnv_scaled * gstore_mat.transpose();
  Eigen::MatrixXd bsin_mat = sinnv_scaled * gstore_mat.transpose();

  Eigen::MatrixXd bcos_mat_asym;
  Eigen::MatrixXd bsin_mat_asym;
  if (s_.lasym) {
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic,
                                   Eigen::RowMajor>>
        gstore_asym_mat(gstore_asym.data(), s_.nThetaReduced, s_.nZeta);
    bcos_mat_asym = cosnv_scaled * gstore_asym_mat.transpose();
    bsin_mat_asym = sinnv_scaled * gstore_asym_mat.transpose();
  }

  for (int n = 0; n < nf + 1; ++n) {
    for (int l = 0; l < s_.nThetaReduced; ++l) {
      const int idx_l_posn = (nf + n) * s_.nThetaReduced + l;
      bcos[idx_l_posn] = bcos_mat(n, l);
      bsin[idx_l_posn] = bsin_mat(n, l);

      if (n > 0) {
        const int idx_l_negn = (nf - n) * s_.nThetaReduced + l;
        bcos[idx_l_negn] = bcos_mat(n, l);
        bsin[idx_l_negn] = -bsin_mat(n, l);
      }

      if (s_.lasym) {
        bcos_asym[idx_l_posn] = bcos_mat_asym(n, l);
        bsin_asym[idx_l_posn] = bsin_mat_asym(n, l);
        if (n > 0) {
          const int idx_l_negn = (nf - n) * s_.nThetaReduced + l;
          bcos_asym[idx_l_negn] = bcos_mat_asym(n, l);
          bsin_asym[idx_l_negn] = -bsin_mat_asym(n, l);
        }
      }
    }  // l
  }  // n

  const int mnpd = (mf + 1) * (2 * nf + 1);
  actemp.setZero();
  astemp.setZero();
  if (s_.lasym) {
    actemp_cos.setZero();
    astemp_cos.setZero();
  }

  for (int l = 0; l < s_.nThetaEff; ++l) {
    for (int k = 0; k < s_.nZeta; ++k) {
      const int klp = l * s_.nZeta + k;
      if (klp < tp_.ztMin || klp >= tp_.ztMax) continue;

      const int klpRel = klp - tp_.ztMin;

      Eigen::VectorXd cosn_k = cosnv_scaled.col(k);
      Eigen::VectorXd sinn_k = sinnv_scaled.col(k);

      for (int mn = 0; mn < mnpd; ++mn) {
        const double grpmn_sin_val = grpmn_sin[mn * numLocal + klpRel];
        const double grpmn_cos_val =
            s_.lasym ? grpmn_cos[mn * numLocal + klpRel] : 0.0;

        for (int n = 0; n < nf + 1; ++n) {
          const int idx_a_posn =
              (mn * (2 * nf + 1) + (nf + n)) * s_.nThetaEff + l;
          actemp[idx_a_posn] += cosn_k[n] * grpmn_sin_val;
          astemp[idx_a_posn] += sinn_k[n] * grpmn_sin_val;
          if (s_.lasym) {
            actemp_cos[idx_a_posn] += cosn_k[n] * grpmn_cos_val;
            astemp_cos[idx_a_posn] += sinn_k[n] * grpmn_cos_val;
          }
        }
      }
    }
  }

  for (int mn = 0; mn < mnpd; ++mn) {
    for (int n = 1; n < nf + 1; ++n) {
      for (int l = 0; l < s_.nThetaEff; ++l) {
        const int idx_a_posn =
            (mn * (2 * nf + 1) + (nf + n)) * s_.nThetaEff + l;
        const int idx_a_negn =
            (mn * (2 * nf + 1) + (nf - n)) * s_.nThetaEff + l;

        actemp[idx_a_negn] = actemp[idx_a_posn];
        astemp[idx_a_negn] = -astemp[idx_a_posn];
        if (s_.lasym) {
          actemp_cos[idx_a_negn] = actemp_cos[idx_a_posn];
          astemp_cos[idx_a_negn] = -astemp_cos[idx_a_posn];
        }
      }
    }
  }
}  // PerformToroidalFourierTransforms

void LaplaceSolver::PerformPoloidalFourierTransforms() {
  const int mnpd = (mf + 1) * (2 * nf + 1);
  EnsureLegacyKernelScratch();
  EnsureLegacyAmats();
  bvec_sin.setZero();
  amat_sin_sin.setZero();
  if (s_.lasym) {
    bvec_cos.setZero();
    amat_sin_cos.setZero();
    amat_cos_sin.setZero();
    amat_cos_cos.setZero();
  }

  for (int all_n = 0; all_n < 2 * nf + 1; ++all_n) {
    Eigen::Map<const Eigen::VectorXd> bcos_n(
        bcos.data() + all_n * s_.nThetaReduced, s_.nThetaReduced);
    Eigen::Map<const Eigen::VectorXd> bsin_n(
        bsin.data() + all_n * s_.nThetaReduced, s_.nThetaReduced);

    Eigen::VectorXd result_sin =
        sinmui_scaled.transpose() * bcos_n - cosmui_scaled.transpose() * bsin_n;

    for (int m = 0; m < mf + 1; ++m) {
      bvec_sin[all_n * (mf + 1) + m] = result_sin[m];
    }

    if (s_.lasym) {
      Eigen::Map<const Eigen::VectorXd> bcos_asym_n(
          bcos_asym.data() + all_n * s_.nThetaReduced, s_.nThetaReduced);
      Eigen::Map<const Eigen::VectorXd> bsin_asym_n(
          bsin_asym.data() + all_n * s_.nThetaReduced, s_.nThetaReduced);

      Eigen::VectorXd result_cos = cosmui_scaled.transpose() * bcos_asym_n +
                                   sinmui_scaled.transpose() * bsin_asym_n;
      for (int m = 0; m < mf + 1; ++m) {
        bvec_cos[all_n * (mf + 1) + m] = result_cos[m];
      }
    }
  }  // all_n

  for (int mn = 0; mn < mnpd; ++mn) {
    for (int all_n = 0; all_n < 2 * nf + 1; ++all_n) {
      Eigen::VectorXd actemp_l(s_.nThetaReduced);
      Eigen::VectorXd astemp_l(s_.nThetaReduced);

      const int base_idx = (mn * (2 * nf + 1) + all_n) * s_.nThetaEff;
      for (int l = 0; l < s_.nThetaReduced; ++l) {
        actemp_l[l] = actemp[base_idx + l];
        astemp_l[l] = astemp[base_idx + l];
      }

      if (!s_.lasym) {
        Eigen::VectorXd result_ss = sinmui_scaled.transpose() * actemp_l -
                                    cosmui_scaled.transpose() * astemp_l;
        for (int m = 0; m < mf + 1; ++m) {
          const int idx_amat = (all_n * (mf + 1) + m) * mnpd + mn;
          amat_sin_sin[idx_amat] = result_ss[m];
        }
      } else {
        Eigen::VectorXd ac_odd(s_.nThetaReduced), as_even(s_.nThetaReduced);
        Eigen::VectorXd ac_even(s_.nThetaReduced), as_odd(s_.nThetaReduced);
        for (int l = 0; l < s_.nThetaReduced; ++l) {
          const int rl = (s_.nThetaEven - l) % s_.nThetaEven;
          const double a = actemp[base_idx + l];
          const double ar = actemp[base_idx + rl];
          const double b = astemp[base_idx + l];
          const double br = astemp[base_idx + rl];
          ac_odd[l] = 0.5 * (a - ar);
          as_even[l] = 0.5 * (b + br);
          ac_even[l] = 0.5 * (a + ar);
          as_odd[l] = 0.5 * (b - br);
        }

        Eigen::VectorXd result_ss = sinmui_scaled.transpose() * ac_odd -
                                    cosmui_scaled.transpose() * as_even;
        Eigen::VectorXd result_sc = cosmui_scaled.transpose() * ac_even +
                                    sinmui_scaled.transpose() * as_odd;
        for (int m = 0; m < mf + 1; ++m) {
          const int idx_amat = (all_n * (mf + 1) + m) * mnpd + mn;
          amat_sin_sin[idx_amat] = result_ss[m];
          amat_sin_cos[idx_amat] = result_sc[m];
        }

        Eigen::VectorXd cac_so(s_.nThetaReduced), cas_so(s_.nThetaReduced);
        Eigen::VectorXd cac_co(s_.nThetaReduced), cas_co(s_.nThetaReduced);
        for (int l = 0; l < s_.nThetaReduced; ++l) {
          const int rl = (s_.nThetaEven - l) % s_.nThetaEven;
          const double ca = actemp_cos[base_idx + l];
          const double car = actemp_cos[base_idx + rl];
          const double cb = astemp_cos[base_idx + l];
          const double cbr = astemp_cos[base_idx + rl];
          cac_so[l] = 0.5 * (ca - car);
          cas_so[l] = 0.5 * (cb + cbr);
          cac_co[l] = 0.5 * (ca + car);
          cas_co[l] = 0.5 * (cb - cbr);
        }

        Eigen::VectorXd result_cs = sinmui_scaled.transpose() * cac_so -
                                    cosmui_scaled.transpose() * cas_so;
        Eigen::VectorXd result_cc = cosmui_scaled.transpose() * cac_co +
                                    sinmui_scaled.transpose() * cas_co;
        for (int m = 0; m < mf + 1; ++m) {
          const int idx_amat = (all_n * (mf + 1) + m) * mnpd + mn;
          amat_cos_sin[idx_amat] = result_cs[m];
          amat_cos_cos[idx_amat] = result_cc[m];
        }
      }
    }  // all_n
  }  // mn
}  // PerformPoloidalFourierTransforms

void LaplaceSolver::BuildMatrix() {
  const int mnpd = (mf + 1) * (2 * nf + 1);
  const int mnpd_dim = s_.lasym ? 2 * mnpd : mnpd;
  EnsureLegacyAmats();

  const std::size_t matrix_size =
      static_cast<std::size_t>(mnpd_dim) * static_cast<std::size_t>(mnpd_dim);
  const int num_threads = tp_.get_num_threads();
  const int thread_id = tp_.get_thread_id();
  const std::size_t needed =
      static_cast<std::size_t>(num_threads) * matrix_size;
  double* reduce_base = reduce_slots_.data();
  if (reduce_slots_.size() < needed) {
#ifdef _OPENMP
#pragma omp single
#endif  // _OPENMP
    {
      if (static_cast<std::size_t>(team_->legacy_matrix_reduce_slots.size()) <
          needed) {
        team_->legacy_matrix_reduce_slots.resize(
            static_cast<Eigen::Index>(needed));
      }
    }
    // Implicit barrier at the end of omp single publishes the buffer.
    reduce_base = team_->legacy_matrix_reduce_slots.data();
  }
  double* const slot =
      reduce_base + static_cast<std::size_t>(thread_id) * matrix_size;
  std::fill_n(slot, matrix_size, 0.0);
  if (!s_.lasym) {
    Eigen::Map<Eigen::VectorXd> slot_map(slot, mnpd * mnpd);
    slot_map = amat_sin_sin;
  } else {
    const int stride = mnpd_dim;
    for (int j = 0; j < mnpd; ++j) {
      for (int i = 0; i < mnpd; ++i) {
        const int src = j * mnpd + i;
        slot[i + j * stride] = amat_sin_sin[src];
        slot[i + (j + mnpd) * stride] = amat_sin_cos[src];
        slot[(i + mnpd) + j * stride] = amat_cos_sin[src];
        slot[(i + mnpd) + (j + mnpd) * stride] = amat_cos_cos[src];
      }
    }
  }
  SumOverThreads(slot, matrix_size, thread_id, num_threads, reduce_base,
                 matrixShare.data());

#ifdef _OPENMP
#pragma omp single
#endif  // _OPENMP
  {
    for (int mnp = 0; mnp < mnpd; ++mnp) {
      for (int all_n = 0; all_n < nf; ++all_n) {
        const int m = 0;
        if (!s_.lasym) {
          matrixShare[(mnp * (2 * nf + 1) + all_n) * (mf + 1) + m] = 0.0;
        } else {
          const int row = all_n * (mf + 1) + m;
          matrixShare[row + mnp * mnpd_dim] = 0.0;
          matrixShare[row + (mnp + mnpd) * mnpd_dim] = 0.0;
          matrixShare[(row + mnpd) + mnp * mnpd_dim] = 0.0;
          matrixShare[(row + mnpd) + (mnp + mnpd) * mnpd_dim] = 0.0;
        }
      }
    }

    if (!s_.lasym) {
      for (int mn = 0; mn < mnpd; ++mn) {
        matrixShare[mn * mnpd + mn] += 0.5;
      }
    } else {
      const int stride = mnpd_dim;
      const int mn0 = nf * (mf + 1);
      for (int mn = 0; mn < mnpd; ++mn) {
        matrixShare[mn + mn * stride] += 0.5;
        matrixShare[(mn + mnpd) + (mn + mnpd) * stride] += 0.5;
      }
      matrixShare[(mn0 + mnpd) + (mn0 + mnpd) * stride] += 0.5;
    }
  }
}  // BuildMatrix

void LaplaceSolver::DecomposeMatrix() {
  const int mnpd = (mf + 1) * (2 * nf + 1);
  const int mnpd_dim = s_.lasym ? 2 * mnpd : mnpd;

#ifdef VMECPP_USE_LAPACK
  if (mnpd_dim <= 0) {
    return;
  }
  const std::size_t mat_elems =
      static_cast<std::size_t>(mnpd_dim) * mnpd_dim;
  team_->lu_matrix.assign(matrixShare.data(), matrixShare.data() + mat_elems);
  team_->ipiv.resize(mnpd_dim);
  team_->lu_dim = mnpd_dim;
  const int blas_threads =
      (mnpd_dim >= 128) ? std::max(1, tp_.get_num_threads()) : 1;
  OpenBlasThreadGuard guard(blas_threads);
  int info = 0;
  dgetrf_(&mnpd_dim, &mnpd_dim, team_->lu_matrix.data(), &mnpd_dim,
          team_->ipiv.data(), &info);
  CHECK_EQ(info, 0) << "singular matrix in LaplaceSolver::DecomposeMatrix "
                       "(dgetrf info="
                    << info << ")";
#else
  Eigen::Map<const Eigen::MatrixXd> matrix_map(matrixShare.data(), mnpd_dim,
                                               mnpd_dim);
  lu_decomposition_->compute(matrix_map);

  CHECK((lu_decomposition_->matrixLU().diagonal().array() != 0.0).all())
      << "singular matrix in LaplaceSolver::DecomposeMatrix";
#endif
}  // DecomposeMatrix

void LaplaceSolver::SolveForPotential(
    const Eigen::VectorXd& bvec_sin_singular,
    const Eigen::VectorXd& bvec_cos_singular) {
  const int mnpd = (mf + 1) * (2 * nf + 1);
  const int mnpd_dim = s_.lasym ? 2 * mnpd : mnpd;
  const double inv_nfp = 1.0 / s_.nfp;

  const int num_threads = tp_.get_num_threads();
  const int thread_id = tp_.get_thread_id();
  CHECK_GE(reduce_slots_.size(),
           static_cast<std::size_t>(num_threads) * mnpd_dim);
  double* const slot =
      reduce_slots_.data() + static_cast<std::size_t>(thread_id) * mnpd_dim;
  std::fill_n(slot, mnpd_dim, 0.0);
  {
    Eigen::Map<Eigen::VectorXd> slot_sin(slot, mnpd);
    Eigen::Map<const Eigen::VectorXd> singular_sin(bvec_sin_singular.data(),
                                                   mnpd);
    slot_sin = bvec_sin + singular_sin * inv_nfp;

    if (s_.lasym) {
      Eigen::Map<Eigen::VectorXd> slot_cos(slot + mnpd, mnpd);
      Eigen::Map<const Eigen::VectorXd> singular_cos(bvec_cos_singular.data(),
                                                     mnpd);
      slot_cos = bvec_cos + singular_cos * inv_nfp;
    }
  }
  SumOverThreads(slot, mnpd_dim, tp_.get_thread_id(), tp_.get_num_threads(),
                 reduce_slots_.data(), bvecShare.data());

#ifdef _OPENMP
#pragma omp single
#endif  // _OPENMP
  {
    for (int all_n = 0; all_n < nf; ++all_n) {
      const int m = 0;
      bvecShare[all_n * (mf + 1) + m] = 0.0;
      if (s_.lasym) {
        bvecShare[mnpd + all_n * (mf + 1) + m] = 0.0;
      }
    }

#ifdef VMECPP_USE_LAPACK
    CHECK_EQ(team_->lu_dim, mnpd_dim);
    const int blas_threads =
        (mnpd_dim >= 1024) ? std::max(1, tp_.get_num_threads()) : 1;
    OpenBlasThreadGuard guard(blas_threads);
    char trans = 'N';
    int nrhs = 1;
    int info = 0;
    dgetrs_(&trans, &mnpd_dim, &nrhs, team_->lu_matrix.data(), &mnpd_dim,
            team_->ipiv.data(), bvecShare.data(), &mnpd_dim, &info);
    CHECK_EQ(info, 0) << "LaplaceSolver::SolveForPotential dgetrs failed "
                         "(info="
                      << info << ")";
#else
    Eigen::Map<const Eigen::VectorXd> rhs(bvecShare.data(), mnpd_dim);
    solution_ = lu_decomposition_->solve(rhs);
    Eigen::Map<Eigen::VectorXd>(bvecShare.data(), mnpd_dim) = solution_;
#endif
  }
}  // SolveForPotential

}  // namespace vmecpp
