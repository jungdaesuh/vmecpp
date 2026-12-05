// SPDX-FileCopyrightText: 2024-present Proxima Fusion GmbH
// <info@proximafusion.com>
//
// SPDX-License-Identifier: MIT
#ifndef VMECPP_VMEC_IDEAL_MHD_MODEL_FFT_TOROIDAL_H_
#define VMECPP_VMEC_IDEAL_MHD_MODEL_FFT_TOROIDAL_H_

// General PocketFFT-backed toroidal transforms. Unlike the old FFTX path this
// header is always compiled: the plan covers every (nZeta, mpol) shape with
// nZeta >= 2. PocketFFT never spawns threads (POCKETFFT_NO_MULTITHREADING), so
// the plans are safe to use inside the OpenMP radial loops; plan exec is const
// and read-only.
#include <complex>
#include <memory>

#include <Eigen/Dense>

#include "vmecpp/common/flow_control/flow_control.h"
#include "vmecpp/common/fourier_basis_fast_poloidal/fourier_basis_fast_poloidal.h"
#include "vmecpp/common/sizes/sizes.h"
#include "vmecpp/common/util/util.h"
#include "vmecpp/vmec/fourier_forces/fourier_forces.h"
#include "vmecpp/vmec/fourier_geometry/fourier_geometry.h"
#include "vmecpp/vmec/ideal_mhd_model/dft_data.h"
#include "vmecpp/vmec/radial_partitioning/radial_partitioning.h"
#include "vmecpp/vmec/radial_profiles/radial_profiles.h"

namespace pocketfft {
namespace detail {
template <typename T0>
class pocketfft_r;
}  // namespace detail
}  // namespace pocketfft

namespace vmecpp {

// Pre-computed real FFT plan for toroidal (zeta) transforms of length n.
//
// The batched executors use the [nZeta, n_batch] memory layout (nZeta outer,
// n_batch contiguous). This is exactly the [K, M_p] row-major layout of the
// poloidal GEMM, so both synthesis and analysis are transposition-free:
//   c2r: constants [nhalf, n_batch] -> real [nZeta, n_batch]
//   r2c: real [nZeta, n_batch] -> constants [nhalf, n_batch]
// Chunks of vlen contiguous batch lanes are transformed with PocketFFT's SIMD
// vector type (8 doubles on AVX-512, 4 on AVX2, 2 on SSE2); the remainder runs
// scalar.
class ToroidalFftPlans {
 public:
  ToroidalFftPlans(int n, int nfp, int mpol);
  ~ToroidalFftPlans();

  ToroidalFftPlans(const ToroidalFftPlans&) = delete;
  ToroidalFftPlans& operator=(const ToroidalFftPlans&) = delete;
  ToroidalFftPlans(ToroidalFftPlans&&) = delete;
  ToroidalFftPlans& operator=(ToroidalFftPlans&&) = delete;

  // Transform length (= nZeta).
  int n;
  // Half-spectrum size: n/2 + 1.
  int nhalf;
  // Number of field periods.
  int nfp;
  // Number of poloidal modes (set at construction).
  int mpol;

  // Legacy FFTX batch size kept so existing tests/benchmarks compile.
  static constexpr int kBatch = 12;

  bool kernels_available() const { return plan_ != nullptr && n >= 2; }

  // Batched synthesis. X is [nhalf, n_batch] (X[i * n_batch + j]); out is
  // [n, n_batch]. Every output entry is overwritten.
  void ExecBatchedC2R(const std::complex<double>* X, double* out,
                      int n_batch) const;
  // Batched analysis. in is [n, n_batch]; out is [nhalf, n_batch].
  void ExecBatchedR2C(const double* in, std::complex<double>* out,
                      int n_batch) const;

 private:
  std::unique_ptr<pocketfft::detail::pocketfft_r<double>> plan_;
};

// FFT-accelerated forward transform: Fourier coefficients -> real space.
void FourierToReal3DSymmFastPoloidalFft(
    const FourierGeometry& physical_x, const Eigen::VectorXd& xmpq,
    const RadialPartitioning& r, const Sizes& s, const RadialProfiles& rp,
    const FourierBasisFastPoloidal& fb, const ToroidalFftPlans& plans,
    RealSpaceGeometry& m_geometry);

// FFT-accelerated inverse transform: real-space forces -> Fourier coefficients.
void ForcesToFourier3DSymmFastPoloidalFft(
    const RealSpaceForces& d, const Eigen::VectorXd& xmpq,
    const RadialPartitioning& rp, const FlowControl& fc, const Sizes& s,
    const FourierBasisFastPoloidal& fb, const ToroidalFftPlans& plans,
    VacuumPressureState vacuum_pressure_state,
    FourierForces& m_physical_forces);

// Non-stellarator-symmetric (lasym) mirrors. Same layout guarantees.
void FourierToReal3DAsymFastPoloidalFft(
    const FourierGeometry& physical_x, const Eigen::VectorXd& xmpq,
    const RadialPartitioning& r, const Sizes& s, const RadialProfiles& rp,
    const FourierBasisFastPoloidal& fb, const ToroidalFftPlans& plans,
    RealSpaceGeometry& m_geometry);

void ForcesToFourier3DAsymFastPoloidalFft(
    const RealSpaceForces& d, const Eigen::VectorXd& xmpq,
    const RadialPartitioning& rp, const FlowControl& fc, const Sizes& s,
    const FourierBasisFastPoloidal& fb, const ToroidalFftPlans& plans,
    VacuumPressureState vacuum_pressure_state,
    FourierForces& m_physical_forces);

}  // namespace vmecpp

#endif  // VMECPP_VMEC_IDEAL_MHD_MODEL_FFT_TOROIDAL_H_
