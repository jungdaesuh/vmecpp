// SPDX-FileCopyrightText: 2024-present Proxima Fusion GmbH
// <info@proximafusion.com>
//
// SPDX-License-Identifier: MIT
#ifndef VMECPP_FREE_BOUNDARY_LAPLACE_SOLVER_LAPLACE_SOLVER_H_
#define VMECPP_FREE_BOUNDARY_LAPLACE_SOLVER_LAPLACE_SOLVER_H_

#include <Eigen/Dense>
#include <memory>
#include <span>
#include <vector>

#include "vmecpp/common/fourier_basis_fast_toroidal/fourier_basis_fast_toroidal.h"
#include "vmecpp/common/sizes/sizes.h"
#include "vmecpp/common/util/util.h"
#include "vmecpp/free_boundary/tangential_partitioning/tangential_partitioning.h"

namespace vmecpp {

// State shared by all per-thread LaplaceSolver instances of one vacuum solve.
// It is keyed by the shared lu_decomposition object and only touched in the
// LaplaceSolver constructor / destructor (never in the hot path).
struct LaplaceTeamState;

class LaplaceSolver {
 public:
  LaplaceSolver(const Sizes* s, const FourierBasisFastToroidal* fb,
                const TangentialPartitioning* tp, int nf, int mf,
                std::span<double> matrixShare,
                Eigen::PartialPivLU<Eigen::MatrixXd>* lu_decomposition,
                std::span<double> bvecShare, std::span<double> reduce_slots);

  ~LaplaceSolver();

  // ---- Legacy staged API (unit tests / checkpoint path) ------------------
  void TransformGreensFunctionDerivative(const Eigen::VectorXd& greenp);
  void SymmetriseSourceTerm(const Eigen::VectorXd& gstore);
  void AccumulateFullGrpmn(const Eigen::VectorXd& grpmn_sin_singular,
                           const Eigen::VectorXd& grpmn_cos_singular);
  void PerformToroidalFourierTransforms();
  void PerformPoloidalFourierTransforms();

  void BuildMatrix();
  void DecomposeMatrix();
  void SolveForPotential(const Eigen::VectorXd& bvec_sin_singular,
                         const Eigen::VectorXd& bvec_cos_singular = {});

  // ---- Fused full-update API used by Nestor when checkpoints are off -----
  void TransformGreensFunctionDerivativeForKlp(
      int k_local, std::span<const double> greenp_row);
  Eigen::MatrixXd& MutableGrpmnSinRowL() { return grpmn_sin_row_l_; }
  Eigen::MatrixXd& MutableGrpmnCosRowL() { return grpmn_cos_row_l_; }
  void FinishLpToroidalTransform(int lp, int k_start, int k_count);
  void ComputeSourceBvec();
  void AssembleMatrixRowPartitioned();

  // Green's function derivative Fourier transform, non-singular part,
  // stellarator-symmetric. Logically [mnpd x numLocal], column-major.
  Eigen::VectorXd grpmn_sin;

  // Non-stellarator-symmetric counterpart, same layout.
  Eigen::VectorXd grpmn_cos;

  // Symmetrized source term, [nThetaReduced x nZeta] row-major.
  Eigen::VectorXd gstore_symm;

  // Symmetrized cos-basis source term (lasym only).
  Eigen::VectorXd gstore_asym;

  // Fourier transform intermediate results for the sin-basis source.
  Eigen::VectorXd bcos;
  Eigen::VectorXd bsin;

  // Same for the cos-basis source (lasym only).
  Eigen::VectorXd bcos_asym;
  Eigen::VectorXd bsin_asym;

  // Legacy staged intermediate matrices; lazily allocated on first use.
  Eigen::VectorXd actemp;
  Eigen::VectorXd astemp;
  Eigen::VectorXd actemp_cos;
  Eigen::VectorXd astemp_cos;

  // Linear system blocks (legacy staged path only).
  Eigen::VectorXd bvec_sin;
  Eigen::VectorXd bvec_cos;
  Eigen::VectorXd amat_sin_sin;
  Eigen::VectorXd amat_sin_cos;
  Eigen::VectorXd amat_cos_sin;
  Eigen::VectorXd amat_cos_cos;

 private:
  void EnsureLegacyGrpmn();
  void EnsureLegacyKernelScratch();
  void EnsureLegacyAmats();

  const Sizes& s_;
  const FourierBasisFastToroidal& fb_;
  const TangentialPartitioning& tp_;

  int nf;
  int mf;

  // non-owning shared spans
  std::span<double> matrixShare;
  Eigen::PartialPivLU<Eigen::MatrixXd>* lu_decomposition_;
  std::span<double> bvecShare;
  std::span<double> reduce_slots_;

  // ----------------

  int numLocal;
  int thread_id_ = -1;

  // Pre-computed scaled Fourier basis matrices.
  Eigen::MatrixXd cosnv_scaled;
  Eigen::MatrixXd sinnv_scaled;
  Eigen::MatrixXd cosnv_scaled_t_;
  Eigen::MatrixXd sinnv_scaled_t_;
  Eigen::MatrixXd cosmui_scaled;
  Eigen::MatrixXd sinmui_scaled;

  // Precomputed full-range poloidal projection weights.
  Eigen::MatrixXd w_sin_odd_;
  Eigen::MatrixXd w_cos_even_;

  // Owned poloidal rows.
  int l_min_ = 0;
  int l_max_ = -1;
  int num_l_owned_ = 0;

  // Fused-path scratch, all L2 resident and reused across lp.
  Eigen::MatrixXd kernel_odd_;
  Eigen::MatrixXd kernel_even_;
  Eigen::MatrixXd g1_mat_;
  Eigen::MatrixXd g2_mat_;
  Eigen::MatrixXd gc_mat_;
  Eigen::MatrixXd gs_mat_;
  Eigen::MatrixXd grpmn_sin_row_l_;
  Eigen::MatrixXd grpmn_cos_row_l_;
  std::vector<Eigen::MatrixXd> ac_owned_;
  std::vector<Eigen::MatrixXd> as_owned_;
  std::vector<Eigen::MatrixXd> ac_cos_owned_;
  std::vector<Eigen::MatrixXd> as_cos_owned_;

  // Row partition of the assembled matrix (8-double/cache-line blocks).
  int row_start_ = 0;
  int row_end_ = 0;
  int n_rows_ = 0;

  Eigen::MatrixXd ac_n_;
  Eigen::MatrixXd as_n_;
  Eigen::MatrixXd p_sc_;
  Eigen::MatrixXd p_cs_;
  Eigen::MatrixXd p_cc_;
  Eigen::MatrixXd p_ss_;

  // Source-transform scratch.
  Eigen::MatrixXd src_bcos_mat_;
  Eigen::MatrixXd src_bsin_mat_;
  Eigen::MatrixXd src_bcos_mat_asym_;
  Eigen::MatrixXd src_bsin_mat_asym_;
  Eigen::VectorXd src_result_;

  Eigen::VectorXd solution_;

  std::shared_ptr<LaplaceTeamState> team_;
  const void* team_key_ = nullptr;

  // Legacy staged-path scratch (never allocated on the fused path).
  Eigen::VectorXd grpOdd;
  Eigen::VectorXd grpEvn;
};

}  // namespace vmecpp

#endif  // VMECPP_FREE_BOUNDARY_LAPLACE_SOLVER_LAPLACE_SOLVER_H_
