// SPDX-FileCopyrightText: 2024-present Proxima Fusion GmbH
// <info@proximafusion.com>
//
// SPDX-License-Identifier: MIT
#include "vmecpp/free_boundary/nestor/nestor.h"

#include <cmath>

namespace vmecpp {

Nestor::Nestor(const Sizes* s, const TangentialPartitioning* tp,
               const MagneticFieldFunction* magnetic_field,
               std::span<double> matrixShare, std::span<double> bvecShare,
               std::span<double> bSqVacShare,
               Eigen::PartialPivLU<Eigen::MatrixXd>* lu_decomposition,
               std::span<double> vacuum_b_r_share,
               std::span<double> vacuum_b_phi_share,
               std::span<double> vacuum_b_z_share,
               std::span<double> reduce_slots)
    : FreeBoundaryBase(s, tp, magnetic_field, bSqVacShare, vacuum_b_r_share,
                       vacuum_b_phi_share, vacuum_b_z_share),
      nf(s_.ntor),
      mf(s_.mpol + 1),
      si_(s, &fb_, tp, &sg_, nf, mf),
      ri_(s, tp, &sg_),
      ls_(s, &fb_, tp, nf, mf, matrixShare, lu_decomposition, bvecShare,
          reduce_slots),
      bvecShare(bvecShare),
      reduce_slots_(reduce_slots) {
  int numLocal = tp_.ztMax - tp_.ztMin;

  potU.setZero(numLocal);
  potV.setZero(numLocal);

  bSubU.setZero(numLocal);
  bSubV.setZero(numLocal);

  // Owned poloidal rows: the tangential partitioning is a contiguous slice of
  // kl = l * nZeta + k, so a thread owns floor(ztMin / nZeta) .. floor((ztMax -
  // 1) / nZeta).
  if (numLocal > 0) {
    l_min_ = tp_.ztMin / s_.nZeta;
    l_max_ = (tp_.ztMax - 1) / s_.nZeta;
    num_l_owned_ = l_max_ - l_min_ + 1;
  }

  cosmu_owned_.resize(num_l_owned_, mf + 1);
  sinmu_owned_.resize(num_l_owned_, mf + 1);
  for (int l_local = 0; l_local < num_l_owned_; ++l_local) {
    const int l = l_min_ + l_local;
    const int lr = (l < s_.nThetaReduced) ? l : (s_.nThetaEven - l);
    const double sgnmu = (l < s_.nThetaReduced) ? 1.0 : -1.0;
    for (int m = 0; m <= mf; ++m) {
      const int idx_lm = lr * (s_.mnyq2 + 1) + m;
      cosmu_owned_(l_local, m) = fb_.cosmu[idx_lm] / fb_.mscale[m];
      sinmu_owned_(l_local, m) =
          sgnmu * fb_.sinmu[idx_lm] / fb_.mscale[m];
    }
  }

  cosnv_scaled_.resize(nf + 1, s_.nZeta);
  sinnv_scaled_.resize(nf + 1, s_.nZeta);
  for (int a = 0; a <= nf; ++a) {
    for (int k = 0; k < s_.nZeta; ++k) {
      cosnv_scaled_(a, k) = fb_.cosnv[a * s_.nZeta + k] / fb_.nscale[a];
      sinnv_scaled_(a, k) = fb_.sinnv[a * s_.nZeta + k] / fb_.nscale[a];
    }
  }

  m_ps_even_.setZero(mf + 1, nf + 1);
  m_ps_odd_.setZero(mf + 1, nf + 1);
  n_ps_even_.setZero(mf + 1, nf + 1);
  n_ps_odd_.setZero(mf + 1, nf + 1);
  if (s_.lasym) {
    m_pc_even_.setZero(mf + 1, nf + 1);
    m_pc_odd_.setZero(mf + 1, nf + 1);
    n_pc_even_.setZero(mf + 1, nf + 1);
    n_pc_odd_.setZero(mf + 1, nf + 1);
  }
  u_c_.setZero(num_l_owned_, nf + 1);
  u_s_.setZero(num_l_owned_, nf + 1);
  v_c_.setZero(num_l_owned_, nf + 1);
  v_s_.setZero(num_l_owned_, nf + 1);
  pot_u_2d_.setZero(num_l_owned_, s_.nZeta);
  pot_v_2d_.setZero(num_l_owned_, s_.nZeta);
}

absl::StatusOr<bool> Nestor::update(
    const std::span<const double> rCC, const std::span<const double> rSS,
    const std::span<const double> rSC, const std::span<const double> rCS,
    const std::span<const double> zSC, const std::span<const double> zCS,
    const std::span<const double> zCC, const std::span<const double> zSS,
    int signOfJacobian, const std::span<const double> rAxis,
    const std::span<const double> zAxis, double* bSubUVac, double* bSubVVac,
    double netToroidalCurrent, int ivacskip,
    const VmecCheckpoint& vmec_checkpoint, bool at_checkpoint_iteration) {
  if (vmec_checkpoint == VmecCheckpoint::VAC1_VACUUM &&
      at_checkpoint_iteration) {
    return true;
  }

  bool fullUpdate = (ivacskip == 0);

  sg_.update(rCC, rSS, rSC, rCS, zSC, zCS, zCC, zSS, signOfJacobian,
             fullUpdate);
  if (vmec_checkpoint == VmecCheckpoint::VAC1_SURFACE &&
      at_checkpoint_iteration) {
    return true;
  }

  // Carried to the end: collective regions below must be reached by all.
  const absl::Status external_field_status =
      ef_.update(rAxis, zAxis, netToroidalCurrent);
  if (vmec_checkpoint == VmecCheckpoint::VAC1_BEXTERN &&
      at_checkpoint_iteration) {
    return true;
  }

  const bool fused_path = (vmec_checkpoint == VmecCheckpoint::NONE);
  if (fused_path) {
    si_.update(ef_.bDotN, fullUpdate, /*populate_grpmn=*/false);
  } else {
    si_.update(ef_.bDotN, fullUpdate);
  }
  if (vmec_checkpoint == VmecCheckpoint::VAC1_ANALYT &&
      at_checkpoint_iteration) {
    return true;
  }

  if (fullUpdate) {
    if (fused_path) {
      // Fused full update: fold Green's-function rows directly into the
      // Laplace solver, accumulate singular integrals into per-thread grpmn
      // rows, and avoid materializing full greenp / grpmn / actemp / amat
      // intermediates.
      ri_.updateFused(
          ef_.bDotN,
          [&](int /*klpRel*/, int k_local,
              std::span<const double> greenp_row) {
            ls_.TransformGreensFunctionDerivativeForKlp(k_local, greenp_row);
          },
          [&](int lp, int k_start, int k_end) {
            const int k_count = k_end - k_start;
            const int klRel_start = lp * s_.nZeta + k_start - tp_.ztMin;
            si_.accumulateGrpmnForLpRow(
                klRel_start, k_count, lp, k_start,
                ls_.MutableGrpmnSinRowL(), ls_.MutableGrpmnCosRowL(),
                1.0 / s_.nfp);
            ls_.FinishLpToroidalTransform(lp, k_start, k_count);
          });
      ls_.SymmetriseSourceTerm(ri_.gstore);
      ls_.ComputeSourceBvec();
      ls_.AssembleMatrixRowPartitioned();

#ifdef _OPENMP
#pragma omp single
#endif  // _OPENMP
      ls_.DecomposeMatrix();
    } else {
      ri_.update(ef_.bDotN);
      if (vmec_checkpoint == VmecCheckpoint::VAC1_GREENF &&
          at_checkpoint_iteration) {
        return true;
      }

      ls_.TransformGreensFunctionDerivative(ri_.greenp);
      if (vmec_checkpoint == VmecCheckpoint::VAC1_FOURP &&
          at_checkpoint_iteration) {
        return true;
      }

      ls_.SymmetriseSourceTerm(ri_.gstore);
      if (vmec_checkpoint == VmecCheckpoint::VAC1_FOURI_SYMM &&
          at_checkpoint_iteration) {
        return true;
      }

      ls_.AccumulateFullGrpmn(si_.grpmn_sin, si_.grpmn_cos);
      ls_.PerformToroidalFourierTransforms();
      if (vmec_checkpoint == VmecCheckpoint::VAC1_FOURI_KV_DFT &&
          at_checkpoint_iteration) {
        return true;
      }

      ls_.PerformPoloidalFourierTransforms();
      ls_.BuildMatrix();
      if (vmec_checkpoint == VmecCheckpoint::VAC1_FOURI_KU_DFT &&
          at_checkpoint_iteration) {
        return true;
      }

#ifdef _OPENMP
#pragma omp single
#endif  // _OPENMP
      ls_.DecomposeMatrix();
      // No explicit barrier: the blocking 'omp single' above ends with an
      // implicit barrier publishing the LU decomposition.
    }
  }  // fullUpdate

  // virtual checkpoint, if maximum_iterations before next full Nestor update
  if ((vmec_checkpoint == VmecCheckpoint::VAC1_GREENF ||
       vmec_checkpoint == VmecCheckpoint::VAC1_FOURP ||
       vmec_checkpoint == VmecCheckpoint::VAC1_FOURI_SYMM ||
       vmec_checkpoint == VmecCheckpoint::VAC1_FOURI_KV_DFT ||
       vmec_checkpoint == VmecCheckpoint::VAC1_FOURI_KU_DFT ||
       vmec_checkpoint == VmecCheckpoint::UPDATE_TCON) &&
      at_checkpoint_iteration) {
    return true;
  }

  // bvec_cos is empty for the stellarator-symmetric case and is ignored by the
  // solver there, so a single call covers both the symmetric and lasym paths.
  ls_.SolveForPotential(si_.bvec_sin, si_.bvec_cos);

  if (vmec_checkpoint == VmecCheckpoint::VAC1_SOLVER &&
      at_checkpoint_iteration) {
    return true;
  }

  // thread-local tangential grid point range
  const int mnpd = (mf + 1) * (2 * nf + 1);

  potU.setZero();
  potV.setZero();

  // Inv-DFT as a separable 1D+1D contraction. The tangential potential is
  //   u_c(l,m) = sum_mu cosmu(l,m) * m_ps_even(m,n)
  //   u_s(l,m) = sum_mu sinmu(l,m) * m_ps_odd(m,n)
  // followed by a toroidal contraction against cosnv / sinnv. This is the
  // exact same sum as the former scalar loop, just factored by (m, n).
  if (num_l_owned_ > 0) {
    for (int m = 0; m <= mf; ++m) {
      for (int a = 0; a <= nf; ++a) {
        const int idx_pos = (nf + a) * (mf + 1) + m;
        const int idx_neg = (nf - a) * (mf + 1) + m;
        const double p_s_pos = bvecShare[idx_pos];
        const double p_s_neg = bvecShare[idx_neg];

        if (a == 0) {
          m_ps_even_(m, 0) = m * p_s_pos;
          m_ps_odd_(m, 0) = 0.0;
          n_ps_even_(m, 0) = 0.0;
          n_ps_odd_(m, 0) = 0.0;
          if (s_.lasym) {
            const double p_c_pos = bvecShare[mnpd + idx_pos];
            m_pc_even_(m, 0) = -m * p_c_pos;
            m_pc_odd_(m, 0) = 0.0;
            n_pc_even_(m, 0) = 0.0;
            n_pc_odd_(m, 0) = 0.0;
          }
        } else {
          const double ps_sum = p_s_pos + p_s_neg;
          const double ps_dif = p_s_pos - p_s_neg;
          m_ps_even_(m, a) = m * ps_sum;
          m_ps_odd_(m, a) = m * ps_dif;
          n_ps_even_(m, a) = (-a * s_.nfp) * ps_dif;
          n_ps_odd_(m, a) = (-a * s_.nfp) * ps_sum;

          if (s_.lasym) {
            const double p_c_pos = bvecShare[mnpd + idx_pos];
            const double p_c_neg = bvecShare[mnpd + idx_neg];
            const double pc_sum = p_c_pos + p_c_neg;
            const double pc_dif = p_c_pos - p_c_neg;
            m_pc_even_(m, a) = -m * pc_sum;
            m_pc_odd_(m, a) = m * pc_dif;
            n_pc_even_(m, a) = (a * s_.nfp) * pc_dif;
            n_pc_odd_(m, a) = (-a * s_.nfp) * pc_sum;
          }
        }
      }  // a
    }  // m

    // Stage 1: poloidal transform (owned rows x modes).
    u_c_.noalias() = cosmu_owned_ * m_ps_even_;
    u_s_.noalias() = sinmu_owned_ * m_ps_odd_;
    v_c_.noalias() = cosmu_owned_ * n_ps_even_;
    v_s_.noalias() = sinmu_owned_ * n_ps_odd_;
    if (s_.lasym) {
      u_c_.noalias() += sinmu_owned_ * m_pc_even_;
      u_s_.noalias() += cosmu_owned_ * m_pc_odd_;
      v_c_.noalias() += sinmu_owned_ * n_pc_even_;
      v_s_.noalias() += cosmu_owned_ * n_pc_odd_;
    }

    // Stage 2: toroidal transform, then copy the owned tangential slice.
    pot_u_2d_.noalias() = u_c_ * cosnv_scaled_;
    pot_u_2d_.noalias() += u_s_ * sinnv_scaled_;
    pot_v_2d_.noalias() = v_c_ * cosnv_scaled_;
    pot_v_2d_.noalias() += v_s_ * sinnv_scaled_;

    for (int kl = tp_.ztMin; kl < tp_.ztMax; ++kl) {
      const int l = kl / s_.nZeta;
      const int k = kl % s_.nZeta;
      potU[kl - tp_.ztMin] = pot_u_2d_(l - l_min_, k);
      potV[kl - tp_.ztMin] = pot_v_2d_(l - l_min_, k);
    }

  }  // num_l_owned_ > 0

  // compute net covariant magnetic field components on surface
  double local_bSubUVac = 0.0;
  double local_bSubVVac = 0.0;
  for (int kl = tp_.ztMin; kl < tp_.ztMax; ++kl) {
    bSubU[kl - tp_.ztMin] = potU[kl - tp_.ztMin] + ef_.bSubU[kl - tp_.ztMin];
    bSubV[kl - tp_.ztMin] = potV[kl - tp_.ztMin] + ef_.bSubV[kl - tp_.ztMin];

    int l = kl / s_.nZeta;
    local_bSubUVac += bSubU[kl - tp_.ztMin] * s_.wInt[l];
    local_bSubVVac += bSubV[kl - tp_.ztMin] * s_.wInt[l];
  }
  local_bSubUVac *= signOfJacobian * 2.0 * M_PI;

  // Fuse both surface integrals into one width-2 fold using the tail of
  // reduce_slots_ for the 2-element totals when capacity permits.
  const int num_threads = tp_.get_num_threads();
  const int thread_id = tp_.get_thread_id();
  if (static_cast<int>(reduce_slots_.size()) >= 2 * num_threads + 2) {
    const double local_bsub[2] = {local_bSubUVac, local_bSubVVac};
    double* const bsub_totals = reduce_slots_.data() + 2 * num_threads;
    SumOverThreads(local_bsub, 2, thread_id, num_threads, reduce_slots_.data(),
                   bsub_totals);
#ifdef _OPENMP
#pragma omp single
#endif  // _OPENMP
    {
      *bSubUVac = bsub_totals[0];
      *bSubVVac = bsub_totals[1];
    }
  } else {
    SumOverThreads(&local_bSubUVac, 1, thread_id, num_threads,
                   reduce_slots_.data(), bSubUVac);
    SumOverThreads(&local_bSubVVac, 1, thread_id, num_threads,
                   reduce_slots_.data(), bSubVVac);
  }

  // compute magnetic pressure from co- and contravariant B_vac components
  for (int kl = tp_.ztMin; kl < tp_.ztMax; ++kl) {
    // metric elements, without the Nestors-specific normalizations
    double guu = sg_.guu[kl - tp_.ztMin];
    double guv = sg_.guv[kl - tp_.ztMin] * s_.nfp * 0.5;
    double gvv = sg_.gvv[kl - tp_.ztMin] * s_.nfp * s_.nfp;

    double det = guu * gvv - guv * guv;

    // compute contravariant magnetic field components
    // by inverting the inverse transform (as used in VMEC to go from bContra to
    // bCov)
    double bSupU =
        (gvv * bSubU[kl - tp_.ztMin] - guv * bSubV[kl - tp_.ztMin]) / det;
    double bSupV =
        (-guv * bSubU[kl - tp_.ztMin] + guu * bSubV[kl - tp_.ztMin]) / det;

    // magnetic pressure from vacuum: |B|^2/2
    bSqVacShare[kl] =
        (bSubU[kl - tp_.ztMin] * bSupU + bSubV[kl - tp_.ztMin] * bSupV) * 0.5;

    // cylindrical components of vacuum magnetic field.
    // rub/rvb/zub/zvb are full-range (offset 0) for lasym, thread-local
    // otherwise (see SurfaceGeometry::derivedSurfaceQuantities); r1b is
    // always full-range.
    const int derivOffset = s_.lasym ? 0 : tp_.ztMin;
    vacuum_b_r_share_[kl] =
        sg_.rub[kl - derivOffset] * bSupU + sg_.rvb[kl - derivOffset] * bSupV;
    vacuum_b_phi_share_[kl] = sg_.r1b[kl] * bSupV;
    vacuum_b_z_share_[kl] =
        sg_.zub[kl - derivOffset] * bSupU + sg_.zvb[kl - derivOffset] * bSupV;
  }  // kl

  // ... done ...

  if (vmec_checkpoint == VmecCheckpoint::VAC1_BSQVAC &&
      at_checkpoint_iteration) {
    return true;
  }

  // No closing barrier: writes above are thread-local slices or published by
  // SumOverThreads' implicit single barrier, and IdealMhdModel::update
  // synchronizes the team immediately after update() returns.

  // All collective regions are done, so it is safe to report now.
  if (!external_field_status.ok()) {
    return external_field_status;
  }

  return false;
}

const SingularIntegrals& Nestor::GetSingularIntegrals() const {
  return si_;
}  // GetSingularIntegrals

const RegularizedIntegrals& Nestor::GetRegularizedIntegrals() const {
  return ri_;
}  // GetRegularizedIntegrals

const LaplaceSolver& Nestor::GetLaplaceSolver() const {
  return ls_;
}  // GetLaplaceSolver

}  // namespace vmecpp
