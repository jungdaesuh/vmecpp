// SPDX-FileCopyrightText: 2024-present Proxima Fusion GmbH
// <info@proximafusion.com>
//
// SPDX-License-Identifier: MIT
#ifndef VMECPP_VMEC_IDEAL_MHD_MODEL_MHDFORCE_KERNEL_H_
#define VMECPP_VMEC_IDEAL_MHD_MODEL_MHDFORCE_KERNEL_H_

#include <Eigen/Dense>

#include <algorithm>
#include <cstring>
#include <utility>

namespace vmecpp {

// Real-space MHD force-density assembly (armn/azmn/brmn/bzmn and, in 3D,
// crmn/czmn, even+odd parity) from the half-grid pressure, Jacobian, metric and
// contravariant field. This is the sixth and last force-chain kernel; together
// with the Jacobian/metric/B^contra/B_cov/pressure kernels it forms the local
// map geometry -> force density whose Jacobian (composed with the linear
// spectral transforms) is the exact MHD force Hessian.
//
// Shared between IdealMhdModel::computeMHDForces and the Enzyme autodiff path.
// The Eigen arithmetic is preserved verbatim from the solver; only storage is
// flat buffers (Eigen::Map), so it is allocation-free and the result is
// bit-for-bit identical. The half-grid "inside/outside" handover scratch
// (X_i/X_o) and the surface averages (X_avg/X_wavg) are caller-owned buffers of
// length nZnT, reused across surfaces.
inline void ComputeMHDForceDensity(
    // full-grid geometry, indexed (jF - nsMinF1) * nZnT + kl
    const double* __restrict__ r1_e, const double* __restrict__ r1_o,
    const double* __restrict__ ru_e, const double* __restrict__ ru_o,
    const double* __restrict__ zu_e, const double* __restrict__ zu_o,
    const double* __restrict__ z1_o, const double* __restrict__ rv_e,
    const double* __restrict__ rv_o, const double* __restrict__ zv_e,
    const double* __restrict__ zv_o,
    // half-grid quantities, indexed (jH - nsMinH) * nZnT + kl
    const double* __restrict__ r12, const double* __restrict__ ru12,
    const double* __restrict__ zu12, const double* __restrict__ rs,
    const double* __restrict__ zs, const double* __restrict__ tau,
    const double* __restrict__ totalPressure,
    const double* __restrict__ gsqrt, const double* __restrict__ bsupu,
    const double* __restrict__ bsupv,
    // profiles
    const double* __restrict__ sqrtSF, const double* __restrict__ sqrtSH,
    // inside-handover scratch (length nZnT)
    double* __restrict__ P_i, double* __restrict__ rup_i,
    double* __restrict__ zup_i, double* __restrict__ rsp_i,
    double* __restrict__ zsp_i, double* __restrict__ taup_i,
    double* __restrict__ gbubu_i, double* __restrict__ gbubv_i,
    double* __restrict__ gbvbv_i,
    // outside + average scratch (length nZnT)
    double* __restrict__ P_o, double* __restrict__ rup_o,
    double* __restrict__ zup_o, double* __restrict__ rsp_o,
    double* __restrict__ zsp_o, double* __restrict__ taup_o,
    double* __restrict__ gbubu_o, double* __restrict__ gbubv_o,
    double* __restrict__ gbvbv_o, double* __restrict__ P_avg,
    double* __restrict__ P_wavg, double* __restrict__ gbubu_avg,
    double* __restrict__ gbubu_wavg, double* __restrict__ gbvbv_avg,
    double* __restrict__ gbvbv_wavg, double* __restrict__ gbubv_avg,
    double* __restrict__ gbubv_wavg,
    // sizes / flags
    double deltaS, int nZnT, int nsMinF, int nsMinF1, int nsMinH, int nsMaxH,
    int jMaxRZ, bool lthreed,
    // outputs, indexed (jF - nsMinF) * nZnT + kl
    double* __restrict__ armn_e, double* __restrict__ armn_o,
    double* __restrict__ azmn_e, double* __restrict__ azmn_o,
    double* __restrict__ brmn_e, double* __restrict__ brmn_o,
    double* __restrict__ bzmn_e, double* __restrict__ bzmn_o,
    double* __restrict__ crmn_e, double* __restrict__ crmn_o,
    double* __restrict__ czmn_e, double* __restrict__ czmn_o) {
  (void)P_avg;
  (void)P_wavg;
  (void)gbubu_avg;
  (void)gbubu_wavg;
  (void)gbvbv_avg;
  (void)gbvbv_wavg;
  (void)gbubv_avg;
  (void)gbubv_wavg;

  double* pP_i = P_i;
  double* prup_i = rup_i;
  double* pzup_i = zup_i;
  double* prsp_i = rsp_i;
  double* pzsp_i = zsp_i;
  double* ptaup_i = taup_i;
  double* pgbubu_i = gbubu_i;
  double* pgbubv_i = gbubv_i;
  double* pgbvbv_i = gbvbv_i;
  double* pP_o = P_o;
  double* prup_o = rup_o;
  double* pzup_o = zup_o;
  double* prsp_o = rsp_o;
  double* pzsp_o = zsp_o;
  double* ptaup_o = taup_o;
  double* pgbubu_o = gbubu_o;
  double* pgbubv_o = gbubv_o;
  double* pgbvbv_o = gbvbv_o;

  double sqrtSHi = 1.0;
  if (nsMinF > 0) {
    const int j0 = nsMinH;
    for (int kl = 0; kl < nZnT; ++kl) {
      const int iHalf = (j0 - nsMinH) * nZnT + kl;
      const double p = r12[iHalf] * totalPressure[iHalf];
      pP_i[kl] = p;
      prup_i[kl] = ru12[iHalf] * p;
      pzup_i[kl] = zu12[iHalf] * p;
      prsp_i[kl] = rs[iHalf] * p;
      pzsp_i[kl] = zs[iHalf] * p;
      ptaup_i[kl] = tau[iHalf] * totalPressure[iHalf];
      pgbubu_i[kl] = gsqrt[iHalf] * bsupu[iHalf] * bsupu[iHalf];
      pgbubv_i[kl] = gsqrt[iHalf] * bsupu[iHalf] * bsupv[iHalf];
      pgbvbv_i[kl] = gsqrt[iHalf] * bsupv[iHalf] * bsupv[iHalf];
    }
    sqrtSHi = sqrtSH[j0 - nsMinH];
  } else {
    std::memset(pP_i, 0, sizeof(double) * nZnT);
    std::memset(prup_i, 0, sizeof(double) * nZnT);
    std::memset(pzup_i, 0, sizeof(double) * nZnT);
    std::memset(prsp_i, 0, sizeof(double) * nZnT);
    std::memset(pzsp_i, 0, sizeof(double) * nZnT);
    std::memset(ptaup_i, 0, sizeof(double) * nZnT);
    std::memset(pgbubu_i, 0, sizeof(double) * nZnT);
    std::memset(pgbubv_i, 0, sizeof(double) * nZnT);
    std::memset(pgbvbv_i, 0, sizeof(double) * nZnT);
  }
  std::memset(pP_o, 0, sizeof(double) * nZnT);
  std::memset(prup_o, 0, sizeof(double) * nZnT);
  std::memset(pzup_o, 0, sizeof(double) * nZnT);
  std::memset(prsp_o, 0, sizeof(double) * nZnT);
  std::memset(pzsp_o, 0, sizeof(double) * nZnT);
  std::memset(ptaup_o, 0, sizeof(double) * nZnT);
  std::memset(pgbubu_o, 0, sizeof(double) * nZnT);
  std::memset(pgbubv_o, 0, sizeof(double) * nZnT);
  std::memset(pgbvbv_o, 0, sizeof(double) * nZnT);

  // Three small tile-local loops per surface keep the live register set tiny
  // so GCC emits AVX-512 zmm code with no stack spills. The 256-point tile
  // keeps the 18 scratch arrays (36 KiB) hot in the 48 KiB L1d.
  auto force_surface = [&]<bool kHasOuter, bool kThreeD>(int jF) {
    static constexpr int kTile = 256;
    const double sFull = sqrtSF[jF - nsMinF1] * sqrtSF[jF - nsMinF1];
    double sqrtSHo = 1.0;
    const int out_base = kHasOuter ? (jF - nsMinH) * nZnT : 0;
    if constexpr (kHasOuter) {
      sqrtSHo = sqrtSH[jF - nsMinH];
    }

    const int g_off = (jF - nsMinF1) * nZnT;
    const int f_off = (jF - nsMinF) * nZnT;
    const double invDS = 1.0 / deltaS;
    const double invSHo = 1.0 / sqrtSHo;
    const double invSHi = 1.0 / sqrtSHi;
    const double hpo = 0.5 * invSHo;
    const double hpi = 0.5 * invSHi;
    const double hso = 0.5 * sqrtSHo;
    const double hsi = 0.5 * sqrtSHi;

    const double* __restrict__ r1e = r1_e + g_off;
    const double* __restrict__ r1o = r1_o + g_off;
    const double* __restrict__ rue = ru_e + g_off;
    const double* __restrict__ ruo = ru_o + g_off;
    const double* __restrict__ zue = zu_e + g_off;
    const double* __restrict__ zuo = zu_o + g_off;
    const double* __restrict__ z1o = z1_o + g_off;
    const double* __restrict__ rve = kThreeD ? (rv_e + g_off) : nullptr;
    const double* __restrict__ rvo = kThreeD ? (rv_o + g_off) : nullptr;
    const double* __restrict__ zve = kThreeD ? (zv_e + g_off) : nullptr;
    const double* __restrict__ zvo = kThreeD ? (zv_o + g_off) : nullptr;

    const double* __restrict__ si_P = pP_i;
    const double* __restrict__ si_rup = prup_i;
    const double* __restrict__ si_zup = pzup_i;
    const double* __restrict__ si_rsp = prsp_i;
    const double* __restrict__ si_zsp = pzsp_i;
    const double* __restrict__ si_taup = ptaup_i;
    const double* __restrict__ si_gbubu = pgbubu_i;
    const double* __restrict__ si_gbubv = pgbubv_i;
    const double* __restrict__ si_gbvbv = pgbvbv_i;

    double* __restrict__ so_P = pP_o;
    double* __restrict__ so_rup = prup_o;
    double* __restrict__ so_zup = pzup_o;
    double* __restrict__ so_rsp = prsp_o;
    double* __restrict__ so_zsp = pzsp_o;
    double* __restrict__ so_taup = ptaup_o;
    double* __restrict__ so_gbubu = pgbubu_o;
    double* __restrict__ so_gbubv = pgbubv_o;
    double* __restrict__ so_gbvbv = pgbvbv_o;

    double* __restrict__ armn_e_p = armn_e + f_off;
    double* __restrict__ armn_o_p = armn_o + f_off;
    double* __restrict__ azmn_e_p = azmn_e + f_off;
    double* __restrict__ azmn_o_p = azmn_o + f_off;
    double* __restrict__ brmn_e_p = brmn_e + f_off;
    double* __restrict__ brmn_o_p = brmn_o + f_off;
    double* __restrict__ bzmn_e_p = bzmn_e + f_off;
    double* __restrict__ bzmn_o_p = bzmn_o + f_off;
    double* __restrict__ crmn_e_p = kThreeD ? (crmn_e + f_off) : nullptr;
    double* __restrict__ crmn_o_p = kThreeD ? (crmn_o + f_off) : nullptr;
    double* __restrict__ czmn_e_p = kThreeD ? (czmn_e + f_off) : nullptr;
    double* __restrict__ czmn_o_p = kThreeD ? (czmn_o + f_off) : nullptr;

    for (int kl0 = 0; kl0 < nZnT; kl0 += kTile) {
      const int kl1 = std::min(kl0 + kTile, nZnT);

      // Loop 1: outside half-grid quantities (or their zero extension).
      if constexpr (kHasOuter) {
        for (int kl = kl0; kl < kl1; ++kl) {
          const int iHalf = out_base + kl;
          const double p = r12[iHalf] * totalPressure[iHalf];
          so_P[kl] = p;
          so_rup[kl] = ru12[iHalf] * p;
          so_zup[kl] = zu12[iHalf] * p;
          so_rsp[kl] = rs[iHalf] * p;
          so_zsp[kl] = zs[iHalf] * p;
          so_taup[kl] = tau[iHalf] * totalPressure[iHalf];
          so_gbubu[kl] = gsqrt[iHalf] * bsupu[iHalf] * bsupu[iHalf];
          so_gbubv[kl] = gsqrt[iHalf] * bsupu[iHalf] * bsupv[iHalf];
          so_gbvbv[kl] = gsqrt[iHalf] * bsupv[iHalf] * bsupv[iHalf];
        }
      } else {
        for (int kl = kl0; kl < kl1; ++kl) {
          so_P[kl] = 0.0;
          so_rup[kl] = 0.0;
          so_zup[kl] = 0.0;
          so_rsp[kl] = 0.0;
          so_zsp[kl] = 0.0;
          so_taup[kl] = 0.0;
          so_gbubu[kl] = 0.0;
          so_gbubv[kl] = 0.0;
          so_gbvbv[kl] = 0.0;
        }
      }

      // Loop 2: poloidal force components.
      for (int kl = kl0; kl < kl1; ++kl) {
        const double Po = so_P[kl];
        const double Pi = si_P[kl];
        const double zupo = so_zup[kl];
        const double zupi = si_zup[kl];
        const double rupo = so_rup[kl];
        const double rupi = si_rup[kl];
        const double taupo = so_taup[kl];
        const double taupi = si_taup[kl];
        const double gbvbvo = so_gbvbv[kl];
        const double gbvbvi = si_gbvbv[kl];

        const double P_avg = 0.5 * (Po + Pi);
        const double P_wavg = Po * hpo + Pi * hpi;
        const double gbvbv_avg = 0.5 * (gbvbvo + gbvbvi);
        const double gbvbv_wavg = gbvbvo * hso + gbvbvi * hsi;

        armn_e_p[kl] = (zupo - zupi) * invDS + 0.5 * (taupo + taupi) -
                       gbvbv_avg * r1e[kl] - gbvbv_wavg * r1o[kl];
        armn_o_p[kl] = (zupo * sqrtSHo - zupi * sqrtSHi) * invDS -
                       0.5 * P_wavg * zue[kl] - 0.5 * P_avg * zuo[kl] +
                       0.5 * (taupo * sqrtSHo + taupi * sqrtSHi) -
                       gbvbv_wavg * r1e[kl] - gbvbv_avg * r1o[kl] * sFull;
        azmn_e_p[kl] = -(rupo - rupi) * invDS;
        azmn_o_p[kl] = -(rupo * sqrtSHo - rupi * sqrtSHi) * invDS +
                       0.5 * P_wavg * rue[kl] + 0.5 * P_avg * ruo[kl];
      }

      // Loop 3: covariant-field force components (and the 3D extras).
      for (int kl = kl0; kl < kl1; ++kl) {
        const double Po = so_P[kl];
        const double Pi = si_P[kl];
        const double rspo = so_rsp[kl];
        const double rspi = si_rsp[kl];
        const double zspo = so_zsp[kl];
        const double zspi = si_zsp[kl];
        const double gbubuo = so_gbubu[kl];
        const double gbubui = si_gbubu[kl];
        const double gbvbvo = so_gbvbv[kl];
        const double gbvbvi = si_gbvbv[kl];

        const double P_avg = 0.5 * (Po + Pi);
        const double P_wavg = Po * hpo + Pi * hpi;
        const double gbubu_avg = 0.5 * (gbubuo + gbubui);
        const double gbubu_wavg = gbubuo * hso + gbubui * hsi;
        const double gbvbv_avg = 0.5 * (gbvbvo + gbvbvi);
        const double gbvbv_wavg = gbvbvo * hso + gbvbvi * hsi;

        double br_e = 0.5 * (zspo + zspi) + 0.5 * P_wavg * z1o[kl] -
                      gbubu_avg * rue[kl] - gbubu_wavg * ruo[kl];
        double br_o = 0.5 * (zspo * sqrtSHo + zspi * sqrtSHi) +
                      0.5 * P_avg * z1o[kl] - gbubu_wavg * rue[kl] -
                      gbubu_avg * ruo[kl] * sFull;
        double bz_e = -0.5 * (rspo + rspi) - 0.5 * P_wavg * r1o[kl] -
                      gbubu_avg * zue[kl] - gbubu_wavg * zuo[kl];
        double bz_o = -0.5 * (rspo * sqrtSHo + rspi * sqrtSHi) -
                      0.5 * P_avg * r1o[kl] - gbubu_wavg * zue[kl] -
                      gbubu_avg * zuo[kl] * sFull;

        if constexpr (kThreeD) {
          const double gbubvo = so_gbubv[kl];
          const double gbubvi = si_gbubv[kl];
          const double gbubv_avg = 0.5 * (gbubvo + gbubvi);
          const double gbubv_wavg = gbubvo * hso + gbubvi * hsi;
          const double rve_v = rve[kl];
          const double rvo_v = rvo[kl];
          const double zve_v = zve[kl];
          const double zvo_v = zvo[kl];
          br_e -= gbubv_avg * rve_v + gbubv_wavg * rvo_v;
          br_o -= gbubv_wavg * rve_v + gbubv_avg * rvo_v * sFull;
          bz_e -= gbubv_avg * zve_v + gbubv_wavg * zvo_v;
          bz_o -= gbubv_wavg * zve_v + gbubv_avg * zvo_v * sFull;
          crmn_e_p[kl] = gbubv_avg * rue[kl] + gbubv_wavg * ruo[kl] +
                         gbvbv_avg * rve_v + gbvbv_wavg * rvo_v;
          crmn_o_p[kl] = gbubv_wavg * rue[kl] + gbubv_avg * ruo[kl] * sFull +
                         gbvbv_wavg * rve_v + gbvbv_avg * rvo_v * sFull;
          czmn_e_p[kl] = gbubv_avg * zue[kl] + gbubv_wavg * zuo[kl] +
                         gbvbv_avg * zve_v + gbvbv_wavg * zvo_v;
          czmn_o_p[kl] = gbubv_wavg * zue[kl] + gbubv_avg * zuo[kl] * sFull +
                         gbvbv_wavg * zve_v + gbvbv_avg * zvo_v * sFull;
        }
        brmn_e_p[kl] = br_e;
        brmn_o_p[kl] = br_o;
        bzmn_e_p[kl] = bz_e;
        bzmn_o_p[kl] = bz_o;
      }
    }

    std::swap(pP_i, pP_o);
    std::swap(prup_i, prup_o);
    std::swap(pzup_i, pzup_o);
    std::swap(prsp_i, prsp_o);
    std::swap(pzsp_i, pzsp_o);
    std::swap(ptaup_i, ptaup_o);
    std::swap(pgbubu_i, pgbubu_o);
    std::swap(pgbubv_i, pgbubv_o);
    std::swap(pgbvbv_i, pgbvbv_o);
    sqrtSHi = sqrtSHo;
  };

  for (int jF = nsMinF; jF < jMaxRZ; ++jF) {
    const bool has_outer = (jF < nsMaxH);
    if (has_outer) {
      if (lthreed) {
        force_surface.template operator()<true, true>(jF);
      } else {
        force_surface.template operator()<true, false>(jF);
      }
    } else {
      if (lthreed) {
        force_surface.template operator()<false, true>(jF);
      } else {
        force_surface.template operator()<false, false>(jF);
      }
    }
  }
}

}  // namespace vmecpp

#endif  // VMECPP_VMEC_IDEAL_MHD_MODEL_MHDFORCE_KERNEL_H_
