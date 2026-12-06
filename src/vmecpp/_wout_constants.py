"""Constants shared by the JAX wout stage and the modules that must not import JAX.

This module itself must never import JAX, so that ``import vmecpp`` does not
pull in the JAX runtime.
"""

from __future__ import annotations

import sys
from typing import Any

import numpy as np

MU_0 = 4.0e-7 * np.pi


WOUT_QUANTITIES = (
    "rmnc",
    "zmns",
    "lmns",
    "lmns_full",
    "gmnc",
    "bmnc",
    "bsubumnc",
    "bsubvmnc",
    "bsubsmns",
    "bsupumnc",
    "bsupvmnc",
    "currumnc",
    "currvmnc",
    "rmns",
    "zmnc",
    "lmnc",
    "lmnc_full",
    "gmns",
    "bmns",
    "bsubumns",
    "bsubvmns",
    "bsubsmnc",
    "bsupumns",
    "bsupvmns",
    "currumns",
    "currvmns",
    "raxis_cc",
    "zaxis_cs",
    "raxis_cs",
    "zaxis_cc",
    "iotas",
    "iotaf",
    "q_factor",
    "phi",
    "phipf",
    "phips",
    "chi",
    "chipf",
    "presf",
    "pres",
    "mass",
    "vp",
    "buco",
    "bvco",
    "jcuru",
    "jcurv",
    "jdotb",
    "bdotb",
    "bdotgradv",
    "specw",
    "over_r",
    "beta_vol",
    "equif",
    "DMerc",
    "DShear",
    "DWell",
    "DCurr",
    "DGeod",
    "wb",
    "wp",
    "rmax_surf",
    "rmin_surf",
    "zmax_surf",
    "aspect",
    "betatotal",
    "betapol",
    "betator",
    "betaxis",
    "b0",
    "rbtor0",
    "rbtor",
    "IonLarmor",
    "volavgB",
    "ctor",
    "Aminor_p",
    "Rmajor_p",
    "volume",
)
"""The ``VmecWOut`` fields computed by :func:`wout_quantities`.

The non-stellarator-symmetric fields are ``None`` for ``lasym=False``.
"""

UNKNOWN_DIAGNOSTICS: dict[str, Any] = {
    "ier_flag": -1,
    "niter": 0,
    "itfsq": 0,
    "fsqr": np.nan,
    "fsqz": np.nan,
    "fsql": np.nan,
    "fsqt": np.zeros(0),
    "force_residual_r": np.zeros(0),
    "force_residual_z": np.zeros(0),
    "force_residual_lambda": np.zeros(0),
    "delbsq": np.zeros(0),
    "lcfs_force": np.zeros(0),
    "restart_reason_timetrace": np.zeros(0, dtype=np.int64),
    "wdot": np.zeros(0),
}
"""Solver diagnostics of a ``VmecWOut`` whose solve is not observable, e.g. under
``jax.jit``: ``ier_flag = -1``, NaN residuals and empty traces."""


PROFILE_PARAMETERS = {
    "am": "pmass_type",
    "pres_scale": "pmass_type",
    "ai": "piota_type",
    "ac": "pcurr_type",
    "curtor": "pcurr_type",
}
"""The differentiable profile fields and the profile type each belongs to."""


def register_jax_pytrees_if_loaded() -> None:
    """Register vmecpp's pytrees if JAX is already imported."""
    vmecpp_module = sys.modules.get("vmecpp")
    if vmecpp_module is None or "jax" not in sys.modules:
        return
    register = getattr(vmecpp_module, "_ensure_jax_pytrees_registered", None)
    if register is not None:
        register()
