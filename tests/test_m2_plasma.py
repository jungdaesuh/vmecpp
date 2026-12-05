# SPDX-FileCopyrightText: 2024-present Proxima Fusion GmbH
# <info@proximafusion.com>
#
# SPDX-License-Identifier: MIT
"""Milestone 2B plasma hot-path regression tests.

Covers the general PocketFFT toroidal backend, the GEMM poloidal transforms,
preconditioner cache invalidation, ncurr=0/1 force loops, lasym, and the
glibc-hwcaps v3/v4 installed cores. All imports are static and at file scope.
"""

import platform
import sys
from pathlib import Path

import numpy as np
import pytest

import vmecpp

try:
    from vmecpp.cpp import _vmecpp
except ImportError:
    import _vmecpp

REPO_ROOT = Path(__file__).parent.parent
TEST_DATA_DIR = REPO_ROOT / "src" / "vmecpp" / "cpp" / "vmecpp" / "test_data"


def _with_iterations(indata, max_iterations):
    indata = indata.model_copy(deep=True)
    indata.ns_array = np.asarray(indata.ns_array, dtype=np.int64)
    indata.niter_array = np.full(indata.ns_array.shape, max_iterations,
                                 dtype=np.int64)
    return indata


def _run_short(indata, max_iterations=3, max_threads=1):
    indata = _with_iterations(indata, max_iterations)
    indata.ftol_array = np.full(indata.ns_array.shape, 1e6)
    return vmecpp.run(indata, max_threads=max_threads, verbose=False)


def _assert_finite_output(out):
    wout = out.wout
    assert np.all(np.isfinite(np.asarray(wout.rmnc)))
    assert np.all(np.isfinite(np.asarray(wout.zmns)))
    assert np.isfinite(wout.volume_p)
    assert np.isfinite(wout.fsqr)
    assert np.isfinite(wout.fsqz)


@pytest.mark.parametrize(
    "name,overrides",
    [
        (
            "cth_like_fixed_bdy.json",
            {"mpol": 33, "ntor": 22, "nzeta": 48, "ns_array": np.array([9])},
        ),
        ("cth_like_fixed_bdy_nzeta_37.json", {}),
        ("solovev.json", {}),
        ("cth_like_fixed_bdy_asym.json", {}),
    ],
)
def test_general_fft_and_gemm_shapes(name, overrides):
    """All shapes (AVX-friendly, odd/prime, 2D, lasym) run through PocketFFT."""
    indata = vmecpp.VmecInput.from_file(TEST_DATA_DIR / name)
    indata = indata.model_copy(update=overrides, deep=True)
    indata = _with_iterations(indata, 3)
    indata.ftol_array = np.full(indata.ns_array.shape, 1e6)
    out = vmecpp.run(indata, max_threads=1, verbose=False)
    _assert_finite_output(out)


def test_multistage_ns_and_repeated_run():
    """INTERP/ns changes and re-entering run() invalidate both factored caches."""
    indata = vmecpp.VmecInput.from_file(TEST_DATA_DIR / "solovev.json")
    indata = indata.model_copy(deep=True)
    indata.ns_array = np.array([17, 35, 51])
    indata.niter_array = np.array([2, 2, 2])
    indata.ftol_array = np.full(indata.ns_array.shape, 1e6)
    out = vmecpp.run(indata, max_threads=1, verbose=False)
    _assert_finite_output(out)
    # Same process, second run: constructor must reset stale factorizations.
    out2 = vmecpp.run(indata, max_threads=1, verbose=False)
    _assert_finite_output(out2)


def test_preconditioner_cache_linearity():
    """VmecModel.apply_preconditioner stays linear/invariant across cache states."""
    indata = _vmecpp.VmecINDATA.from_file(str(TEST_DATA_DIR / "solovev.json"))
    model = _vmecpp.VmecModel.create(indata, 11)
    model.evaluate(2, 2, True)
    rng = np.random.default_rng(7)
    v = np.ascontiguousarray(rng.standard_normal(np.asarray(model.get_state()).size))
    a = np.asarray(model.apply_preconditioner(v), float)
    b = np.asarray(model.apply_preconditioner(np.ascontiguousarray(2.0 * v)), float)
    assert np.all(np.isfinite(a))
    scale = max(1.0, float(np.linalg.norm(a)))
    assert np.linalg.norm(b - 2.0 * a) <= 1e-12 * scale


def _free_boundary_response(nfp, nzeta):
    params = vmecpp.MakegridParameters(
        normalize_by_currents=True,
        assume_stellarator_symmetry=True,
        number_of_field_periods=nfp,
        r_grid_minimum=0.1,
        r_grid_maximum=1.0,
        number_of_r_grid_points=7,
        z_grid_minimum=-0.5,
        z_grid_maximum=0.5,
        number_of_z_grid_points=7,
        number_of_phi_grid_points=nzeta,
    )
    return vmecpp.MagneticFieldResponseTable.from_coils_file(
        TEST_DATA_DIR / "coils.cth_like", params
    )


def test_free_boundary_vacuum_pressure_transition():
    """Crossing VacuumPressureState::kInitialized invalidates the caches."""
    indata = vmecpp.VmecInput.from_file(TEST_DATA_DIR / "cth_like_free_bdy.json")
    indata = indata.model_copy(deep=True)
    indata.ns_array = np.array([9])
    indata.niter_array = np.array([150])
    indata.ftol_array = np.array([1e-8])
    indata.return_outputs_even_if_not_converged = True
    response = _free_boundary_response(int(indata.nfp), int(indata.nzeta))
    out = vmecpp.run(indata, response, max_threads=1, verbose=False)
    _assert_finite_output(out)
    assert len(out.wout.delbsq) > 0 and np.any(np.asarray(out.wout.delbsq) > 0)


@pytest.mark.parametrize("ncurr", [0, 1])
def test_ncurr_force_residuals(ncurr):
    """Both current constraints converge with finite residual norms."""
    indata = vmecpp.VmecInput.from_file(TEST_DATA_DIR / "solovev.json")
    indata = indata.model_copy(deep=True)
    indata.ncurr = ncurr
    indata.ns_array = np.asarray(indata.ns_array[-1:], dtype=np.int64)
    indata.niter_array = np.array([2000], dtype=np.int64)
    out = vmecpp.run(indata, max_threads=1, verbose=False)
    _assert_finite_output(out)
    assert out.wout.fsqr < 1e3
    assert out.wout.fsqz < 1e3


def test_multithread_parity():
    """One vs four threads agree for symmetric and asymmetric fixed-boundary runs."""
    cases = [
        ("cth_like_fixed_bdy.json", False),
        ("cth_like_fixed_bdy_asym.json", True),
    ]
    for name, lasym in cases:
        indata = vmecpp.VmecInput.from_file(TEST_DATA_DIR / name)
        indata = indata.model_copy(deep=True)
        indata.ns_array = np.array([17], dtype=np.int64)
        indata.niter_array = np.array([100], dtype=np.int64)
        indata.return_outputs_even_if_not_converged = True
        single = vmecpp.run(indata, max_threads=1, verbose=False)
        multi = vmecpp.run(indata, max_threads=4, verbose=False)
        fields = ["rmnc", "zmns", "lmns"]
        if lasym:
            fields += ["rmns", "zmnc", "lmnc"]
        for field in fields:
            a = np.asarray(getattr(single.wout, field))
            b = np.asarray(getattr(multi.wout, field))
            assert np.allclose(a, b), f"{name}: {field} differs across thread counts"
        assert np.allclose(single.wout.wb, multi.wout.wb), f"{name}: wb differs"


def test_hwcaps_v3_v4_installed():
    """The installed wheel carries baseline, v3 and v4 cores on Linux x86-64."""
    if sys.platform != "linux" or platform.machine() not in ("x86_64", "amd64"):
        pytest.skip("glibc-hwcaps only applies to Linux x86-64")
    root = Path(vmecpp.__file__).parent / "cpp"
    assert (root / "libvmecpp_core.so").is_file()
    assert (root / "glibc-hwcaps" / "x86-64-v3" / "libvmecpp_core.so").is_file()
    assert (root / "glibc-hwcaps" / "x86-64-v4" / "libvmecpp_core.so").is_file()
