# SPDX-FileCopyrightText: 2026 Proxima Fusion GmbH <info@proximafusion.com>
#
# SPDX-License-Identifier: MIT
"""NESTOR vacuum overhaul: threading, lasym, axisymmetric and current parity."""

import ctypes
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import vmecpp

TEST_DATA_DIR = Path(__file__).parent.parent / "src/vmecpp/cpp/vmecpp/test_data"


def _load(name: str, mgrid: str) -> vmecpp.VmecInput:
    vmec_input = vmecpp.VmecInput.from_file(TEST_DATA_DIR / name)
    vmec_input.mgrid_file = str(TEST_DATA_DIR / mgrid)
    return vmec_input


def _run(vmec_input: vmecpp.VmecInput, max_threads: int) -> vmecpp.VmecOutput:
    return vmecpp.run(vmec_input, max_threads=max_threads, verbose=False)


def _assert_close(name: str, actual, reference, rtol: float = 1e-8) -> None:
    actual = np.asarray(actual)
    reference = np.asarray(reference)
    scale = max(float(np.max(np.abs(reference))), 1e-30)
    np.testing.assert_allclose(
        actual,
        reference,
        rtol=rtol,
        atol=rtol * scale,
        err_msg=name,
    )


def _assert_output_parity(actual: vmecpp.VmecOutput,
                          reference: vmecpp.VmecOutput,
                          vmec_input: vmecpp.VmecInput) -> None:
    _assert_close("volume", actual.wout.volume, reference.wout.volume, 1e-9)
    for name in ("rmnc", "zmns", "potvac"):
        _assert_close(name, getattr(actual.wout, name),
                      getattr(reference.wout, name))
    if vmec_input.lasym:
        for name in ("rmns", "zmnc"):
            _assert_close(name, getattr(actual.wout, name),
                          getattr(reference.wout, name))
    ftol = float(np.asarray(vmec_input.ftol_array)[-1])
    for name in ("fsqr", "fsqz", "fsql"):
        assert getattr(actual.wout, name) <= ftol, name


def test_multithread_parity_cth_like():
    """T=1, T=4 and T=8 produce the same free-boundary equilibrium."""
    vmec_input = _load("cth_like_free_bdy.json", "mgrid_cth_like.nc")
    reference = _run(vmec_input, max_threads=1)
    for max_threads in (4, 8):
        actual = _run(vmec_input, max_threads=max_threads)
        _assert_output_parity(actual, reference, vmec_input)


def test_lasym_free_boundary_multithread_parity():
    """The full four-quadrant lasym system is thread-count independent."""
    vmec_input = _load("cth_like_free_bdy_asym.json", "mgrid_cth_like_asym.nc")
    reference = _run(vmec_input, max_threads=1)
    actual = _run(vmec_input, max_threads=4)
    _assert_output_parity(actual, reference, vmec_input)
    assert np.any(np.abs(np.asarray(reference.wout.rmns)) > 1e-10)


def test_axisymmetric_free_boundary_multithread_parity():
    """nZeta == 1 (nf == 0) free-boundary run is thread-count independent."""
    vmec_input = _load("solovev_free_bdy.json", "mgrid_solovev.nc")
    reference = _run(vmec_input, max_threads=1)
    actual = _run(vmec_input, max_threads=4)
    _assert_output_parity(actual, reference, vmec_input)


@pytest.mark.parametrize("curtor", [0.0, 43229.08092460368])
def test_net_toroidal_current_paths(curtor):
    """Zero-current early exit and nonzero Hanson-Hirshman Biot-Savart agree."""
    vmec_input = _load("cth_like_free_bdy.json", "mgrid_cth_like.nc")
    vmec_input = vmec_input.model_copy(update={"curtor": curtor})
    reference = _run(vmec_input, max_threads=1)
    actual = _run(vmec_input, max_threads=4)
    _assert_output_parity(actual, reference, vmec_input)


def test_repeated_runs_same_process():
    """Repeated runs in one process reuse/clean up the shared team state."""
    vmec_input = _load("cth_like_free_bdy.json", "mgrid_cth_like.nc")
    first = _run(vmec_input, max_threads=4)
    second = _run(vmec_input, max_threads=4)
    _assert_output_parity(second, first, vmec_input)


def test_multigrid_free_boundary_vacuum_team_rebuild():
    """Rebuilding the vacuum team when num_threads grows across multigrid steps."""
    vmec_input = _load("cth_like_free_bdy.json", "mgrid_cth_like.nc")
    # ns=7 caps num_threads to 3 while ns=15 raises it to 7 under max_threads=8,
    # forcing Vmec::SetupVacuumSolvers() to rebuild fb_vac_ and tp_vac_.
    vmec_input = vmec_input.model_copy(
        update={
            "ns_array": np.array([7, 15], dtype=np.int64),
            "niter_array": np.array([200, 1000], dtype=np.int64),
            "ftol_array": np.array([1e-6, 1e-10], dtype=np.float64),
        }
    )
    reference = _run(vmec_input, max_threads=1)
    actual = _run(vmec_input, max_threads=8)
    _assert_output_parity(actual, reference, vmec_input)


def _core_links_openblas() -> bool:
    """Return True if the loaded libvmecpp_core.so links OpenBLAS."""
    if sys.platform != "linux":
        return False
    maps_path = Path("/proc/self/maps")
    if not maps_path.exists():
        return False
    core_paths = sorted(
        {
            parts[5]
            for line in maps_path.read_text().splitlines()
            if "libvmecpp_core.so" in line
            and len(parts := line.split(maxsplit=5)) == 6
        }
    )
    for core_path in core_paths:
        try:
            proc = subprocess.run(
                ["ldd", core_path],
                capture_output=True,
                text=True,
                check=False,
            )
        except OSError:
            return False
        if "openblas" in proc.stdout.lower():
            return True
    return False


def test_openblas_thread_count_preserved():
    """The OpenBLAS thread guard restores the caller's previous thread count."""
    if not _core_links_openblas():
        pytest.skip(
            "vmecpp core is built without OpenBLAS/LAPACK (VMECPP_USE_LAPACK=OFF)"
        )
    try:
        lib = ctypes.CDLL("libopenblas.so.0")
    except OSError as exc:
        pytest.skip(f"libopenblas.so.0 not available: {exc}")
    try:
        get_num_threads = lib.openblas_get_num_threads
        set_num_threads = lib.openblas_set_num_threads
    except AttributeError as exc:
        pytest.skip(f"OpenBLAS thread-count API not available: {exc}")

    orig = get_num_threads()
    try:
        set_num_threads(3)
        assert get_num_threads() == 3
        vmec_input = _load("cth_like_free_bdy.json", "mgrid_cth_like.nc")
        vmec_input = vmec_input.model_copy(
            update={"vacuum_mpol": 8, "vacuum_ntor": 8}
        )
        vmecpp.run(vmec_input, max_threads=4, verbose=False)
        assert get_num_threads() == 3
    finally:
        set_num_threads(orig)
