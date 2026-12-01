# SPDX-FileCopyrightText: 2024-present Proxima Fusion GmbH <info@proximafusion.com>
#
# SPDX-License-Identifier: MIT
"""Fresh-process checks that ``import vmecpp`` and C++ runs stay JAX-free.

``import vmecpp`` must not import JAX, so every check runs in its own subprocess
where no earlier import can mask a top-level ``import jax``.
"""

from __future__ import annotations

import importlib
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).parent.parent
SOLOVEV = REPO_ROOT / "examples" / "data" / "solovev.json"


def _run_python(code: str) -> str:
    result = subprocess.run(
        [sys.executable, "-c", code],
        cwd=REPO_ROOT,
        env=os.environ.copy(),
        text=True,
        capture_output=True,
        check=False,
        timeout=60,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout


def test_import_vmecpp_does_not_import_jax() -> None:
    _run_python(
        """
import sys
import vmecpp

assert "jax" not in sys.modules, "import vmecpp pulled in jax"
assert "vmecpp.geometry" not in sys.modules
assert "vmecpp.autodiff_wout" not in sys.modules
"""
    )


def test_wout_save_does_not_import_jax(tmp_path: Path) -> None:
    _run_python(
        f"""
import sys
import vmecpp

input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
output = vmecpp.run(input, verbose=False, max_threads=1)
output.wout.save({str(tmp_path / "wout.nc")!r})
assert "jax" not in sys.modules, "saving a wout pulled in jax"
"""
    )


@pytest.mark.parametrize("with_callback", [False, True])
def test_cpp_run_does_not_import_jax(with_callback: bool) -> None:
    callback = (
        """
def callback(state):
    state.iteration
    state.fsqr
    return None
"""
        if with_callback
        else ""
    )
    callback_arg = ", iteration_callback=callback" if with_callback else ""
    _run_python(
        f"""
import sys
import vmecpp

{callback}
input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
vmecpp.run(input, verbose=False, max_threads=1{callback_arg})
assert ("jax" in sys.modules) == {with_callback}, (
    "the callback decides whether the eager geometry conversion imports jax"
)
assert ("vmecpp.geometry" in sys.modules) == {with_callback}
"""
    )


_DEFAULT_GEOMETRY_RUN = """
import sys

import vmecpp

captured = {{}}


def callback(state):
    if not captured:
        captured["geometry"] = state.geometry
    return None


input = vmecpp.VmecInput.from_file({solovev!r})
vmecpp.run(input, verbose=False, max_threads=1, iteration_callback=callback)
assert captured, "the iteration callback never ran"
assert "jax" in sys.modules, "the default geometry path did not import jax"
from vmecpp import geometry

assert isinstance(captured["geometry"], geometry.Geometry)
"""


def test_default_geometry_imports_jax_on_demand() -> None:
    _run_python(_DEFAULT_GEOMETRY_RUN.format(solovev=str(SOLOVEV)))


def test_enable_x64_and_lazy_modules_work() -> None:
    _run_python(
        """
import sys
import vmecpp

with vmecpp.enable_x64(True):
    import jax
    assert jax.config.jax_enable_x64

from vmecpp import autodiff_wout, geometry

assert geometry.Geometry is not None
assert "MU_0" in autodiff_wout.__all__
assert "jax" in sys.modules
"""
    )


def test_lazy_jax_arrays_validate_and_serialize() -> None:
    _run_python(
        f"""
import json
import sys

import numpy as np
import vmecpp

assert "jax" not in sys.modules
with vmecpp.enable_x64(True):
    input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
    input = vmecpp.VmecInput.model_validate_json(input.model_dump_json())
    output = vmecpp.run(input, verbose=False, max_threads=1)
    import jax
    import jax.numpy as jnp

    wout_fields = {{
        name: getattr(output.wout, name) for name in vmecpp.VmecWOut.model_fields
    }}
    wout_fields["rmnc"] = jnp.asarray(output.wout.rmnc)
    wout_fields["b0"] = jnp.asarray(output.wout.b0)
    wout = vmecpp.VmecWOut.model_validate(wout_fields)
    assert isinstance(wout.rmnc, jax.Array)
    assert isinstance(wout.b0, jax.Array)
    serialized = json.loads(wout.model_dump_json())
    assert isinstance(serialized["rmnc"], list)
    assert serialized["b0"] == output.wout.b0
    reconstructed = vmecpp.VmecWOut.model_validate_json(wout.model_dump_json())
    assert isinstance(reconstructed.rmnc, np.ndarray)
assert len(jax.tree_util.tree_flatten(output)[0]) > 10
"""
    )


@pytest.mark.parametrize("jax_first", [True, False])
def test_wout_pytree_flattening(jax_first: bool) -> None:
    if jax_first:
        prefix = """
import jax
import vmecpp
"""
    else:
        prefix = """
import importlib.util
import sys
import vmecpp

assert "jax" not in sys.modules
assert importlib.util.find_spec("jax") is not None
assert "jax" not in sys.modules, "find_spec imported jax"
assert any(isinstance(finder, vmecpp._JaxPostImportFinder) for finder in sys.meta_path)
"""
    _run_python(
        f"""
{prefix}
input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
output = vmecpp.run(input, verbose=False, max_threads=1)
import jax

assert not isinstance(jax.__loader__, vmecpp._PostImportLoader)
assert len(jax.tree_util.tree_flatten(input)[0]) == 2
assert len(jax.tree_util.tree_flatten(output.wout)[0]) > 10
assert len(jax.tree_util.tree_flatten(output)[0]) > 10
assert jax.jit(lambda inp: inp.rbc)(input).shape == input.rbc.shape
assert jax.jit(lambda w: w.b0)(output.wout) == output.wout.b0
"""
    )


def test_import_jax_numpy_registers_pytrees() -> None:
    _run_python(
        f"""
import sys
import vmecpp

assert "jax" not in sys.modules
import jax.numpy as jnp

assert jnp is not None
import jax

assert not isinstance(jax.__loader__, vmecpp._PostImportLoader)
input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(input).shape == input.rbc.shape
"""
    )


@pytest.mark.skipif(
    not hasattr(getattr(importlib, "_bootstrap", None), "_lock_unlock_module"),
    reason="CPython private import lock helper unavailable",
)
def test_concurrent_jax_and_vmecpp_import_registers_pytrees() -> None:
    _run_python(
        f"""
import importlib.util
import sys
import threading
import time

in_jax_exec = threading.Event()
release_jax = threading.Event()


class _PausingLoader:
    def __init__(self, wrapped):
        self._wrapped = wrapped

    def create_module(self, spec):
        create = getattr(self._wrapped, "create_module", None)
        return create(spec) if create is not None else None

    def exec_module(self, module):
        # ``jax`` is already in sys.modules but not initialized here.
        if "jax" in sys.modules:
            in_jax_exec.set()
            if not release_jax.wait(timeout=10):
                raise RuntimeError("timed out waiting for release_jax")
        self._wrapped.exec_module(module)


class _PausingFinder:
    def __init__(self):
        self._busy = False

    def find_spec(self, fullname, path=None, target=None):
        if fullname != "jax" or self._busy:
            return None
        self._busy = True
        try:
            spec = importlib.util.find_spec("jax")
        finally:
            self._busy = False
        if spec is None or spec.loader is None:
            return None
        spec.loader = _PausingLoader(spec.loader)
        return spec


sys.meta_path.insert(0, _PausingFinder())

errors = []


def _import_jax():
    try:
        import jax  # noqa: F401
    except BaseException as exc:
        errors.append(("jax", repr(exc)))


def _import_vmecpp():
    try:
        import vmecpp  # noqa: F401
    except BaseException as exc:
        errors.append(("vmecpp", repr(exc)))


def _waiting_on_jax_import(thread):
    frame = sys._current_frames().get(thread.ident)
    while frame is not None:
        if frame.f_code.co_name == "_lock_unlock_module":
            lock_name = frame.f_locals.get("name", frame.f_locals.get("modname"))
            if lock_name == "jax":
                return True
        frame = frame.f_back
    return False


thread_a = threading.Thread(target=_import_jax)
thread_a.start()
assert in_jax_exec.wait(timeout=10), "the jax import never reached exec_module"
thread_b = threading.Thread(target=_import_vmecpp)
thread_b.start()
deadline = time.time() + 30
while time.time() < deadline and not _waiting_on_jax_import(thread_b):
    time.sleep(0.01)
assert _waiting_on_jax_import(thread_b), "vmecpp never waited on the in-flight jax import"
time.sleep(0.05)
assert thread_a.is_alive(), "the jax import did not stay paused"
release_jax.set()
thread_a.join(timeout=30)
thread_b.join(timeout=30)
assert not thread_a.is_alive(), "the jax import thread did not finish"
assert not thread_b.is_alive(), "the vmecpp import thread did not finish"
assert not errors, errors

import jax
import vmecpp

vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


@pytest.mark.skipif(
    not hasattr(getattr(importlib, "_bootstrap", None), "_lock_unlock_module"),
    reason="CPython private import lock helper unavailable",
)
def test_concurrent_jax_before_sys_modules_insertion_registers_pytrees() -> None:
    _run_python(
        f"""
import importlib.machinery
import sys
import threading
import time

orig_create_module = importlib.machinery.SourceFileLoader.create_module
before_insert = threading.Event()
release_jax = threading.Event()
errors = []


def _create_module(self, spec):
    if spec.name == "jax":
        assert "jax" not in sys.modules
        before_insert.set()
        if not release_jax.wait(timeout=10):
            raise RuntimeError("timed out waiting for release_jax")
        return orig_create_module(self, spec)
    return orig_create_module(self, spec)


importlib.machinery.SourceFileLoader.create_module = _create_module


def _import_jax():
    try:
        import jax  # noqa: F401
    except BaseException as exc:
        errors.append(("jax", repr(exc)))


def _import_vmecpp():
    try:
        import vmecpp  # noqa: F401
    except BaseException as exc:
        errors.append(("vmecpp", repr(exc)))


def _waiting_on_jax_import(thread):
    frame = sys._current_frames().get(thread.ident)
    while frame is not None:
        if frame.f_code.co_name == "_lock_unlock_module":
            lock_name = frame.f_locals.get("name", frame.f_locals.get("modname"))
            if lock_name == "jax":
                return True
        frame = frame.f_back
    return False


thread_a = threading.Thread(target=_import_jax)
thread_a.start()
assert before_insert.wait(timeout=10), "the jax import never reached create_module"
assert "jax" not in sys.modules
thread_b = threading.Thread(target=_import_vmecpp)
thread_b.start()
deadline = time.time() + 30
while time.time() < deadline and not _waiting_on_jax_import(thread_b):
    time.sleep(0.01)
assert _waiting_on_jax_import(thread_b), "vmecpp never waited on the in-flight jax import"
try:
    assert "jax" not in sys.modules
    assert thread_a.is_alive(), "the jax import did not stay paused"
    assert thread_b.is_alive(), "the vmecpp import did not stay blocked"
    time.sleep(0.05)
    assert thread_a.is_alive(), "the jax import did not stay paused"
    assert thread_b.is_alive(), "the vmecpp import did not stay blocked"
finally:
    importlib.machinery.SourceFileLoader.create_module = orig_create_module
    release_jax.set()

thread_a.join(timeout=30)
thread_b.join(timeout=30)
assert not thread_a.is_alive(), "the jax import thread did not finish"
assert not thread_b.is_alive(), "the vmecpp import thread did not finish"
assert not errors, errors

import jax
import vmecpp

vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


@pytest.mark.skipif(
    not hasattr(getattr(importlib, "_bootstrap", None), "_lock_unlock_module"),
    reason="CPython private import lock helper unavailable",
)
def test_concurrent_failed_jax_import_does_not_reimport_or_break_vmecpp() -> None:
    _run_python(
        f"""
import importlib.machinery
import sys
import threading
import time

orig_create_module = importlib.machinery.SourceFileLoader.create_module
before_insert = threading.Event()
release_jax = threading.Event()
calls = []
jax_errors = []
vmecpp_errors = []


def _create_module(self, spec):
    if spec.name == "jax":
        calls.append(spec.name)
        assert "jax" not in sys.modules
        before_insert.set()
        if not release_jax.wait(timeout=10):
            importlib.machinery.SourceFileLoader.create_module = orig_create_module
            raise RuntimeError("timed out waiting for release_jax")
        importlib.machinery.SourceFileLoader.create_module = orig_create_module
        raise RuntimeError("simulated jax load failure")
    return orig_create_module(self, spec)


importlib.machinery.SourceFileLoader.create_module = _create_module


def _import_jax():
    try:
        import jax  # noqa: F401
    except RuntimeError as exc:
        jax_errors.append(repr(exc))


def _import_vmecpp():
    try:
        import vmecpp  # noqa: F401
    except BaseException as exc:
        vmecpp_errors.append(repr(exc))


def _waiting_on_jax_import(thread):
    frame = sys._current_frames().get(thread.ident)
    while frame is not None:
        if frame.f_code.co_name == "_lock_unlock_module":
            lock_name = frame.f_locals.get("name", frame.f_locals.get("modname"))
            if lock_name == "jax":
                return True
        frame = frame.f_back
    return False


thread_a = threading.Thread(target=_import_jax)
thread_a.start()
assert before_insert.wait(timeout=10), "the jax import never reached create_module"
thread_b = threading.Thread(target=_import_vmecpp)
thread_b.start()
try:
    deadline = time.time() + 30
    while time.time() < deadline and not _waiting_on_jax_import(thread_b):
        time.sleep(0.01)
    assert _waiting_on_jax_import(thread_b), "vmecpp never waited on the in-flight jax import"
finally:
    importlib.machinery.SourceFileLoader.create_module = orig_create_module
    release_jax.set()

thread_a.join(timeout=30)
thread_b.join(timeout=30)
assert not thread_a.is_alive(), "the jax import thread did not finish"
assert not thread_b.is_alive(), "the vmecpp import thread did not finish"
assert len(jax_errors) == 1, jax_errors
assert not vmecpp_errors, vmecpp_errors
assert calls == ["jax"], calls
assert "jax" not in sys.modules
import vmecpp

assert any(isinstance(f, vmecpp._JaxPostImportFinder) for f in sys.meta_path)

import jax

vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


def test_jax_post_import_finder_preserves_loader_state() -> None:
    _run_python(
        """
import importlib.util
import sys

import vmecpp

assert vmecpp._JAX_IMPORT_FINDER is not None
sentinel = object()
seen = []


class _StateProbeLoader:
    def __init__(self, wrapped):
        self._wrapped = wrapped

    def create_module(self, spec):
        seen.append(spec.loader_state)
        create = getattr(self._wrapped, "create_module", None)
        return create(spec) if create is not None else None

    def exec_module(self, module):
        self._wrapped.exec_module(module)

    def __getattr__(self, item):
        return getattr(self._wrapped, item)


class _LoaderStateFinder:
    def __init__(self):
        self._busy = False

    def find_spec(self, fullname, path=None, target=None):
        if fullname != "jax" or self._busy:
            return None
        self._busy = True
        try:
            spec = importlib.util.find_spec("jax")
        finally:
            self._busy = False
        if spec is None or spec.loader is None:
            return None
        spec.loader_state = sentinel
        spec.loader = _StateProbeLoader(spec.loader)
        return spec


index = sys.meta_path.index(vmecpp._JAX_IMPORT_FINDER)
sys.meta_path.insert(index + 1, _LoaderStateFinder())

import jax

assert seen, "the custom loader never ran"
assert seen[0] is sentinel, seen
assert jax.__spec__.loader_state is sentinel
assert not isinstance(jax.__loader__, vmecpp._PostImportLoader)
"""
    )


def test_later_meta_path_finder_without_find_spec() -> None:
    _run_python(
        f"""
import sys

import vmecpp

assert "jax" not in sys.modules
index = sys.meta_path.index(vmecpp._JAX_IMPORT_FINDER)


class _DummyFinder:
    def find_module(self, fullname, path=None):
        return None


dummy = _DummyFinder()
assert not hasattr(dummy, "find_spec")
sys.meta_path.insert(index + 1, dummy)

import jax

assert vmecpp._JAX_PYTREES_REGISTERED is True
vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


def test_legacy_load_module_only_loader_registers_pytrees() -> None:
    _run_python(
        f"""
import copy
import importlib.machinery
import sys

import vmecpp

assert "jax" not in sys.modules
real_spec = importlib.machinery.PathFinder.find_spec("jax")
assert real_spec is not None and real_spec.loader is not None
real_loader = real_spec.loader
assert "jax" not in sys.modules


class _LegacyLoader:
    def __init__(self, wrapped):
        self._wrapped = wrapped

    def load_module(self, fullname):
        return self._wrapped.load_module(fullname)


legacy_loader = _LegacyLoader(real_loader)
assert not hasattr(legacy_loader, "exec_module")
assert not hasattr(legacy_loader, "create_module")


class _LegacyFinder:
    def find_spec(self, fullname, path=None, target=None):
        if fullname != "jax":
            return None
        spec = copy.copy(real_spec)
        spec.loader = legacy_loader
        return spec


index = sys.meta_path.index(vmecpp._JAX_IMPORT_FINDER)
sys.meta_path.insert(index + 1, _LegacyFinder())

import jax

assert jax.__loader__ is real_loader, jax.__loader__
assert jax.__spec__.loader is real_loader, jax.__spec__.loader
assert not isinstance(
    jax.__loader__, (vmecpp._PostImportLoader, vmecpp._LegacyPostImportLoader)
)
assert vmecpp._JAX_PYTREES_REGISTERED is True
vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


def test_legacy_loader_without_module_metadata_restores_it() -> None:
    _run_python(
        f"""
import copy
import importlib.machinery
import sys

import vmecpp

assert "jax" not in sys.modules
real_spec = importlib.machinery.PathFinder.find_spec("jax")
assert real_spec is not None and real_spec.loader is not None
jax_loader = real_spec.loader
assert "jax" not in sys.modules


class _BareLegacyLoader:
    def __init__(self, wrapped):
        self._wrapped = wrapped

    def load_module(self, fullname):
        module = self._wrapped.load_module(fullname)
        # A legacy loader may leave the module metadata to the import machinery.
        module.__loader__ = None
        module.__spec__ = None
        return module


real_loader = _BareLegacyLoader(jax_loader)
assert real_loader._wrapped is jax_loader
assert not hasattr(real_loader, "exec_module")
assert not hasattr(real_loader, "create_module")


class _LegacyFinder:
    def find_spec(self, fullname, path=None, target=None):
        if fullname != "jax":
            return None
        spec = copy.copy(real_spec)
        spec.loader = real_loader
        return spec


index = sys.meta_path.index(vmecpp._JAX_IMPORT_FINDER)
sys.meta_path.insert(index + 1, _LegacyFinder())

import jax

assert jax.__loader__ is real_loader, jax.__loader__
assert jax.__spec__ is not None
assert jax.__spec__.loader is real_loader, jax.__spec__.loader
assert not isinstance(
    jax.__loader__, (vmecpp._PostImportLoader, vmecpp._LegacyPostImportLoader)
)
assert not isinstance(
    jax.__spec__.loader, (vmecpp._PostImportLoader, vmecpp._LegacyPostImportLoader)
)
assert vmecpp._JAX_PYTREES_REGISTERED is True
vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


def test_lazy_module_proxy_dunder_lookup_does_not_import_jax() -> None:
    _run_python(
        """
import inspect
import sys

import vmecpp

assert "jax" not in sys.modules
assert inspect.unwrap(vmecpp._geometry) is vmecpp._geometry
assert "jax" not in sys.modules
assert "vmecpp.geometry" not in sys.modules
"""
    )


def test_jax_loader_callback_importing_vmecpp_registers_pytrees() -> None:
    _run_python(
        f"""
import copy
import importlib.util
import math
import sys

assert "jax" not in sys.modules
assert sys.modules.get("vmecpp") is None
jax_spec = importlib.util.find_spec("jax")
assert jax_spec is not None and jax_spec.loader is not None
jax_loader = jax_spec.loader
assert "jax" not in sys.modules
assert sys.modules.get("vmecpp") is None
traced = {{}}


class _CallbackLoader:
    def __init__(self, wrapped):
        self._wrapped = wrapped

    def create_module(self, spec):
        create = getattr(self._wrapped, "create_module", None)
        return create(spec) if create is not None else None

    def exec_module(self, module):
        self._wrapped.exec_module(module)
        # The import machinery keeps the spec marked as initializing until
        # ``exec_module`` returns, so this models a JAX loader completion
        # callback that imports vmecpp.
        assert module.__spec__._initializing
        import vmecpp  # noqa: F401, PLC0415

        # A traced run must take the differentiable path even though
        # ``_get_initialized_jax`` returns None while jax is initializing.
        callback_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
        with vmecpp.enable_x64(True):
            traced_b0 = module.jit(
                lambda rbc: vmecpp.run(
                    callback_input.model_copy(update={{"rbc": rbc}}),
                    verbose=False,
                    max_threads=1,
                ).wout.b0
            )(module.numpy.asarray(callback_input.rbc))
        assert module.numpy.isfinite(traced_b0)
        traced["b0"] = float(traced_b0)

    def __getattr__(self, item):
        return getattr(self._wrapped, item)


class _CallbackFinder:
    def find_spec(self, fullname, path=None, target=None):
        if fullname != "jax":
            return None
        spec = copy.copy(jax_spec)
        spec.loader = _CallbackLoader(jax_loader)
        return spec


sys.meta_path.insert(0, _CallbackFinder())

import jax
import vmecpp

assert vmecpp._JAX_PYTREES_REGISTERED is True
vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
output = vmecpp.run(vm_input, verbose=False, max_threads=1)
assert math.isfinite(traced["b0"])
assert math.isclose(
    traced["b0"], float(output.wout.b0), rel_tol=0.0, abs_tol=1e-12
), (traced["b0"], output.wout.b0)
models = [
    vm_input,
    output,
    output.wout,
    output.jxbout,
    output.mercier,
    output.threed1_volumetrics,
    output.threed1_first_table,
    output.threed1_geometric_magnetic,
    output.threed1_axis,
    output.threed1_betas,
    output.threed1_shafranov_integrals,
]
model_types = (
    vmecpp.VmecInput,
    vmecpp.VmecOutput,
    vmecpp.VmecWOut,
    vmecpp.JxBOut,
    vmecpp.Mercier,
    vmecpp.Threed1Volumetrics,
    vmecpp.Threed1FirstTable,
    vmecpp.Threed1GeometricAndMagneticQuantities,
    vmecpp.Threed1AxisGeometry,
    vmecpp.Threed1Betas,
    vmecpp.Threed1ShafranovIntegrals,
)
for model, model_type in zip(models, model_types, strict=True):
    assert type(model) is model_type
    assert jax.tree_util.tree_leaves(model) != [model], model_type
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


def test_lazy_jax_array_type_metadata() -> None:
    _run_python(
        """
import sys

import jaxtyping as jt

from vmecpp._pydantic_numpy import _LazyJaxArray

assert "jax" not in sys.modules
assert _LazyJaxArray.__name__ == "Array"
assert _LazyJaxArray.__qualname__ == "Array"
assert issubclass(_LazyJaxArray, _LazyJaxArray) is True
rendered = str(jt.Float[_LazyJaxArray, ""])
assert "Array" in rendered
assert "_LazyJaxArray" not in rendered
"""
    )


def test_reload_vmecpp_then_import_jax_registers_pytrees() -> None:
    _run_python(
        f"""
import importlib
import sys

import vmecpp

importlib.reload(vmecpp)
finders = [
    finder
    for finder in sys.meta_path
    if getattr(finder, "_vmecpp_jax_post_import_finder", False)
]
assert len(finders) == 1, finders
assert finders[0] is vmecpp._JAX_IMPORT_FINDER

import jax

vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
output = vmecpp.run(vm_input, verbose=False, max_threads=1)
models = [
    vm_input,
    output,
    output.wout,
    output.jxbout,
    output.mercier,
    output.threed1_volumetrics,
    output.threed1_first_table,
    output.threed1_geometric_magnetic,
    output.threed1_axis,
    output.threed1_betas,
    output.threed1_shafranov_integrals,
]
model_types = (
    vmecpp.VmecInput,
    vmecpp.VmecOutput,
    vmecpp.VmecWOut,
    vmecpp.JxBOut,
    vmecpp.Mercier,
    vmecpp.Threed1Volumetrics,
    vmecpp.Threed1FirstTable,
    vmecpp.Threed1GeometricAndMagneticQuantities,
    vmecpp.Threed1AxisGeometry,
    vmecpp.Threed1Betas,
    vmecpp.Threed1ShafranovIntegrals,
)
for model, model_type in zip(models, model_types, strict=True):
    assert type(model) is model_type
    assert jax.tree_util.tree_leaves(model) != [model], model_type
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


def test_ensure_pytrees_registered_imports_jax_without_deadlock() -> None:
    _run_python(
        f"""
import sys

import vmecpp

assert "jax" not in sys.modules
vmecpp._ensure_jax_pytrees_registered()
assert vmecpp._JAX_PYTREES_REGISTERED

import jax

vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


def test_import_vmecpp_does_not_modify_jaxtyping() -> None:
    _run_python(
        """
import sys

import jaxtyping as jt

import vmecpp

assert "Array" not in jt.__dict__
assert "jax" not in sys.modules
"""
    )


def test_partial_jax_in_sys_modules_does_not_break_solver() -> None:
    _run_python(
        f"""
import sys
import types

sys.modules["jax"] = types.ModuleType("jax")

import numpy as np
import vmecpp
from vmecpp._pydantic_numpy import _LazyJaxArray

input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
vmecpp.run(input, verbose=False, max_threads=1)
assert not isinstance(np.zeros(2), _LazyJaxArray)
assert sys.modules["jax"].__name__ == "jax"
assert "vmecpp.geometry" not in sys.modules
"""
    )


def test_import_failure_does_not_leak_lazy_jax_array() -> None:
    _run_python(
        """
import sys


class _BlockIteration:
    def find_spec(self, fullname, path=None, target=None):
        if fullname == "vmecpp._iteration":
            raise ImportError("blocked vmecpp._iteration for test")
        return None


sys.meta_path.insert(0, _BlockIteration())

try:
    import vmecpp
except ImportError as exc:
    assert "blocked" in str(exc)
else:
    raise AssertionError("import vmecpp unexpectedly succeeded")

import jaxtyping as jt

assert "Array" not in jt.__dict__
assert "jax" not in sys.modules
"""
    )


@pytest.mark.skipif(
    not hasattr(getattr(importlib, "_bootstrap", None), "_lock_unlock_module"),
    reason="CPython private import lock helper unavailable",
)
def test_jax_registration_does_not_break_concurrent_unrelated_import() -> None:
    _run_python(
        f"""
import importlib.machinery
import importlib.util
import sys
import threading

import vmecpp

assert "jax" not in sys.modules
assert "colorsys" not in sys.modules

errors = []
jax_exec_done = threading.Event()
in_unrelated = threading.Event()
jax_registered = threading.Event()

orig_exec = importlib.machinery.SourceFileLoader.exec_module


def _pausing_exec(self, module):
    if module.__name__ == "jax":
        orig_exec(self, module)
        jax_exec_done.set()
        if not in_unrelated.wait(timeout=10):
            raise RuntimeError("timed out waiting for the unrelated import")
        return None
    return orig_exec(self, module)


importlib.machinery.SourceFileLoader.exec_module = _pausing_exec

orig_post_exec = vmecpp._PostImportLoader.exec_module


def _signalling_exec(self, module):
    try:
        orig_post_exec(self, module)
    finally:
        # Signal before ``import jax`` leaves its module lock: the
        # _ModuleLock weakref callback takes the global import lock, which
        # the unrelated import thread holds while paused in find_spec.
        jax_registered.set()


vmecpp._PostImportLoader.exec_module = _signalling_exec


class _PauseBeforePathFinder:
    def find_spec(self, fullname, path=None, target=None):
        if fullname != "colorsys":
            return None
        in_unrelated.set()
        if not jax_registered.wait(timeout=10):
            raise RuntimeError("timed out waiting for jax registration")
        return None


pause_finder = _PauseBeforePathFinder()
sys.meta_path.insert(
    sys.meta_path.index(importlib.machinery.PathFinder), pause_finder
)


def _import_jax():
    try:
        import jax  # noqa: F401
    except BaseException as exc:
        errors.append(("jax", repr(exc)))
    finally:
        jax_registered.set()


def _import_unrelated():
    try:
        import colorsys  # noqa: F401
    except BaseException as exc:
        errors.append(("colorsys", repr(exc)))


thread_a = threading.Thread(target=_import_jax)
thread_c = None
try:
    thread_a.start()
    assert jax_exec_done.wait(timeout=30), "jax never finished executing"
    thread_c = threading.Thread(target=_import_unrelated)
    thread_c.start()
    thread_a.join(timeout=30)
    thread_c.join(timeout=30)
finally:
    importlib.machinery.SourceFileLoader.exec_module = orig_exec
    vmecpp._PostImportLoader.exec_module = orig_post_exec
    while pause_finder in sys.meta_path:
        sys.meta_path.remove(pause_finder)
    in_unrelated.set()
    jax_registered.set()

assert not thread_a.is_alive(), "the jax import thread did not finish"
assert thread_c is not None, "the unrelated import thread never started"
assert not thread_c.is_alive(), "the unrelated import thread did not finish"
assert not errors, errors
assert "colorsys" in sys.modules
assert vmecpp._JAX_PYTREES_REGISTERED is True

spec = importlib.util.find_spec("jax")
assert spec is not None
assert not isinstance(spec.loader, vmecpp._PostImportLoader)

import jax

vm_input = vmecpp.VmecInput.from_file({str(SOLOVEV)!r})
assert len(jax.tree_util.tree_flatten(vm_input)[0]) == 2
assert jax.jit(lambda inp: inp.rbc)(vm_input).shape == vm_input.rbc.shape
"""
    )


def test_jax_first_import_does_not_modify_meta_path() -> None:
    _run_python(
        """
import sys

import jax

assert jax is not None
before = list(sys.meta_path)

import vmecpp

assert list(sys.meta_path) == before
assert vmecpp._JAX_IMPORT_FINDER is None
assert vmecpp._JAX_PYTREES_REGISTERED is True
"""
    )


def test_solver_state_get_type_hints() -> None:
    _run_python(
        """
import sys
import typing

import vmecpp

assert "jax" not in sys.modules
hints = typing.get_type_hints(vmecpp.SolverState)
assert hints["geometry"] is vmecpp.geometry.Geometry
assert "jax" in sys.modules
"""
    )
