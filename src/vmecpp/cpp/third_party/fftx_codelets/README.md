# Vendored FFTX/SPIRAL codelets

This directory holds **pre-generated** FFTX/SPIRAL kernels that vmecpp uses
as its toroidal FFT backend (see `vmecpp/vmec/ideal_mhd_model/fft_toroidal.cc`).
The kernels are vendored so vmecpp builds without requiring users to install
the SPIRAL toolchain (OCaml + GAP + an OS-specific patched fork of
`spiral-software`).

## Layout

```
fftx_codelets/
├── README.md                            -- this file
├── codegen/                             -- inputs to reproduce the kernels
│   ├── dftbatch-sizes.txt               -- which (fftlen, nbatch) shapes
│   ├── fftx_prdftbat-frame.g            -- patched SPIRAL frame (fold nscale)
│   └── post_process.py                  -- post-codegen patches
├── include/
│   ├── omega64.h                        -- cospi/sinpi helpers (from SPIRAL)
│   └── fftx_minimal.hpp                 -- tiny replacement for `fftx.hpp`
├── lib_fftx_iprdftbat_cpu_srcs/         -- batched IPRDFT (c2r)
│   ├── fftx_iprdftbat_<N>_bat_<B>_APar_APar_CPU.cpp
│   ├── fftx_iprdftbat_cpu_libentry.cpp
│   ├── fftx_iprdftbat_cpu_metadata.cpp
│   ├── fftx_iprdftbat_cpu_decls.h
│   └── fftx_iprdftbat_cpu_public.h
└── lib_fftx_prdftbat_cpu_srcs/          -- batched PRDFT (r2c)
    └── ... (mirror, with vmecpp's `nscale[n]` fold baked in via SPIRAL spec)
```

The stock forward (PRDFT, r2c) kernels have a per-bin diagonal scaling fold of
`nscale[n] = 1 (n=0), sqrt(2) (n>=1)` baked into them at codegen time.  This
is the multiplier that vmecpp's spectral basis applies after the analysis
transform, so folding it into the FFT kernel saves the explicit post-multiply
pass; see `fft_toroidal.cc` accumulate loops for context.  The inverse
(IPRDFT, c2r) kernels are unscaled.

## How vmecpp uses them

`vmecpp_core` links these as a static library (`fftx_codelets`) and calls
`fftx_iprdftbat_cpu_Tuple` / `fftx_prdftbat_cpu_Tuple` to obtain
`{init, run, destroy}` function pointers for a given `(fftlen, nbatch,
read_stride=APar=0, write_stride=APar=0)` shape.

The stock shapes covered are vmecpp's default `nZeta = 2*ntor + 4` rule for
**even** `ntor` in `[6, 18]`, crossed with **even** `mpol` in `[6, 18]`
(this is a binary-size compromise; tweak the table to extend):

| `ntor` (-> `nZeta`)   | `mpol` (-> `nbatch = 12*mpol`)                              |
|-----------------------|-------------------------------------------------------------|
| 6, 8, 10, 12, 14, 16, 18 | 6, 8, 10, 12, 14, 16, 18                              |
| `nZeta` ∈ {16, 20, 24, 28, 32, 36, 40} | `nbatch` ∈ {72, 96, 120, 144, 168, 192, 216} |

The stock grid covers 49 forward and 49 inverse codelets (about 2.3 MB).

When a configuration falls outside this table, `ToroidalFftPlans` reports
that no kernel was found and `IdealMhdModel` runs the partial-DFT path
(`FourierToReal3DSymmFastPoloidal` / `ForcesToFourier3DSymmFastPoloidal` in
`dft_toroidal.cc`) instead.  Look for the construction-time log line:

```
INFO  Toroidal FFT backend: FFTX (nZeta=36, 12*mpol=144).
```
or
```
WARN  Toroidal FFT backend: partial-DFT fallback (no FFTX kernel for nZeta=50, 12*mpol=120). ...
```

To extend the table, edit `codegen/dftbatch-sizes.txt` and regenerate (see
below).

## Regenerating the codelets

Required tools (one-time setup, only when you want to regenerate -- end-users
of vmecpp do **not** need any of this):

* OCaml 4.x or 5.x (`ocaml`, `ocamlfind`, `ocamlbuild`) -- via apt or opam
* GNU autotools (`autoconf`, `automake`, `libtool`) -- only if you intend to
  rebuild SPIRAL itself
* Python 3.6+
* C/C++ compiler with C99 support
* SPIRAL 8.5+ from <https://github.com/spiral-software/spiral-software>
* FFTX from <https://github.com/spiral-software/fftx>

SPIRAL on modern Linux (glibc >= 2.41, gcc >= 14) needs a few patches we have
documented in our session notes -- not in upstream as of writing.  The
short list:

* `gap/src/system.c`: replace `<termio.h>` with `<termios.h>` plus
  `<sys/ioctl.h>` and `<unistd.h>`; `TCGETA`/`TCSETAW` -> `TCGETS`/`TCSETSW`.
* `profiler/targets/include/omega64.h`: rename `cospi`/`sinpi` to
  `spiral_cospi`/`spiral_sinpi` and add `#define`s, to avoid clashing with
  glibc 2.41+ math intrinsics of the same name.
* `gap/src/CMakeLists.txt` (or `CFLAGS`): build with `-std=gnu99` so the K&R
  function definitions in `gap/src/md5.c` and friends parse.

### Steps to regenerate

```bash
# 1. Install SPIRAL & FFTX once (one-time, see patches above).
export SPIRAL_HOME=$HOME/src/fftx/spiral-software
export FFTX_HOME=$HOME/src/fftx/fftx

# 2. Configure FFTX with our size table & patched forward frame.
cp codegen/dftbatch-sizes.txt    "$FFTX_HOME/src/library/dftbatch-sizes.txt"
cp codegen/fftx_prdftbat-frame.g "$FFTX_HOME/src/library/fftx_prdftbat-frame.g"

# 3. Run the SPIRAL/FFTX codegen for both directions.
cd "$FFTX_HOME/src/library"
rm -rf lib_fftx_iprdftbat_cpu_srcs lib_fftx_prdftbat_cpu_srcs
python3 gen_dftbat.py -t fftx_prdftbat -s dftbatch-sizes.txt -p CPU       # forward (PRDFT, r2c)
python3 gen_dftbat.py -t fftx_prdftbat -s dftbatch-sizes.txt -p CPU -i    # inverse (IPRDFT, c2r)

# 4. Apply our post-processing fixes (compound-literal C bug + thread_local
#    workspaces).
python3 path/to/vmecpp/src/vmecpp/cpp/third_party/fftx_codelets/codegen/post_process.py \
    lib_fftx_iprdftbat_cpu_srcs lib_fftx_prdftbat_cpu_srcs

# 5. Replace the vendored copies inside vmecpp.
cp lib_fftx_iprdftbat_cpu_srcs/* path/to/vmecpp/src/vmecpp/cpp/third_party/fftx_codelets/lib_fftx_iprdftbat_cpu_srcs/
cp lib_fftx_prdftbat_cpu_srcs/*  path/to/vmecpp/src/vmecpp/cpp/third_party/fftx_codelets/lib_fftx_prdftbat_cpu_srcs/

# 6. Re-apply the local-headers patch (so kernels include "fftx_minimal.hpp"
#    instead of upstream "fftx.hpp"):
sed -i 's|#include "fftx.hpp"|#include "fftx_minimal.hpp"|' \
    path/to/vmecpp/src/vmecpp/cpp/third_party/fftx_codelets/lib_fftx_*_cpu_srcs/*.h
```

That's it.  Rebuild vmecpp normally afterwards.

## Why the post-processing step exists

SPIRAL is otherwise excellent but has two CPU-codegen bugs we hit when using
the small-Diag formulation (`RCDiag(FList(TReal, [s_0, 0, s_1, 0, ...]))`)
that lets it keep the batch loop rolled instead of unrolling 75x:

1. For some sizes (n>=36) it emits the diagonal as an inline anonymous array
   `(({...constants...} + offset))`, which is GCC statement-expression syntax,
   not a valid compound literal.  The fix is mechanical: prefix with
   `(const double[])` so it becomes a proper C99 compound literal.
2. Workspace arrays inside the run-loop are emitted as plain `static`, so
   concurrent calls from multiple OpenMP threads alias.  We promote them to
   `static thread_local`.  Twiddle tables at file scope (set by `init_*` and
   read-only afterwards) deliberately stay plain `static` so we get one shared
   copy.

Both transforms are applied by `codegen/post_process.py`.

## License

FFTX and SPIRAL are BSD-licensed
(<https://github.com/spiral-software/fftx/blob/main/License.txt>,
<https://github.com/spiral-software/spiral-software/blob/master/LICENSE>).
The vendored kernels in this directory inherit that BSD license.  See the
copyright headers on the individual files.

## Raw 36-point mixed-stride kernels

The tuple tables include the shapes below for
`nbatch in {4, 8, 12, 16, 20, 24, 36, 48, 60, 72}`:

| Direction | Tuple | Input layout | Output layout |
|-----------|-------|--------------|---------------|
| IPRDFT | `(36, nbatch, 1, 0)` | complex `[n * nbatch + b]` | real `[b * 36 + k]` |
| PRDFT | `(36, nbatch, 0, 1)` | real `[b * 36 + k]` | complex `[n * nbatch + b]` |

Here `AVec=1` and `APar=0`. Complex values are interleaved real and imaginary
scalars, with `0 <= n <= 18`. For example, the imaginary scalar of bin `n`
in batch `b` is at `2 * (n * nbatch + b) + 1`.

Both directions are **unscaled raw DFTs**. The mixed-stride PRDFT has no
`nscale` fold. Its convention is
`C[n,b] = sum_k x[b,k] * exp(-2*pi*i*n*k/36)`.
The inverse reconstructs the Hermitian spectrum and uses the positive
exponential, without dividing by 36. Their round trip multiplies real input
by 36. IPRDFT ignores imaginary inputs at DC and Nyquist. PRDFT writes
zero to both. Input and output buffers must be disjoint.
The existing `(N, B, 0, 0)` codelets retain their original scaling and layouts.

The symmetric transform uses these plans when the stock grid is supported
and all three mixed kernels exist. At 36 zeta points this covers `mpol`
values 6, 8, 10 and 12. For each parity, `M = mpol / 2` modes occupy
`12 * M` signals on a full surface. A fixed outer surface needs only the
`4 * M` lambda signals for analysis. The real signals form a column-major
matrix for the theta products. The asymmetric transform is unchanged.

These additional kernels are deterministic derivatives of the vendored
SPIRAL **8.5.3** 36-point codelets.
`codegen/generate_mixed_stride.py` checks the SHA-256 identities of both
source codelets before deriving the new files. It retains their FFT
arithmetic, replaces the packed-complex address expressions, parameterizes
the batch bound, and replaces the forward output diagonal by the identity.
There is no intermediate gather, scatter, or transpose buffer. One C++
template body per direction supplies the ten batch-size entry points.
Workspaces are local to each run. Initialization uses a C++ local static
initializer to publish the shared twiddle tables once. Call the tuple's
`initfp` before `runfp`. Runs may then execute concurrently on disjoint buffers.

To regenerate these additions without installing SPIRAL, use Python 3.10+
and clang-format 20.1.0.

```bash
python3 codegen/generate_mixed_stride.py --clang-format /path/to/clang-format
```

The script also updates declarations, size queries, tuple registrations, and
metadata. It is idempotent and preserves the stock codelets. Regenerating the
stock codelets with a different SPIRAL release requires reviewing the source
pins and adapting this derivation to the new generated syntax.

The standalone check exercises all 20 new direction/shape combinations
against the long-double direct DFT definition. It covers each individual
real input coordinate, each packed real/imaginary coordinate (including DC
and Nyquist), deterministic random data, zero and constant inputs, bounds,
input preservation, repeated initialization, concurrent calls, and size queries.
Run the check from this directory and put the executable outside the checkout.

```bash
c++ -std=c++17 -O2 -pthread -I. -Iinclude \
  -Ilib_fftx_iprdftbat_cpu_srcs -Ilib_fftx_prdftbat_cpu_srcs \
  lib_fftx_iprdftbat_cpu_srcs/*.cpp lib_fftx_prdftbat_cpu_srcs/*.cpp \
  codegen/test_mixed_stride.cpp -o /path/to/artifacts/test_mixed_stride
/path/to/artifacts/test_mixed_stride
```

This check establishes the raw transform and layout contracts for these
shapes; solver-level parity and performance require separate integration
checks.
