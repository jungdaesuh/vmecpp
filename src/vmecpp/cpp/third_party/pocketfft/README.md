# Vendored PocketFFT (`pocketfft_hdronly.h`)

- Upstream repository: `https://github.com/mreineck/pocketfft`
- Upstream branch: `cpp`
- Upstream commit: `4d865cba24359b05b37da4e75aee24498c3b78e7`
- License: BSD-3-Clause (see `LICENSE.md`)
- Files and SHA-256 digests:
  - `pocketfft_hdronly.h`: `518a95c552aeaee352aa30122137cd9e135d23c91e2863d9272aaa758744c86d`
  - `LICENSE.md`: `a85ca13fdf90160b64a0698215868c13b74d835ad0a4e2ba44713b8c5058a056`

Notes for VMEC++:
- Header-only C++11/20 implementation (`pocketfft::r2c`, `pocketfft::c2r`).
- Always invoked with `nthreads = 1` inside VMEC++ OpenMP radial loops so PocketFFT never spawns nested threads.
- Compiled with standard IEEE-754 FP64 flags (no `-ffast-math`).
