# Repository workflow

## CUDA builds

- Build CUDA-enabled standalone Kokkos or deal.II trees with
  `python3 tools/cmake_build.py <build-dir> --parallel 1`. This restores the
  configured toolkit root and prepends its `bin` directory to `PATH`, including
  in clean or non-login shells.
- For this repository's app and tests, use a serialized build (`--parallel 1`).
  The CMake CUDA module embeds `CUDA_ROOT` and toolkit `PATH` in generated
  compile and link rules, so ordinary `cmake --build` calls remain reliable
  after configure and across shells.
- Keep compilation under a 4 GiB memory cap. If `nvcc` is reported missing,
  inspect the build tree's `CMakeCache.txt` and generated compile rule before
  retrying; don't launch duplicate builds.

## Website updates

After changing any website content, assets, styling, or scripts under `docs/`, commit the change and push it to the configured GitHub remote (`origin`) so GitHub Pages stays current. Do not leave a website update only in the local worktree. Check the Pages deployment status after pushing when the change is intended for publication.
