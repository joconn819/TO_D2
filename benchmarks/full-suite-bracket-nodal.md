# Full verification after bracket and polygon changes

Revision `3e7bb4bc84bbac3ce7330f085a3afa8990f8ab9f` was built in
both configured trees with one compile job and a 4 GiB address-space cap.
The Serial suite passed 305 tests in 312.09 s. The CUDA-build suite
passed 539 tests in 540.66 s. The suites ran serially with one thread.

[Build and test logs](../docs/assets/data/full-suite-bracket-nodal-20261224/)
record the complete results. The CUDA-build suite includes both Serial
and CUDA-design tests. Scientific convergence and scale gates retain
their recorded limitations.

```sh
ulimit -v 4194304
export HWLOC_COMPONENTS=-gl MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
export PYTHONPATH="$(build/reference-venv/bin/python -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])'):$PWD/build/cad-deps:$PWD/build/tet-deps:$PWD/build/mesh-deps"
for b in serial cuda; do
  python3 tools/cmake_build.py build/repo-$b --parallel 1
  ctest --test-dir build/repo-$b -j 1 --output-on-failure
done
```
