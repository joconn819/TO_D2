#!/usr/bin/env python3
"""Build a CMake tree while supplying CUDA_ROOT to Kokkos nvcc_wrapper."""

import argparse
import os
from pathlib import Path
import subprocess
import sys


def cuda_root_from_cache(cache_path):
    cache = {}
    for line in cache_path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("//") or line.startswith("#"):
            continue
        key, separator, value = line.partition("=")
        if separator:
            cache[key.split(":", 1)[0]] = value

    root = cache.get("CUDAToolkit_ROOT", "")
    nvcc = cache.get("CUDAToolkit_NVCC_EXECUTABLE", "")
    if root and Path(root, "bin", "nvcc").is_file():
        return Path(root)
    if nvcc and Path(nvcc).is_file():
        return Path(nvcc).resolve().parent.parent
    return None


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=("Run cmake --build and preserve the configured CUDA toolkit "
                     "path for Kokkos builds."))
    parser.add_argument("build_dir", type=Path, help="CMake binary directory")
    parser.add_argument("cmake_args", nargs=argparse.REMAINDER,
                        help="arguments passed to cmake --build")
    args = parser.parse_args(argv)

    build_dir = args.build_dir.resolve()
    cache_path = build_dir / "CMakeCache.txt"
    if not cache_path.is_file():
        parser.error(f"{build_dir} has no CMakeCache.txt")

    env = os.environ.copy()
    cuda_root = cuda_root_from_cache(cache_path)
    if cuda_root:
        env["CUDA_ROOT"] = str(cuda_root)
        nvcc = cuda_root / "bin" / "nvcc"
        if not nvcc.is_file():
            parser.error(f"configured CUDA toolkit has no nvcc at {nvcc}")

    command = ["cmake", "--build", str(build_dir), *args.cmake_args]
    return subprocess.run(command, env=env, check=False).returncode


if __name__ == "__main__":
    sys.exit(main())
