#!/usr/bin/env python3
"""Guard the generated CUDA compile rules against missing nvcc environments."""

import argparse
from pathlib import Path
import re
import sys


def cache_values(path):
    values = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith(("#", "//")):
            continue
        key, separator, value = line.partition("=")
        if separator:
            values[key.split(":", 1)[0]] = value
    return values


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("build_dir", type=Path)
    parser.add_argument("target")
    args = parser.parse_args(argv)

    build_dir = args.build_dir.resolve()
    cache_path = build_dir / "CMakeCache.txt"
    if not cache_path.is_file():
        parser.error(f"{build_dir} has no CMakeCache.txt")
    cache = cache_values(cache_path)
    cuda_root = cache.get("CUDAToolkit_ROOT") or cache.get(
        "CUDA_TOOLKIT_ROOT_DIR", "")
    if not cuda_root:
        parser.error("CUDA-enabled build has no cached toolkit root")
    cuda_root = Path(cuda_root).resolve()
    nvcc = cuda_root / "bin" / "nvcc"
    if not nvcc.is_file():
        parser.error(f"cached CUDA toolkit does not contain {nvcc}")

    target_dir = build_dir / "CMakeFiles" / f"{args.target}.dir"
    rules_path = target_dir / "build.make"
    flags_path = target_dir / "flags.make"
    if not rules_path.is_file() or not flags_path.is_file():
        parser.error(f"{args.target} has no generated Makefile compile rules")

    rules = rules_path.read_text(encoding="utf-8")
    compile_lines = [
        line for line in rules.splitlines()
        if " -c " in line and "$(CXX_COMPILER)" in line
    ]
    # CMake expands CMAKE_CXX_COMPILER into each generated rule.
    if not compile_lines:
        compiler = cache.get("CMAKE_CXX_COMPILER", "")
        compile_lines = [
            line for line in rules.splitlines()
            if " -c " in line and compiler and compiler in line
        ]
    if not compile_lines:
        parser.error(f"could not find a generated compile rule for {args.target}")

    expected_prefix = (
        f"CUDA_ROOT={cuda_root} PATH={cuda_root / 'bin'}:"
    )
    for line in compile_lines:
        if "cmake -E env " not in line or expected_prefix not in line:
            parser.error(
                "generated compile rule does not restore the CUDA toolkit "
                "environment; reconfigure through the shared CUDA module"
            )

    flags = flags_path.read_text(encoding="utf-8")
    optimization_flags = re.findall(r"(?<![A-Za-z0-9_])-O(?:[0-3]|s)(?![A-Za-z0-9_])", flags)
    if "nvcc_wrapper" in cache.get("CMAKE_CXX_COMPILER", ""):
        if len(optimization_flags) != 1:
            parser.error(
                "nvcc_wrapper compile flags must contain exactly one "
                f"optimization level, found {optimization_flags}"
            )

    print(
        f"{args.target}: CUDA_ROOT and nvcc PATH are embedded in "
        f"{len(compile_lines)} generated compile rules; "
        f"optimization flags={optimization_flags}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
