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
    parser.add_argument(
        "targets", nargs="*",
        help="optional generated targets to check; defaults to every target")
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

    expected_prefix = (
        f"CUDA_ROOT={cuda_root} PATH={cuda_root / 'bin'}:"
    )
    if args.targets:
        target_dirs = [build_dir / "CMakeFiles" / f"{name}.dir"
                       for name in args.targets]
    else:
        # CMake can leave directories for targets removed since the last
        # configuration. Inspect only the current generated target list.
        target_list = build_dir / "CMakeFiles" / "TargetDirectories.txt"
        if not target_list.is_file():
            parser.error(f"{build_dir} has no generated target list")
        target_dirs = sorted(Path(line) for line in
                             target_list.read_text(encoding="utf-8").splitlines()
                             if line.endswith(".dir"))
    if not target_dirs:
        parser.error(f"{build_dir} has no generated target directories")

    compiler = cache.get("CMAKE_CXX_COMPILER", "")
    checked_targets = 0
    checked_rules = 0
    for target_dir in target_dirs:
        name = target_dir.name.removesuffix(".dir")
        rules_path = target_dir / "build.make"
        flags_path = target_dir / "flags.make"
        if not rules_path.is_file() or not flags_path.is_file():
            if args.targets:
                parser.error(f"{name} has no generated Makefile compile rules")
            continue

        rules = rules_path.read_text(encoding="utf-8")
        compile_lines = [line for line in rules.splitlines()
                         if " -c " in line and
                         ("$(CXX_COMPILER)" in line or
                          (compiler and compiler in line))]
        if not compile_lines:
            if args.targets:
                parser.error(f"could not find a generated compile rule for {name}")
            continue

        for line in compile_lines:
            if "cmake -E env " not in line or expected_prefix not in line:
                parser.error(
                    f"{name} has a generated compile rule without the cached "
                    "CUDA_ROOT and nvcc PATH; reconfigure through the shared "
                    "CUDA module"
                )

        flags = flags_path.read_text(encoding="utf-8")
        optimization_flags = re.findall(
            r"(?<![A-Za-z0-9_])-O(?:[0-3]|s)(?![A-Za-z0-9_])", flags)
        if "nvcc_wrapper" in compiler and len(optimization_flags) > 1:
            parser.error(
                f"{name} nvcc_wrapper flags must contain at most one "
                f"optimization level, found {optimization_flags}"
            )
        checked_targets += 1
        checked_rules += len(compile_lines)

    if not checked_targets:
        parser.error("no CUDA compiler targets with generated compile rules were checked")
    print(
        f"{checked_targets} targets: CUDA_ROOT and nvcc PATH are embedded in "
        f"{checked_rules} generated compile rules; optimization flags="
        f"{optimization_flags}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
