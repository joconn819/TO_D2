#!/usr/bin/env python3
"""Build a CMake tree while supplying CUDA_ROOT to Kokkos nvcc_wrapper."""

import argparse
import os
from pathlib import Path
import shutil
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

    candidates = [
        cache.get("CUDAToolkit_ROOT", ""),
        cache.get("CUDA_TOOLKIT_ROOT_DIR", ""),
        os.environ.get("CUDA_ROOT", ""),
        str(Path.home() / ".local" / "cuda-13.3"),
        str(Path(__file__).resolve().parents[1] / "build" / "cuda13-local"
            / "usr" / "local" / "cuda-13.3"),
    ]
    nvcc_candidates = [
        cache.get("CUDAToolkit_NVCC_EXECUTABLE", ""),
        cache.get("CMAKE_CUDA_COMPILER", ""),
    ]
    for nvcc in nvcc_candidates:
        if not nvcc:
            continue
        # Resolve symlinks before deriving the toolkit root. System packages
        # commonly expose nvcc through /usr/bin, while nvcc_wrapper needs the
        # real toolkit prefix for its headers and runtime libraries.
        candidates.insert(0, str(Path(nvcc).resolve().parent.parent))
    path_nvcc = shutil.which("nvcc")
    if path_nvcc:
        candidates.insert(0, str(Path(path_nvcc).resolve().parent.parent))

    for candidate in candidates:
        if candidate and (Path(candidate) / "bin" / "nvcc").is_file():
            return Path(candidate).resolve()
    return None


def cuda_enabled_in_cache(cache_path):
    """Return whether the cache explicitly enables the Kokkos CUDA backend.

    CMake writes command-line ``-D`` options without a type as UNINITIALIZED,
    so checking only ``:BOOL=ON`` silently misses those builds.
    """
    for line in cache_path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith(("//", "#")):
            continue
        key, separator, value = line.partition("=")
        if separator and key.split(":", 1)[0] == "Kokkos_ENABLE_CUDA":
            return value.strip().upper() in {"ON", "TRUE", "YES", "1"}
    return False


def cache_values(cache_path):
    """Read CMake cache values without their type annotations."""
    values = {}
    for line in cache_path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith(("//", "#")):
            continue
        key, separator, value = line.partition("=")
        if separator:
            values[key.split(":", 1)[0]] = value
    return values


def strip_cuda_env_prefix(value, cmake):
    """Remove prefixes installed by this helper while retaining other launchers."""
    parts = value.split(";") if value else []
    while (len(parts) >= 5 and parts[0] == cmake
           and parts[1:3] == ["-E", "env"]
           and parts[3].startswith("CUDA_ROOT=")
           and parts[4].startswith("PATH=")):
        parts = parts[5:]
    return parts


def prepend_path_once(path, directory):
    """Put a directory first in PATH without growing duplicate entries."""
    directory = str(directory)
    entries = [entry for entry in path.split(os.pathsep)
               if entry and entry != directory]
    return os.pathsep.join([directory, *entries])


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
        # Build environments (including CI and managed shells) often do not
        # source the user's profile. nvcc_wrapper may look up nvcc by name even
        # when CUDA_ROOT is set, so make both discovery mechanisms explicit.
        env["PATH"] = prepend_path_once(env.get("PATH", ""), cuda_root / "bin")
    else:
        if cuda_enabled_in_cache(cache_path):
            parser.error(
                "this build uses CUDA, but nvcc was not found; install the toolkit "
                "or set CUDA_ROOT to its root directory"
            )

    # The standalone Kokkos build uses nvcc_wrapper as CMAKE_CXX_COMPILER.
    # Supplying CUDA_ROOT only to this helper invocation fixes just one build;
    # the next plain `cmake --build` loses that environment again. Install a
    # compiler launcher in the CMake cache so every generated compile rule
    # carries the toolkit root and PATH with it.
    cache = cache_values(cache_path)
    compiler = Path(cache.get("CMAKE_CXX_COMPILER", ""))
    is_standalone_kokkos = cache.get("CMAKE_PROJECT_NAME") == "Kokkos"
    is_nvcc_wrapper = "nvcc_wrapper" in compiler.name
    launcher = cache.get("CMAKE_CXX_COMPILER_LAUNCHER", "")
    link_launcher = cache.get("CMAKE_CXX_LINKER_LAUNCHER", "")
    cmake = shutil.which("cmake")
    if is_standalone_kokkos and is_nvcc_wrapper and cuda_root:
        if not cmake:
            parser.error("cmake was not found on PATH")
        source_dir = cache.get("CMAKE_HOME_DIRECTORY")
        if not source_dir:
            parser.error(f"{cache_path} has no CMAKE_HOME_DIRECTORY")
        cuda_env_prefix = [
            cmake,
            "-E",
            "env",
            f"CUDA_ROOT={cuda_root}",
            f"PATH={env['PATH']}",
        ]
        launcher_parts = cuda_env_prefix + strip_cuda_env_prefix(launcher, cmake)
        configure_command = [
            cmake,
            "-S",
            source_dir,
            "-B",
            str(build_dir),
        ]
        if ";".join(launcher_parts) != launcher:
            configure_command.append(
                "-DCMAKE_CXX_COMPILER_LAUNCHER:STRING=" + ";".join(launcher_parts)
            )
        link_launcher_parts = cuda_env_prefix + strip_cuda_env_prefix(
            link_launcher, cmake)
        if ";".join(link_launcher_parts) != link_launcher:
            configure_command.append(
                "-DCMAKE_CXX_LINKER_LAUNCHER:STRING="
                + ";".join(link_launcher_parts)
            )
        if len(configure_command) > 5:
            configure_result = subprocess.run(
                configure_command, env=env, check=False)
            if configure_result.returncode:
                return configure_result.returncode

    command = ["cmake", "--build", str(build_dir), *args.cmake_args]
    return subprocess.run(command, env=env, check=False).returncode


if __name__ == "__main__":
    sys.exit(main())
