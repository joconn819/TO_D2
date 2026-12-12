import importlib.util
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]
MODULE_SPEC = importlib.util.spec_from_file_location(
    "cmake_build", ROOT / "tools" / "cmake_build.py"
)
cmake_build = importlib.util.module_from_spec(MODULE_SPEC)
MODULE_SPEC.loader.exec_module(cmake_build)


class CMakeBuildTests(unittest.TestCase):
    def test_cuda_path_is_prepended_once_even_when_already_present(self):
        cuda_bin = "/opt/cuda/bin"
        path = ":".join(["/usr/bin", cuda_bin, "/bin", cuda_bin])

        self.assertEqual(
            cmake_build.prepend_path_once(path, cuda_bin),
            ":".join([cuda_bin, "/usr/bin", "/bin"]),
        )

    def make_symlinked_toolkit(self, base):
        toolkit = base / "cuda-toolkit"
        nvcc = toolkit / "bin" / "nvcc"
        nvcc.parent.mkdir(parents=True)
        nvcc.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        link = base / "system-bin" / "nvcc"
        link.parent.mkdir()
        link.symlink_to(nvcc)
        return toolkit, link

    def test_resolves_cached_nvcc_symlink_to_real_toolkit_root(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            toolkit, link = self.make_symlinked_toolkit(base)
            cache = base / "CMakeCache.txt"
            cache.write_text(
                "CUDAToolkit_NVCC_EXECUTABLE:FILEPATH=" + str(link) + "\n",
                encoding="utf-8",
            )

            self.assertEqual(cmake_build.cuda_root_from_cache(cache), toolkit)

    def test_resolves_legacy_cmake_cuda_compiler_entry(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            toolkit, link = self.make_symlinked_toolkit(base)
            cache = base / "CMakeCache.txt"
            cache.write_text(
                "CMAKE_CUDA_COMPILER:FILEPATH=" + str(link) + "\n",
                encoding="utf-8",
            )

            self.assertEqual(cmake_build.cuda_root_from_cache(cache), toolkit)

    def test_detects_cuda_enabled_without_cmake_cache_type(self):
        with tempfile.TemporaryDirectory() as directory:
            cache = Path(directory) / "CMakeCache.txt"
            cache.write_text("Kokkos_ENABLE_CUDA:UNINITIALIZED=ON\n",
                             encoding="utf-8")

            self.assertTrue(cmake_build.cuda_enabled_in_cache(cache))

    def test_detects_cuda_enabled_with_boolean_cache_type(self):
        with tempfile.TemporaryDirectory() as directory:
            cache = Path(directory) / "CMakeCache.txt"
            cache.write_text("Kokkos_ENABLE_CUDA:BOOL=ON\n",
                             encoding="utf-8")

            self.assertTrue(cmake_build.cuda_enabled_in_cache(cache))

    def test_does_not_treat_disabled_cache_as_cuda_build(self):
        with tempfile.TemporaryDirectory() as directory:
            cache = Path(directory) / "CMakeCache.txt"
            cache.write_text("Kokkos_ENABLE_CUDA:BOOL=OFF\n",
                             encoding="utf-8")

            self.assertFalse(cmake_build.cuda_enabled_in_cache(cache))

    def test_cuda_launcher_prefix_is_removed_without_dropping_other_launchers(self):
        cmake = "/usr/bin/cmake"
        cached = ";".join([
            cmake, "-E", "env", "CUDA_ROOT=/opt/cuda",
            "PATH=/opt/cuda/bin:/usr/bin", cmake, "-E", "env",
            "CUDA_ROOT=/old-cuda", "PATH=/old-cuda/bin:/usr/bin",
            "/usr/bin/sccache",
        ])

        self.assertEqual(
            cmake_build.strip_cuda_env_prefix(cached, cmake),
            ["/usr/bin/sccache"],
        )

    def test_cuda_launcher_prefix_preserves_unwrapped_launcher(self):
        self.assertEqual(
            cmake_build.strip_cuda_env_prefix("/usr/bin/sccache", "/usr/bin/cmake"),
            ["/usr/bin/sccache"],
        )

    def test_standalone_kokkos_helper_persists_compile_and_link_environment(self):
        with tempfile.TemporaryDirectory() as directory:
            build = Path(directory) / "build"
            build.mkdir()
            toolkit = Path(directory) / "cuda"
            (toolkit / "bin").mkdir(parents=True)
            (toolkit / "bin" / "nvcc").touch()
            cache = build / "CMakeCache.txt"
            cache.write_text("\n".join([
                f"CUDAToolkit_ROOT:PATH={toolkit}",
                "CMAKE_PROJECT_NAME:STATIC=Kokkos",
                "CMAKE_CXX_COMPILER:FILEPATH=/opt/kokkos/bin/nvcc_wrapper",
                "CMAKE_HOME_DIRECTORY:INTERNAL=/src/kokkos",
            ]) + "\n", encoding="utf-8")

            calls = []

            def record_call(command, **kwargs):
                calls.append(command)
                return mock.Mock(returncode=0)

            with mock.patch.object(cmake_build.shutil, "which", return_value="/usr/bin/cmake"), \
                    mock.patch.object(cmake_build.subprocess, "run", side_effect=record_call):
                self.assertEqual(cmake_build.main([str(build), "--parallel", "1"]), 0)

            self.assertEqual(len(calls), 2)
            configure = calls[0]
            launcher_args = [arg for arg in configure
                             if arg.startswith("-DCMAKE_CXX_COMPILER_LAUNCHER:STRING=")]
            link_args = [arg for arg in configure
                         if arg.startswith("-DCMAKE_CXX_LINKER_LAUNCHER:STRING=")]
            self.assertEqual(len(launcher_args), 1)
            self.assertEqual(len(link_args), 1)
            self.assertIn("CUDA_ROOT=" + str(toolkit), launcher_args[0])
            self.assertIn("CUDA_ROOT=" + str(toolkit), link_args[0])
            self.assertIn("PATH=" + str(toolkit / "bin") + os.pathsep,
                          launcher_args[0])
            self.assertIn("PATH=" + str(toolkit / "bin") + os.pathsep,
                          link_args[0])
            self.assertEqual(calls[1][-2:], ["--parallel", "1"])


if __name__ == "__main__":
    unittest.main()
