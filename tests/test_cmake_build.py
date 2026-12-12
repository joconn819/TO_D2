import importlib.util
from pathlib import Path
import tempfile
import unittest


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


if __name__ == "__main__":
    unittest.main()
