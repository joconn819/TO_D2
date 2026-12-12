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


if __name__ == "__main__":
    unittest.main()
