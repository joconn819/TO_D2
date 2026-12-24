import hashlib
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools.reproduce_release_slice import build_identity


class BuildIdentityTests(unittest.TestCase):
    def test_cache_and_runtime_hashes_are_recorded(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "bin").mkdir()
            executable = root / "bin" / "topd2"
            executable.write_bytes(b"executable")
            library = root / "libexample.so"
            library.write_bytes(b"library")
            (root / "CMakeCache.txt").write_text(
                "CMAKE_BUILD_TYPE:STRING=Release\nCMAKE_CXX_COMPILER:FILEPATH=c++\n")

            def command(args, **kwargs):
                if args[0] == "ldd":
                    return f"libexample.so => {library} (0x1234)\n"
                return "compiler version\n"

            with patch("tools.reproduce_release_slice.subprocess.check_output",
                       side_effect=command):
                identity = build_identity(executable)
            self.assertEqual(identity["cmake"]["CMAKE_BUILD_TYPE"], "Release")
            self.assertEqual(identity["compiler_version"], "compiler version")
            self.assertEqual(identity["runtime_library_sha256"][str(library)],
                             hashlib.sha256(b"library").hexdigest())
            self.assertNotIn("0x1234", identity["runtime_libraries"][0])


if __name__ == "__main__":
    unittest.main()
