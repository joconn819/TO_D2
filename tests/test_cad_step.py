import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from cad_step import export_step
from density_grid_3d import DensityGrid3D
from extrude import write_ascii_stl
from voxel_surface import extract_voxel_surface


class CadStepTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.source = self.root / "input.stl"
        self.output = self.root / "output.step"
        self.addCleanup(self.temp.cleanup)

    def make_grid(self, values):
        nx = len(values[0][0])
        ny = len(values[0])
        nz = len(values)
        grid = DensityGrid3D(nx, ny, nz, (0., 0., 0.), (1., 1., 1.),
                             (float(nx), float(ny), float(nz)), values)
        write_ascii_stl(extract_voxel_surface(grid), self.source)

    def test_limits_and_existing_destination_preserve_input(self):
        self.make_grid((((1., 1.), (1., 0.)),))
        original = self.source.read_bytes()
        with self.assertRaisesRegex(ValueError, "triangle count"):
            export_step(self.source, self.output, units="mm", max_triangles=1)
        self.assertFalse(self.output.exists())
        self.output.write_text("existing")
        with self.assertRaisesRegex(ValueError, "already exists"):
            export_step(self.source, self.output, units="mm")
        self.assertEqual(self.source.read_bytes(), original)
        self.assertEqual(self.output.read_text(), "existing")

    @unittest.skipUnless(importlib.util.find_spec("OCP"), "optional OCP dependency")
    def test_l_solid_round_trip(self):
        self.make_grid((((1., 1.), (1., 0.)),))
        result = export_step(self.source, self.output, units="m")
        self.assertAlmostEqual(result["mesh_volume"], 3.)
        self.assertAlmostEqual(result["roundtrip_volume"], 3., places=7)
        self.assertTrue(self.output.read_text().startswith("ISO-10303-21"))

    @unittest.skipUnless(importlib.util.find_spec("OCP"), "optional OCP dependency")
    def test_disconnected_shell_rejected(self):
        self.make_grid((((1., 0., 1.),),))
        original = self.source.read_bytes()
        with self.assertRaisesRegex(ValueError, "one closed shell"):
            export_step(self.source, self.output, units="mm")
        self.assertEqual(self.source.read_bytes(), original)
        self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
