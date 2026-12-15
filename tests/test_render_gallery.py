"""Tests for the gallery's current density and realized-STL renderers."""
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "docs" / "scripts"))
from render_gallery import palette, render_2d, render_stl_isometric


class GalleryRendererTests(unittest.TestCase):
    def test_palette_is_monotone_and_bounded(self):
        self.assertEqual(palette(-1, "elasticity"), palette(0, "elasticity"))
        self.assertEqual(palette(2, "heat"), palette(1, "heat"))
        self.assertNotEqual(palette(0, "heat"), palette(1, "heat"))

    def test_density_preview_writes_rgb_image(self):
        points = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.)]
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "density.png"
            render_2d(points, [(list(range(4)), .8)], "test", "quad",
                      "elasticity", output)
            with Image.open(output) as image:
                self.assertEqual(image.size, (1440, 920))
                self.assertEqual(image.mode, "RGB")

    def test_stl_preview_uses_realized_surface(self):
        class PolyData:
            n_cells = 4

        mesh = PolyData()
        plotter = MagicMock()
        plotter.screenshot.return_value = np.zeros((685, 1324, 3), dtype=np.uint8)
        pyvista = types.SimpleNamespace(PolyData=PolyData, read=MagicMock(return_value=mesh),
                                        Plotter=MagicMock(return_value=plotter))
        with tempfile.TemporaryDirectory() as directory, patch.dict(sys.modules, pyvista=pyvista):
            source = Path(directory) / "solid.stl"
            output = Path(directory) / "solid.png"
            render_stl_isometric(source, "test", "solid", output)
            pyvista.read.assert_called_once_with(source)
            self.assertIs(plotter.add_mesh.call_args.args[0], mesh)
            self.assertEqual(plotter.add_mesh.call_args.kwargs["opacity"], 1.0)
            plotter.close.assert_called_once()
            with Image.open(output) as image:
                self.assertEqual(image.size, (1440, 920))

    def test_empty_stl_is_rejected(self):
        class PolyData:
            n_cells = 0

        pyvista = types.SimpleNamespace(PolyData=PolyData, read=lambda _: PolyData())
        with patch.dict(sys.modules, pyvista=pyvista), self.assertRaisesRegex(ValueError, "no renderable"):
            render_stl_isometric("empty.stl", "test", "empty", "unused.png")


if __name__ == "__main__":
    unittest.main()
