import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "docs" / "scripts"))
from PIL import Image

from render_gallery import (
    density_face_rgba,
    horizontal_slice_polygon,
    palette,
    render_3d_isometric,
    render_3d_slices,
)


class GalleryRendererTests(unittest.TestCase):
    def test_horizontal_slice_uses_one_four_vertex_hex_face(self):
        points = [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.0, 1.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 0.5),
            (1.0, 0.0, 0.5),
            (1.0, 1.0, 0.5),
            (0.0, 1.0, 0.5),
        ]
        polygon = horizontal_slice_polygon(points, list(range(8)))
        self.assertEqual(polygon, points[:4])
        self.assertEqual(len(polygon), 4)

    def test_horizontal_slice_rejects_non_hexahedral_cells(self):
        points = [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)]
        with self.assertRaisesRegex(ValueError, "hexahedral"):
            horizontal_slice_polygon(points, [0, 1, 2])

    def test_3d_renderer_fills_slice_cells_with_density_color(self):
        points = [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.0, 1.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 0.5),
            (1.0, 0.0, 0.5),
            (1.0, 1.0, 0.5),
            (0.0, 1.0, 0.5),
        ]
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "slice.png"
            render_3d_slices(points, [(list(range(8)), 0.8)], "test", "hex",
                             "elasticity", output)
            with Image.open(output) as image:
                self.assertEqual(image.getpixel((720, 480)), palette(0.8, "elasticity"))

    def test_density_surface_uses_partial_opacity(self):
        rgba = density_face_rgba(0.8, "elasticity")
        self.assertEqual(rgba[:3], palette(0.8, "elasticity"))
        self.assertGreater(rgba[3], 0)
        self.assertLess(rgba[3], 255)

    def test_isometric_renderer_draws_a_transparent_hex_cell(self):
        points = [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (1.0, 1.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
            (1.0, 0.0, 1.0),
            (1.0, 1.0, 1.0),
            (0.0, 1.0, 1.0),
        ]
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "isometric.png"
            render_3d_isometric(points, [(list(range(8)), 0.8)], "test", "hex",
                                "elasticity", output)
            with Image.open(output) as image:
                self.assertEqual(image.size, (1440, 920))
                self.assertEqual(image.mode, "RGB")
                self.assertGreater(len(image.getcolors(image.width * image.height)), 20)


if __name__ == "__main__":
    unittest.main()
