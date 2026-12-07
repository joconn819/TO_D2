import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "docs" / "scripts"))
from PIL import Image

from render_gallery import horizontal_slice_polygon, palette, render_3d_slices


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


if __name__ == "__main__":
    unittest.main()
