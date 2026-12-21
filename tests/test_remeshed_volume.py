import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from density_grid_3d import DensityGrid3D
from extrude import write_ascii_stl
from remeshed_volume import attachment_faces, reanalyze, rectangular_patch
from voxel_surface import extract_voxel_surface


@unittest.skipUnless(importlib.util.find_spec("numpy"), "optional NumPy")
class AttachmentFaceTests(unittest.TestCase):
    def test_clipped_triangle_basis_and_centroid(self):
        import numpy as np
        mesh = dict(origin=[1., 2., 3.], physical_dimensions=[2., 3., 4.])
        tag = dict(face="x_max", ranges=dict(y=[.5, .75], z=[.125, .25]))
        xyz = np.array([[3., 2., 3.], [3., 5., 3.], [3., 5., 7.], [3., 2., 7.]])
        faces = np.array([[0, 1, 2], [0, 2, 3]])
        weights, area = rectangular_patch(xyz, faces, mesh, tag)
        self.assertAlmostEqual(area, .375)
        # This rectangle is wholly inside the first triangle. Integrals
        # of its linear traces equal the area times their centroid values.
        np.testing.assert_allclose(weights/area, [.375, .4375, .1875, 0.])
        with self.assertRaisesRegex(ValueError, "fitted"):
            rectangular_patch(xyz, faces, mesh, tag, fitted=True)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            rectangular_patch(xyz, faces[1:], mesh, tag)
        tag["ranges"] = dict(y=[.2, .8], z=[.2, .8])
        weights, area = rectangular_patch(xyz, faces, mesh, tag)
        np.testing.assert_allclose(weights @ xyz / area, [3., 3.5, 5.])
        np.testing.assert_allclose(weights / area, [.4, .1, .4, .1])
        tag["ranges"]["y"] = [.8, 1.2]
        with self.assertRaisesRegex(ValueError, "bounds"):
            rectangular_patch(xyz, faces, mesh, tag)

    def test_axes_and_interior_plane(self):
        import numpy as np
        faces = np.array([[0, 1, 2], [0, 2, 3]])
        for axis, name in enumerate("xyz"):
            for side, layer in (("min", 1), ("max", 0)):
                tag = dict(kind="load", name="patch", face=f"{name}_{side}", cells=[[0, 0, 0]])
                tag["cells"][0][axis] = layer
                record = dict(mesh=dict(origin=[0.]*3, spacing=[.5]*3, physical_dimensions=[1.]*3),
                              attachments=[tag])
                points = np.array([[.5, 0., 0.], [.5, .5, 0.], [.5, .5, .5], [.5, 0., .5]])
                points = np.roll(points, axis, axis=1)
                selected, area = attachment_faces(points, faces, record, "load")
                self.assertEqual(len(selected), 2)
                self.assertAlmostEqual(area, .25)
                with self.assertRaisesRegex(ValueError, "area"):
                    attachment_faces(points, faces[:1], record, "load")
                tag["cells"].append(tag["cells"][0])
                with self.assertRaisesRegex(ValueError, "duplicate"):
                    attachment_faces(points, faces, record, "load")


@unittest.skipUnless(all(importlib.util.find_spec(p) for p in ("numpy", "scipy", "tetgen")),
                     "optional NumPy, SciPy and TetGen dependencies")
class RemeshedVolumeTests(unittest.TestCase):
    def test_cube_heat_and_elasticity(self):
        grid = DensityGrid3D(1, 1, 1, (0., 0., 0.), (1., 1., 1.),
                             (1., 1., 1.), (((1.,),),))
        record = {"geometry": {"enclosed_volume": 1.},
                  "mesh": {"origin": [0., 0., 0.], "spacing": [1., 1., 1.],
                           "physical_dimensions": [1., 1., 1.]},
                  "attachments": [
                      {"name": "sink", "kind": "sink", "face": "x_min", "cells": [[0, 0, 0]]},
                      {"name": "clamp", "kind": "support", "face": "x_min", "cells": [[0, 0, 0]]},
                      {"name": "load", "kind": "load", "face": "x_max", "cells": [[0, 0, 0]]}]}
        with tempfile.TemporaryDirectory() as tmp:
            stl = Path(tmp)/"cube.stl"
            write_ascii_stl(extract_voxel_surface(grid), stl)
            heat, _ = reanalyze(stl, record, .002, "heat")
            self.assertLess(abs(heat["compliance"]-1/3), .02)
            self.assertLess(heat["relative_heat_imbalance"], 1e-8)
            tagged = dict(record, physical_patches={
                "source": dict(name="heater", face="x_max", ranges=dict(y=[0, 1], z=[0, 1]),
                               inward_flux=2.),
                "sink": dict(name="cold", face="x_min", ranges=dict(y=[0, 1], z=[0, 1]))})
            flux, (xyz, _, state) = reanalyze(stl, tagged, .002, "heat", source=0.)
            import numpy as np
            np.testing.assert_allclose(state[:, 0], 2*xyz[:, 0], atol=1e-8)
            self.assertAlmostEqual(flux["compliance"], 4., places=8)
            self.assertAlmostEqual(flux["surface_heat"], 2.)
            self.assertAlmostEqual(flux["sink_heat_rate"], 2., places=8)
            tagged["physical_patches"]["source"]["face"] = "x_min"
            with self.assertRaisesRegex(ValueError, "disjoint"):
                reanalyze(stl, tagged, .002, "heat", source=0.)
            solid, _ = reanalyze(stl, record, .002, "elasticity", force=-1.)
            self.assertLess(solid["relative_vertical_force_imbalance"], 1e-8)
            self.assertLess(solid["relative_free_residual"], 1e-8)
            self.assertGreater(solid["maximum_element_von_mises"], 0.)
            self.assertLessEqual(solid["volume_weighted_von_mises_rms"],
                                 solid["volume_weighted_von_mises_p4"])
            self.assertLessEqual(solid["volume_weighted_von_mises_p4"],
                                 solid["maximum_element_von_mises"])


if __name__ == "__main__":
    unittest.main()
