import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from density_grid_3d import DensityGrid3D
from extrude import write_ascii_stl
from remeshed_volume import reanalyze
from voxel_surface import extract_voxel_surface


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
