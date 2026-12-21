import csv
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
try:
    from l_bracket_realized_3d import evaluate, solid_response
except ModuleNotFoundError as error:
    if error.name not in ("numpy", "scipy"):
        raise
    evaluate = None


@unittest.skipIf(evaluate is None, "NumPy and SciPy required")
class RealizedSolidTests(unittest.TestCase):
    density = ROOT / "docs/assets/data/l-bracket-native-stress-3d-normalized-20261216/20x20x2/density.csv"

    def test_threshold_and_connectivity(self):
        result = evaluate(self.density, 20, 2, .3)
        self.assertEqual(result["solid_cells"], 354)
        self.assertLess(result["relative_free_residual"], 1e-8)
        with self.assertRaisesRegex(ValueError, "not face connected"):
            evaluate(self.density, 20, 2, .5)

    def test_export_matches_refined_analysis_and_preserves_attachments(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / "bracket"
            result = evaluate(self.density, 20, 2, .3, refinement=2, output_prefix=prefix)
            from extrude import read_ascii_stl, validate_closed_surface
            from voxel_realization import read_voxel_realization_record
            record = read_voxel_realization_record(prefix.with_suffix(".realization.json"))
            self.assertTrue(record["validation"]["watertight"])
            volume = validate_closed_surface(read_ascii_stl(prefix.with_suffix(".stl")))
            self.assertAlmostEqual(volume, result["solid_volume"])
            mask = prefix.with_suffix(".mask.bin").read_bytes()
            self.assertEqual(sum(mask) * 8, result["solid_cells"])
            self.assertEqual(len(mask), 800)
            self.assertEqual(len(result["attachment_cells_xyz"]["clamp_y_1"]), 16)
            self.assertEqual(len(result["attachment_cells_xyz"]["traction_y_0.4"]), 2)
            for cells in result["attachment_cells_xyz"].values():
                for i, j, k in cells:
                    self.assertEqual(mask[(k * 20 + j) * 20 + i], 1)
            for k in range(2):
                for j in range(8, 20):
                    self.assertFalse(any(mask[(k*20+j)*20+8:(k*20+j+1)*20]))
            self.assertLess(result["force_imbalance"], 1e-8)
            self.assertLess(result["moment_imbalance"], 1e-8)

    def test_full_solid_matches_scaled_native_response(self):
        with self.density.open() as stream:
            rows = list(csv.DictReader(stream))
        with tempfile.NamedTemporaryFile(mode="w", suffix=".csv") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            for row in rows:
                row["density"] = "1"
                writer.writerow(row)
            stream.flush()
            result = evaluate(stream.name, 20, 2, 1)
        expected = 8335.098798547948 * (.001 + .999*.4**3)
        self.assertAlmostEqual(result["compliance"]/expected, 1, places=9)

    def test_signed_solid_ks_and_normalization(self):
        import numpy as np
        vm = np.array([4., 4.])
        principal = np.array([[-3., 0., 5.], [-3., 0., 5.]])
        for kind, value in (("maximum_von_mises", 4.), ("maximum_principal", 5.),
                            ("minimum_principal", -3.)):
            spec = {"type": f"ks_{kind}_stress", "ks_parameter": 2., "scale": 1.,
                    "lower_bound" if value < 0 else "upper_bound": value}
            conservative = solid_response(vm, principal, spec)
            self.assertAlmostEqual(abs(conservative["value"]), abs(value) + np.log(2)/2)
            self.assertFalse(conservative["ks_feasible"])
            self.assertTrue(conservative["sampled_extreme_feasible"])
            spec["aggregation"] = "volume_normalized_log_mean_exp"
            normalized = solid_response(vm, principal, spec)
            self.assertEqual(normalized["value"], value)
            self.assertTrue(normalized["ks_feasible"])

    def test_anchored_column_cleanup(self):
        import numpy as np
        from l_bracket_trim import trim
        mask = np.ones((4, 4, 2), dtype=bool)
        mask[1:3, 1:3] = False
        protected = np.zeros_like(mask)
        protected[0, 0] = True
        # Removing any column opens the annulus or disconnects its profile.
        with self.assertRaisesRegex(ValueError, "no admissible"):
            trim(mask, protected, 22, lambda m: np.zeros((4, 4)))
        mask[:] = True
        out, trace = trim(mask, protected, 30, lambda m: np.zeros((4, 4)))
        self.assertTrue(out[0, 0].all())
        self.assertFalse(out[0, 1].any())
        self.assertEqual(trace["holes"], 0)
        self.assertTrue(mask.all())
        mask[2, 2, 0] = False
        with self.assertRaisesRegex(ValueError, "prismatic"):
            trim(mask, protected, 30, lambda m: np.zeros((4, 4)))

    def test_cell_work_and_mask_checks(self):
        from l_bracket_realized_3d import evaluate_mask, retained_mask
        mask, meta = retained_mask(self.density, 20, 2, .3)
        solid, work = evaluate_mask(mask, meta, .3, return_work=True)
        self.assertAlmostEqual(work.sum()/solid["compliance"], 1., places=8)
        self.assertFalse(work[~mask].any())
        mask[19, 7, 0] = False
        with self.assertRaisesRegex(ValueError, "attachment"):
            evaluate_mask(mask, meta, .3)

    def test_fixed_mask_subdivision(self):
        coarse = evaluate(self.density, 20, 2, .3)
        fine = evaluate(self.density, 20, 2, .3, refinement=2)
        self.assertEqual(fine["solid_cells"], 8 * coarse["solid_cells"])
        self.assertAlmostEqual(fine["solid_volume"], coarse["solid_volume"])
        self.assertGreater(fine["compliance"], coarse["compliance"])
        self.assertLess(fine["relative_free_residual"], 1e-8)
        with self.assertRaisesRegex(ValueError, "refined grid exceeds"):
            evaluate(self.density, 40, 4, .3, refinement=2)


if __name__ == "__main__":
    unittest.main()
