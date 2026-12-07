import tempfile
import unittest
from pathlib import Path

from check_backend_parity import main


class BackendParityTests(unittest.TestCase):
    def compare_histories(self, metric):
        with tempfile.TemporaryDirectory() as directory:
            cpu = Path(directory) / "cpu.csv"
            gpu = Path(directory) / "gpu.csv"
            header = (
                f"iteration,{metric},volume_fraction,max_design_change,"
                "material_interpolation,material_parameter,projection_beta,gray_fraction\n"
            )
            history = (
                "0,12.5,0.4,0.0,SIMP,1.0,0.0,0.2\n"
                "1,10.0,0.4,0.1,SIMP,1.5,0.0,0.1\n"
            )
            cpu.write_text(header + history, encoding="utf-8")
            gpu.write_text(header + history, encoding="utf-8")
            main(str(cpu), str(gpu))

    def test_compares_heat_objective_histories(self):
        self.compare_histories("objective")

    def test_compares_elasticity_compliance_histories(self):
        self.compare_histories("compliance")

    def test_rejects_different_material_laws(self):
        with tempfile.TemporaryDirectory() as directory:
            cpu = Path(directory) / "cpu.csv"
            gpu = Path(directory) / "gpu.csv"
            header = (
                "iteration,objective,volume_fraction,max_design_change,"
                "material_interpolation,material_parameter,projection_beta,gray_fraction\n"
            )
            cpu.write_text(header + "0,12.5,0.4,0.0,SIMP,3.0,0.0,0.2\n", encoding="utf-8")
            gpu.write_text(header + "0,12.5,0.4,0.0,RAMP,3.0,0.0,0.2\n", encoding="utf-8")
            with self.assertRaisesRegex(SystemExit, "material_interpolation"):
                main(str(cpu), str(gpu))

    def test_rejects_different_projection_schedules(self):
        with tempfile.TemporaryDirectory() as directory:
            cpu = Path(directory) / "cpu.csv"
            gpu = Path(directory) / "gpu.csv"
            header = (
                "iteration,objective,volume_fraction,max_design_change,"
                "material_interpolation,material_parameter,projection_beta,gray_fraction\n"
            )
            cpu.write_text(header + "0,12.5,0.4,0.0,SIMP,3.0,1.0,0.2\n", encoding="utf-8")
            gpu.write_text(header + "0,12.5,0.4,0.0,SIMP,3.0,2.0,0.2\n", encoding="utf-8")
            with self.assertRaisesRegex(SystemExit, "projection_beta"):
                main(str(cpu), str(gpu))


if __name__ == "__main__":
    unittest.main()
