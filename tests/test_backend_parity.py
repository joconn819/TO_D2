import tempfile
import unittest
from pathlib import Path

from check_backend_parity import main


class BackendParityTests(unittest.TestCase):
    def compare_histories(self, metric):
        with tempfile.TemporaryDirectory() as directory:
            cpu = Path(directory) / "cpu.csv"
            gpu = Path(directory) / "gpu.csv"
            header = f"iteration,{metric},volume_fraction,max_design_change\n"
            history = "0,12.5,0.4,0.0\n1,10.0,0.4,0.1\n"
            cpu.write_text(header + history, encoding="utf-8")
            gpu.write_text(header + history, encoding="utf-8")
            main(str(cpu), str(gpu))

    def test_compares_heat_objective_histories(self):
        self.compare_histories("objective")

    def test_compares_elasticity_compliance_histories(self):
        self.compare_histories("compliance")


if __name__ == "__main__":
    unittest.main()
