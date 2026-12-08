import csv
import json
import math
import sys
from pathlib import Path


def main(prefix):
    prefix = Path(prefix)
    resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
    assert resolved["name"].startswith("zero-load-cantilever-")
    assert resolved["load"]["vertical_traction"] == 0.0
    assert resolved["physics"] == "elasticity"
    assert resolved["dimension"] in {2, 3}

    with Path(str(prefix) + ".csv").open(newline="") as stream:
        history = list(csv.DictReader(stream))
    assert len(history) == 2, history
    assert int(history[-1]["iteration"]) == 1
    assert float(history[-1]["compliance"]) == 0.0
    assert float(history[-1]["max_design_change"]) == 0.0
    assert math.isclose(float(history[-1]["volume_fraction"]), 0.4,
                        rel_tol=0.0, abs_tol=1e-12)

    summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
    assert summary["schema_version"] == 1
    assert summary["physics"] == "elasticity"
    assert summary["iterations"] == 1
    assert summary["stop_reason"] == "change_tolerance"
    assert summary["final_objective"] == 0.0
    assert math.isclose(summary["volume_fraction"], 0.4,
                        rel_tol=0.0, abs_tol=1e-12)

    vtu = Path(str(prefix) + ".vtu").read_text()
    assert '<VTKFile type="UnstructuredGrid"' in vtu
    assert 'Name="density"' in vtu


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_zero_load_oc.py OUTPUT_PREFIX")
    main(sys.argv[1])
