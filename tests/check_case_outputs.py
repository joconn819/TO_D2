import json
import math
import re
import sys
from pathlib import Path


def main(output_prefix):
    prefix = Path(output_prefix)
    resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text(encoding="utf-8"))
    history_path = Path(str(prefix) + ".csv")
    density_path = Path(str(prefix) + ".vtu")
    rows = history_path.read_text(encoding="utf-8").splitlines()
    vtu = density_path.read_text(encoding="utf-8")
    assert resolved["name"] == prefix.name
    assert resolved["physics"] in {"elasticity", "heat"}
    objective_column = "objective" if resolved["physics"] == "heat" else "compliance"
    assert rows[0] == (
        f"iteration,{objective_column},volume_fraction,max_design_change,"
        "simp_penalty,gray_fraction"
    )
    completed_iterations = int(rows[-1].split(",", maxsplit=1)[0])
    maximum_iterations = resolved["optimization"]["iterations"]
    tolerance = resolved["optimization"].get("change_tolerance", 0.0)
    if tolerance > 0.0:
        assert 1 <= completed_iterations <= maximum_iterations
        assert len(rows) == completed_iterations + 2
        assert float(rows[-1].split(",")[3]) <= tolerance
    else:
        assert completed_iterations == maximum_iterations
        assert len(rows) == maximum_iterations + 2
    for row in rows[1:]:
        values = row.split(",")
        assert len(values) == 6
        assert float(values[4]) > 0.0
        assert 0.0 <= float(values[5]) <= 1.0
        completed = int(values[0])
        design = resolved["optimization"]
        steps = design["penalty_continuation_iterations"]
        start = design["penalty"]
        end = design["penalty_final"]
        fraction = min(completed, steps) / steps if steps else 0.0
        expected_penalty = start + fraction * (end - start)
        assert math.isclose(float(values[4]), expected_penalty, rel_tol=1e-12)
    assert "<VTKFile" in vtu and 'Name="density"' in vtu
    if resolved["dimension"] == 3:
        piece = re.search(r'<Piece\b[^>]*NumberOfCells="(\d+)"', vtu)
        expected_cells = (
            resolved["mesh"]["nx"]
            * resolved["mesh"]["ny"]
            * resolved["mesh"]["nz"]
        )
        assert piece is not None and int(piece.group(1)) == expected_cells


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_case_outputs.py OUTPUT_PREFIX")
    main(sys.argv[1])
