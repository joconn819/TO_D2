#!/usr/bin/env python3
"""Check simultaneous 2D heat sinks through optimization and solid reanalysis."""
import json
import math
import sys
from pathlib import Path

if len(sys.argv) != 2:
    raise SystemExit("usage: check_heat_two_sinks.py OUTPUT_PREFIX")
prefix = Path(sys.argv[1])
resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
summary = json.loads(Path(str(prefix) + ".optimization.json").read_text())
profile = json.loads(Path(str(prefix) + ".profile.json").read_text())
reanalysis = json.loads(Path(str(prefix) + ".reanalysis.json").read_text())
realization = json.loads(Path(str(prefix) + ".realization.json").read_text())

sinks = resolved["load"]["sinks"]
assert len(sinks) == 2
assert resolved["physics"] == "heat" and resolved["dimension"] == 2
assert "internal-adaptation" in resolved["name"]
assert summary["physics"] == "heat"
assert math.isfinite(summary["initial_objective"]) and summary["initial_objective"] > 0
assert math.isfinite(summary["final_objective"]) and summary["final_objective"] > 0
assert 0.0 < summary["volume_fraction"] <= 1.0

nx, ny = profile["mesh_dimensions"]
assert [nx, ny] == resolved["mesh"]["effective_subdivisions"]
attachments = profile["attachments"]
assert len(attachments) == len(sinks)
mask = profile["mask"]
all_expected = set()
for sink, attachment in zip(
        sorted(sinks, key=lambda item: item["center_y"]), attachments):
    assert attachment["kind"] == "sink" and attachment["side"] == "left"
    lower = sink["center_y"] - 0.5 * sink["width_y"]
    upper = sink["center_y"] + 0.5 * sink["width_y"]
    rows = [row for row in range(ny)
            if lower <= (row + 0.5) / ny <= upper]
    if not rows:
        rows = [min(ny - 1, int(sink["center_y"] * ny))]
    expected = {(0, row) for row in rows}
    actual = {tuple(cell) for cell in attachment["cells"]}
    assert actual == expected, (actual, expected)
    assert all(mask[row][0] for row in rows), "realization lost a sink cell"
    assert not all_expected.intersection(expected), "sink attachments overlap on mesh"
    all_expected.update(expected)

assert reanalysis["analysis"] == "solid_only_heat_2d"
assert reanalysis["retained_cells"] > 0
assert reanalysis["dofs"] > 0
assert reanalysis["thermal_compliance"] > 0
assert math.isclose(reanalysis["generated_heat"], reanalysis["sink_heat_rate"],
                    rel_tol=1e-8, abs_tol=1e-10)
sink_rates = reanalysis["sink_heat_rates"]
assert len(sink_rates) == 2 and all(rate > 0 for rate in sink_rates)
assert math.isclose(sum(sink_rates), reanalysis["sink_heat_rate"],
                    rel_tol=1e-8, abs_tol=1e-10)
assert math.isclose(sink_rates[0], sink_rates[1], rel_tol=1e-8, abs_tol=1e-10)
assert reanalysis["relative_free_residual"] <= 1e-8
assert reanalysis["relative_heat_imbalance"] <= 1e-8
assert realization["threshold"] == 0.2
assert realization["validation"]["watertight"]
assert realization["validation"]["consistently_oriented"]
realized_fraction = realization["validation"]["realized_area_fraction"]
assert math.isclose(realized_fraction, 0.7708333333333334, abs_tol=1e-12)
assert realized_fraction > summary["volume_fraction"]
print("two-sink optimization and solid heat balance validated; connected diagnostic realization retains 77.08% area at threshold 0.2, above the 40% design target")
