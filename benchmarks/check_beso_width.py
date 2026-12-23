#!/usr/bin/env python3
"""Audit connected BESO histories and compare internal and exterior-aware widths."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from audit_beso_realization import audit
from render_beso_quality_screen import read_density, topology_metrics
from render_beso_solid_qualification import member_widths

DATA = ROOT / "docs/assets/data"


def widths(mask):
    ny = len(mask)
    nx = 2 * ny
    if any(len(row) != nx or any(v not in (0, 1) for v in row) for row in mask):
        raise ValueError("expected a binary 2:1 cantilever")
    expected = math.floor(0.4 * nx * ny)
    if sum(map(sum, mask)) != expected:
        raise ValueError("wrong number of retained cells")
    loaded = [i for i in range(ny) if min(i+1, .6*ny) - max(i, .4*ny) > 1e-12]
    exposed = topology_metrics(mask)["perimeter_edges_per_solid_cell"] * expected
    return dict(internal=member_widths(mask, 1/ny),
                exterior=member_widths(mask, 1/ny, exterior_void=True),
                perimeter_m=round(exposed)/ny, retained=expected,
                missing_load_rows=[i for i in loaded if not mask[i][-1]],
                missing_clamp_rows=[i for i in range(ny) if not mask[i][0]])


def measure(folder, name):
    def load(ext):
        return json.loads((folder/f"{name}.{ext}.json").read_text())

    opt = load("optimization")
    profile = load("profile")
    record = load("realization")
    solid = load("reanalysis")
    mask = profile["mask"]
    ny, nx = len(mask), len(mask[0])
    check = audit(profile, record, solid, .4)
    result = widths(mask)
    if not math.isclose(solid["applied_vertical_force"], -.2, rel_tol=0, abs_tol=1e-13):
        raise ValueError(f"clipped traction resultant changed for {name}")
    if (not check["passed"] or record["validation"]["attachment_added_cells"] or
            result["missing_load_rows"] or result["missing_clamp_rows"] or
            read_density(folder/f"{name}.vtu", nx, ny) != mask):
        raise ValueError(f"solid or binary attachment audit failed for {name}")
    with (folder/f"{name}.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    with (folder/f"{name}.linear-solves.csv").open() as stream:
        solves = list(csv.DictReader(stream))
    residuals = [float(r["relative_true_residual"]) for r in solves]
    if (len(rows) != opt["iterations"]+1 or len(solves) != len(rows)+int(opt.get("best_design_restored", False))
            or not all(0 <= r <= 1e-8 for r in residuals)):
        raise ValueError(f"invalid solve trace for {name}, max residual {max(residuals)}")
    target = result["retained"] / (nx*ny)
    exact = [r for r in rows if abs(float(r["volume_fraction"])-target) < 1e-12]
    best = min(float(r["compliance"]) for r in exact)
    selected = opt.get("best_design_iteration", opt["iterations"])
    if (not math.isclose(best, opt["final_objective"], rel_tol=1e-10) or
            not math.isclose(float(rows[selected]["compliance"]), best, rel_tol=1e-10) or
            rows[selected] not in exact):
        raise ValueError("selected design does not reproduce the best exact-volume state")
    stable = opt["stop_reason"] == "beso_stability_window"
    if stable != (len(rows) >= 6 and all(r in exact and float(r["max_design_change"]) == 0
                                        for r in rows[-5:])):
        raise ValueError("inconsistent stability reason")
    # For these fixtures the fixed-volume swap allowance is 0.2% per direction.
    swaps = [float(r["max_design_change"])*nx*ny/2 for r in exact[1:]]
    if any(abs(s-round(s)) > 1e-8 or s > math.floor(.002*nx*ny)+1e-8 for s in swaps):
        raise ValueError("fixed-volume swap budget exceeded")
    result.update(stop=opt["stop_reason"], stable=stable, updates=opt["iterations"],
                  selected=selected, best=best, terminal=float(rows[-1]["compliance"]),
                  last_swaps=round(swaps[-1]), max_swaps=round(max(swaps)),
                  max_residual=max(residuals), solid=solid["compliance"],
                  loops=record["validation"]["boundary_loop_count"], audit=check)
    return result


def pair(a, b):
    if a["retained"] != b["retained"]:
        raise ValueError("different volumes")
    changes = {key: b[key]["p90_cell_units"] - a[key]["p90_cell_units"]
               for key in ("internal", "exterior")}
    result = dict(baseline=a, penalty=b, p90_change_cells=changes,
                  resolved_narrowing=max(changes.values()) < -2,
                  perimeter_change=b["perimeter_m"]/a["perimeter_m"]-1)
    if "solid" in a:
        result.update(solid_change=b["solid"]/a["solid"]-1, both_stable=a["stable"] and b["stable"])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--small-only", action="store_true")
    args = parser.parse_args()
    output = {}
    for size in (["128x64-clipped"] if args.small_only else ["128x64-clipped", "192x96"]):
        prefix = f"beso-width-control-{size}-"
        output[size] = pair(*(measure(args.folder, prefix+key)
                              for key in ("baseline", "width-penalty-0004")))
    # Historical fields are for geometry comparisons only. Older load
    # discretizations and stop windows differ from the new runs.
    for ny, files in ((64, ["beso-cycle-detection-128x64/selected-design/density.vtu",
                            "beso-width-control-128x64/beso-width-control-128x64-12cells-0004-density.vtu"]),
                      (128, [f"beso-width-refinement-256x128/{label}-density.vtu"
                             for label in ("baseline", "width_penalty_0004")])):
        output[f"archived-{ny*2}x{ny}"] = pair(*(widths(read_density(DATA/path, 2*ny, ny))
                                                  for path in files))
    print(json.dumps(output, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
