"""Run bounded ESO controls and verify the exact removal schedule."""
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from render_beso_quality_screen import read_density, topology_metrics
from scale_runner import create_manifest, collect_manifest


def main(folder, backend):
    folder.mkdir(parents=True, exist_ok=True)
    reports = {}
    for name, changes in [
        ("pilot", {}), ("cap", dict(iterations=4)), ("full", dict(volume_fraction=1.)),
        ("identity", dict(design_filter="identity", filter_radius=0.)),
        ("fractional", dict(volume_fraction=.4132, move_limit=.013, iterations=60)),
        ("connected", {})]:
        case = json.loads((ROOT/"cases/eso-cantilever-2d-32-update.json").read_text())
        case["name"] = name
        case["optimization"].update(changes)
        if name == "connected":
            case["optimizer"] = "BESO_CONNECTED"
        prefix = folder/name
        source = prefix.with_suffix(".json")
        source.write_text(json.dumps(case, indent=2)+"\n")
        subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", source,
                        "--backend", backend, "--output-dir", folder,
                        "--executable", ROOT/f"build/repo-{backend}/projection-bin/topd2"],
                       check=True, timeout=180)
        subprocess.run([sys.executable, ROOT/"tests/check_case_outputs.py", prefix], check=True)
        summary = json.loads(prefix.with_suffix(".optimization.json").read_text())
        field = read_density(prefix.with_suffix(".vtu"), 80, 40)
        assert all(v in (0, 1) for row in field for v in row)
        assert all(row[0] for row in field) and all(field[i][-1] for i in range(26, 34))
        assert abs(sum(map(sum, field))/3200-summary["volume_fraction"]) < 1e-10
        if name != "connected":
            manifest = create_manifest(source, "eso-"+name, "routine")
            collect_manifest(manifest, history_path=prefix.with_suffix(".csv"),
                             optimization_summary_path=prefix.with_suffix(".optimization.json"),
                             linear_solve_path=prefix.with_suffix(".linear-solves.csv"))
        reports[name] = dict(summary=summary, topology=topology_metrics(field))
    (folder/"checks.json").write_text(json.dumps(reports, indent=2)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
