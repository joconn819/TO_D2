"""Audit archived Gmsh scoped-load results and render the final density schematic."""
import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/assets/data/gmsh-scoped-bracket-20261225"


def rows(name):
    with (DATA / name).open() as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = {}
    for label in ("final", "tight"):
        summaries = [json.loads((DATA / f"{label}-{backend}.json").read_text())
                     for backend in ("serial", "cuda")]
        fields = [rows(f"{label}-{backend}.density.csv") for backend in ("serial", "cuda")]
        centers = [rows(f"{label}-{backend}.cell-centers.csv") for backend in ("serial", "cuda")]
        assert centers[0] == centers[1]
        assert len(fields[0]) == len(fields[1]) == len(centers[0]) == 256
        density_error = max(abs(float(a["density"])-float(b["density"]))
                            for a, b in zip(*fields, strict=True))
        assert density_error < 1e-7
        response_errors = {key: abs(summaries[0][key]-summaries[1][key]) for key in
                           ("final_compliance", "final_displacement", "final_ks_von_mises_stress",
                            "final_active_volume_fraction")}
        assert max(response_errors.values()) < 1e-6
        residuals = {}
        for backend in ("serial", "cuda"):
            records = rows(f"{label}-{backend}.response-constraints.csv")
            assert len(records) == 42
            for record in records:
                key = record["type"]
                assert record["load_case"] == {
                    "ks_maximum_von_mises_stress": "downward",
                    "displacement_magnitude": "transverse"}[key]
                value = (float(record["value"])-float(record["upper_bound"]))/float(record["scale"])
                assert abs(value-float(record["normalized_residual"])) < 1e-12
                assert value <= 1e-6
                residuals[key] = max(residuals.get(key, -float("inf")), value)
        report[label] = {"max_density_difference": density_error,
                         "absolute_final_response_differences": response_errors,
                         "maximum_normalized_residuals": residuals}
    if args.write:
        (DATA / "parity.json").write_text(json.dumps(report, indent=2)+"\n")
        render()
    else:
        print(json.dumps(report, indent=2))


def render():
    centers = rows("final-serial.cell-centers.csv")
    density = rows("final-serial.density.csv")
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 870 350" role="img" aria-label="Separate bracket load states and optimized density">',
             '<defs><marker id="arrow" markerWidth="7" markerHeight="7" refX="6" refY="3" orient="auto"><path d="M0 0 L6 3 L0 6Z" fill="#d45b31"/></marker></defs>',
             '<rect width="870" height="350" rx="12" fill="#f3f6fa"/>']
    for panel, title in enumerate(("Downward load · stress", "Transverse load · displacement", "Final density")):
        x0, y0, size = 22+panel*286, 300, 238
        parts.append(f'<text x="{x0}" y="30" font-family="sans-serif" font-size="15" font-weight="bold" fill="#183047">{title}</text>')
        for center, field in zip(centers, density, strict=True):
            x, y = float(center["x_center"]), float(center["y_center"])
            shade = int(245-205*float(field["density"])) if panel == 2 else 210
            parts.append(f'<rect x="{x0+(x-.025)*size:.3f}" y="{y0-(y+.025)*size:.3f}" width="{size*.05:.3f}" height="{size*.05:.3f}" fill="rgb({shade},{shade},{shade})"/>')
        parts.append(f'<path d="M{x0} {y0-size}h{size*.4}" stroke="#28769c" stroke-width="5"/>')
        if panel < 2:
            x, y = x0+.975*size, y0-.4*size
            start = (x, y-48) if panel == 0 else (x-55, y)
            parts.append(f'<path d="M{start[0]} {start[1]} L{x} {y}" stroke="#d45b31" stroke-width="4" marker-end="url(#arrow)"/>')
        else:
            x, y = x0+.8*size, y0-.2*size
            parts.append(f'<circle cx="{x}" cy="{y}" r="4" fill="#d45b31"/>')
    parts.append('<text x="22" y="329" font-family="sans-serif" font-size="13" fill="#304860">Blue edge: clamp. Orange arrows: separate resultants. Orange dot: displacement sample.</text></svg>')
    (DATA / "bracket.svg").write_text("\n".join(parts)+"\n")


if __name__ == "__main__":
    main()
