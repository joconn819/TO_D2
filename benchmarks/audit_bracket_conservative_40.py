#!/usr/bin/env python3
"""Audit conservative 3D principal-stress constraints and backend trajectories."""
import argparse
import json
from pathlib import Path

from audit_bracket_principal_40 import ROOT, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--summaries", type=Path, help="directory with mode-backend.log files")
    args = parser.parse_args()
    report = {}
    for mode in ("maximum", "minimum"):
        case = ROOT / f"cases/l-bracket-3d-{mode}-principal-40-conservative.json"
        a, fa, ra = audit(args.directory / f"{mode}-serial", mode, case)
        b, fb, rb = audit(args.directory / f"{mode}-cuda", mode, case)
        if len(a) != 41 or len(b) != 41 or fa.keys() != fb.keys():
            raise ValueError("expected matched 40-update runs")
        gaps = {key: max(abs(float(x[key])-float(y[key]))/max(1., abs(float(x[key])))
                         for x, y in zip(a, b)) for key in a[0]}
        density_gap = max(abs(fa[k]-fb[k]) for k in fa)
        if args.summaries:
            for backend, record in (("serial", ra), ("cuda", rb)):
                summary = json.loads((args.summaries / f"{mode}-{backend}.log")
                                     .read_text().splitlines()[-1])
                peak = record["final_reference"][f"sampled_{mode}"]
                ks = summary[f"final_ks_{mode}_principal_stress"]
                sign = 1 if mode == "maximum" else -1
                if (abs(summary[f"final_sampled_{mode}_principal_stress"]-peak) > 1e-6 or
                    abs(summary["final_ks_minus_sampled_signed"]-sign*(ks-peak)) > 1e-6):
                    raise ValueError("sampled stress summary mismatch")
        report[mode] = dict(serial=ra, cuda=rb, maximum_scaled_history_gaps=gaps,
                            maximum_density_gap=density_gap,
                            trajectory_parity=max(gaps.values()) <= 1e-6 and density_gap <= 1e-6)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
