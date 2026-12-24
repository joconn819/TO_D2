#!/usr/bin/env python3
"""Audit native 3D bracket runs initialized from the SLSQP references."""
import argparse
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from audit_bracket_principal_40 import audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    result = {}
    for mode in ("maximum", "minimum"):
        case = ROOT / f"cases/l-bracket-3d-{mode}-principal-slsqp-10.json"
        a, fa, ra = audit(args.directory / f"{mode}-serial", mode, case)
        b, fb, rb = audit(args.directory / f"{mode}-cuda", mode, case)
        if len(a) != 11 or len(b) != 11:
            raise ValueError("expected ten updates")
        gap = max(abs(fa[k]-fb[k]) for k in fa)
        history_gap = max(abs(float(x["compliance"])-float(y["compliance"])) /
                          max(1., abs(float(x["compliance"]))) for x, y in zip(a, b))
        result[mode] = dict(serial=ra, cuda=rb, density_gap=gap,
                            compliance_history_relative_gap=history_gap,
                            parity=gap <= 1e-6 and history_gap <= 1e-6)
    print(json.dumps(result, indent=2))
    if not all(r["parity"] for r in result.values()):
        raise SystemExit("native trajectory parity failed")


if __name__ == "__main__":
    main()
