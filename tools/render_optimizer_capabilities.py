#!/usr/bin/env python3
"""Render the registered optimizer capability table."""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "benchmarks/optimizer-capabilities.md"


def render():
    data = json.loads((ROOT / "Optimizers/optimizer_capabilities.json").read_text())
    lines = ["# Registered optimizer capabilities", "",
             "Generated from `Optimizers/optimizer_capabilities.json`. These are",
             "upper bounds; case validation also checks physics, geometry, material,",
             "filter and solver restrictions. Run `topd2 validate CASE --explain`",
             "for the selected case. Standalone implicit pilots have separate limits.", "",
             "| Optimizer | Formulation | Design | Inequalities | Equality | Dimensions |",
             "|---|---|---|---|---|---|"]
    for item in data["optimizers"]:
        join = lambda values: ", ".join(str(v) for v in values)
        lines.append("| " + " | ".join((
            item["name"], join(item["formulations"]), join(item["design_variables"]),
            join(item["constraint_kinds"]), "yes" if item["equality_constraints"] else "no",
            join(item.get("dimensions", ["case dependent"])))) + " |")
    lines += ["", "All registered optimizers require objective gradients. Trust-region",
              "and interior-point adapters are not registered. SAND size limits",
              "and binary material restrictions are enforced by the case validator.",
              "", "See the [method screen](optimizer-family-screen.md) for measured",
              "continuous and binary results and [the SAND screen](method-mesh-screen.md)",
              "for convergence limits.", ""]
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    content = render()
    if args.check:
        if not OUTPUT.exists() or OUTPUT.read_text() != content:
            raise SystemExit("optimizer capability table is stale")
    else:
        OUTPUT.write_text(content)


if __name__ == "__main__":
    main()
