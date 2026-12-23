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
             "Generated from `Optimizers/optimizer_capabilities.json`. The maximum",
             "inequality count includes one shared volume bound. The case validator",
             "checks the selected physics, mesh, response combinations, material,",
             "filter and solver. Run `topd2 validate CASE --explain` for a specific case.",
             "The standalone reference adapters have separate limits.", "",
             "| Optimizer | Formulation | Design | Max inequalities | Equalities | Dimensions |",
             "|---|---|---|---:|---|---|"]
    for item in data["optimizers"]:
        lines.append("| " + " | ".join((
            item["name"], ", ".join(item["formulations"]), ", ".join(item["design_variables"]),
            str(item["maximum_inequality_constraints"]), "yes" if item["equality_constraints"] else "no",
            ", ".join(map(str, item.get("dimensions", ["case dependent"]))))) + " |")
    lines += ["", "## Bounds and derivative inputs", "",
              "The continuous lower bound comes from `optimization.minimum_density`.",
              "Binary methods use objective sensitivities and cell volumes for ranking.",
              "SAND adds state variables and equilibrium equalities. The Hessian column",
              "indicates whether the caller must supply second derivatives.", "",
              "| Method | Design bounds | Objective gradient | Constraint gradients | Hessian | Subproblem |",
              "|---|---|---|---|---|---|"]
    for item in data["optimizers"]:
        flags = ["yes" if item[k] else "no" for k in (
            "requires_objective_gradient", "requires_constraint_gradients", "requires_hessian")]
        bounds = "{0, 1}" if item["design_bounds"] == "binary" else "[minimum_density, 1]"
        lines.append("| " + " | ".join([item["name"], bounds, *flags, item["subproblem_solver"]]) + " |")
    lines += ["", "## Inequality kinds", "",
              "The list is the union over supported cases. Principal stress limits",
              "use the specialized L-bracket path. The general cantilever accepts",
              "one displacement and one von Mises limit alongside volume in 2D MMA.", ""]
    for item in data["optimizers"]:
        kinds = ", ".join("`" + kind + "`" for kind in item["constraint_kinds"])
        lines.append(f"- **{item['name']}** supports {kinds}.")
    lines += ["", "See the [method screen](optimizer-family-screen.md) for measured",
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
