#!/usr/bin/env python3
"""Check the tagged bracket with independent filtering, Q1 solves and restarts."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial.distance import cdist
from scipy.special import logsumexp

from l_bracket_material_solid_reference import read_rows
from l_bracket_stress_reference import LBracket, element_operators, von_mises

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases/l-bracket-40x40-design-regions.json"


sys.path.insert(0, str(ROOT/"realization"))
from realization_pipeline import realize_gmsh_active_density_to_solid


def budget_replay(directory, exe, n, rho, design, pad, order, solve):
    """Retain the densest 40% of design cells, checking threshold ties."""
    ranked = np.sort(rho[design])[::-1]
    count = int(.4*len(ranked))
    threshold = float((ranked[count-1]+ranked[count])/2)
    selected = rho >= threshold
    if selected[design].sum() != count or not np.all(selected[pad]):
        raise ValueError("no scalar threshold meets the exact design budget")
    mesh = json.loads(next(directory.glob("*.resolved.json")).read_text())["mesh"]
    centers = [[float(row[k]) for k in ("x_center", "y_center")]
               for row in read_rows(directory, "cell-centers.csv")]
    out = directory/"budget"
    out.mkdir(exist_ok=True)
    realization = realize_gmsh_active_density_to_solid(
        mesh, centers, rho[order], clamp_group="TopSupport", load_group="InnerLoad",
        profile_path=out/"profile.json", stl_path=out/"bracket.stl",
        record_path=out/"realization.json", source_run_id=f"regions-{n}-budget",
        units="m", threshold=threshold, thickness=.05)
    assert realization.attachments.added_cells == 0
    with (out/"mask.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("active_cell_index", "retained"))
        for i, (x, y) in enumerate(centers):
            value = realization.profile.mask[round(y*n-.5)][round(x*n-.5)]
            assert value == selected[order[i]]
            writer.writerow((i, int(value)))
    command = [exe, "--gmsh-elasticity-solid-reanalysis", ROOT/"cases"/mesh["file"],
               "--retained-cell-mask-csv", out/"mask.csv", "--kinematics", "plane_stress",
               "--clamp-boundary-physical-id", "1", "--load-boundary-physical-id", "2",
               "--gmsh-elastic-materials-json", json.dumps(mesh["gmsh_elastic_materials"]),
               "--young-modulus", "70000000000", "--poisson-ratio", ".25",
               "--vertical-resultant", "-200000", "--linear-solver", "SparseDirectUMFPACK"]
    result = json.loads(subprocess.check_output(command, text=True, timeout=60))
    compliance, vm = solve(selected)
    assert result["retained_cells"] == count + pad.sum()
    assert result["relative_free_residual"] < 1e-8
    assert result["relative_vertical_force_imbalance"] < 1e-8
    gap = max(abs(compliance/result["compliance"]-1),
              abs(float(vm.max())/result["maximum_sampled_von_mises_stress"]-1))
    if gap > 1e-7:
        raise ValueError("budget solid fails independent check")
    result.update(threshold=threshold, design_cells_retained=count, relative_gap=gap)
    (out/"solid.json").write_text(json.dumps(result, indent=2)+"\n")
    return result


def check(directory, exe, backend, n=40):
    model = LBracket(n)
    scale = n//40
    model.force *= 200000
    x, y = model.origins.T
    pad = (y >= 39*scale) | ((y >= 15*scale) & (x >= 38*scale))
    void = (x >= 36*scale) & (y < 4*scale)
    design = ~(pad | void)
    raw = json.loads((directory / "raw.json").read_text())["values"]
    assert len(raw) == design.sum() == 990*scale**2
    field = np.where(pad, 1., .001)
    field[design] = raw
    h = np.maximum(0., .036-cdist(model.origins, model.origins)/n)
    h /= h.sum(axis=1)[:, None]
    filtered = field.copy()
    filtered[design] = (h @ field)[design]
    indices = {tuple(origin): i for i, origin in enumerate(model.origins)}
    order = [indices[tuple(round(float(c[k])*n-.5) for k in ("x_center", "y_center"))]
             for c in read_rows(directory, "cell-centers.csv")]
    assert sorted(order) == list(range(len(field)))
    rho = np.zeros_like(field)
    mask = np.zeros_like(field, dtype=bool)
    rho[order] = [float(r["density"]) for r in read_rows(directory, "density.csv")]
    mask[order] = [int(r["retained"]) for r in read_rows(directory, "solid-mask.csv")]
    assert np.all(mask == (rho >= .5)) and np.all(rho[pad] == 1.) and np.all(rho[void] == .001)
    assert abs(rho[design].mean()-.4) < 1e-9
    volumes = json.loads(next(directory.glob("*.volumes.json")).read_text())
    for key, value in dict(design_domain=990, design_material=396, keepout=16,
                           fixed_solid=18, total_material=414, total_domain=1024).items():
        assert abs(volumes[key]-value/1600) < 1e-9
    history = read_rows(directory, "history.csv")
    assert all(abs(float(r["volume_fraction"])-.4) < 1e-9 and
               float(r["relative_solve_residual"]) < 1e-8 for r in history)
    nu = np.where(pad, .20, np.where((y < 16*scale) & ~void, .30, .25))
    young = np.where(pad, 63e9, np.where((y < 16*scale) & ~void, 77e9, 70e9))
    operators = {v: element_operators((1/n, 1/n), v) for v in np.unique(nu)}
    d = np.array([operators[v][3] for v in nu])
    ke = np.array([operators[v][4] for v in nu])

    def solve(factor, unit=False):
        modulus = (young/70e9 if unit else young) * factor
        force = model.force/200000 if unit else model.force
        matrix = coo_matrix(((modulus[:, None, None]*ke).ravel(), (model.rows, model.cols)),
                            shape=(model.size, model.size)).tocsc()
        free = np.setdiff1d(np.unique(model.dofs[factor > 0]), model.fixed)
        u = np.zeros(model.size)
        u[free] = splu(matrix[free][:, free]).solve(force[free])
        assert np.linalg.norm((matrix @ u-force)[free])/np.linalg.norm(force) < 1e-8
        strain = np.einsum("qai,ci->cqa", model.b, u[model.dofs])
        stress = np.einsum("cab,cqb->cqa", d, strain)*modulus[:, None, None]
        return float(force @ u), von_mises(stress)[0]

    density, _ = solve(1e-9+(1-1e-9)*filtered**3)
    solid, stress = solve(mask)
    peak = float(stress.max())
    native = json.loads(next(directory.glob("*.optimization.json")).read_text())
    sharp = native["solid_reanalysis"]
    errors = dict(filter=float(np.max(abs(rho-filtered))),
                  density_compliance=abs(density/native["final_compliance"]-1),
                  solid_compliance=abs(solid/sharp["compliance"]-1),
                  sampled_stress=abs(peak/sharp["maximum_sampled_von_mises_stress"]-1))
    budget = budget_replay(directory, exe, n, rho, design, pad, order, solve)
    ks_results = {}
    if (directory/"ks").exists():
        ks_dir = directory/"ks"
        ks_history = read_rows(ks_dir, "history.csv")
        assert len(ks_history) == 101
        assert all(float(r["volume_fraction"]) <= .4 + 1e-9 and
                   float(r["relative_solve_residual"]) < 1e-8 and
                   float(r["ks_von_mises_stress"]) <= 32.71891177986164+27.26575981655137e-6
                   for r in ks_history)
        assert read_rows(ks_dir, "cell-centers.csv") == read_rows(directory, "cell-centers.csv")
        ks_rho = np.zeros_like(rho)
        ks_rho[order] = [float(r["density"]) for r in read_rows(ks_dir, "density.csv")]
        assert np.all(ks_rho[pad] == 1.) and np.all(ks_rho[void] == .001)
        assert abs(ks_rho[design].mean()-float(ks_history[-1]["volume_fraction"])) < 1e-9
        c, vm = solve(.001+.999*ks_rho**3, unit=True)
        samples = vm[model.sample]
        ks = float(logsumexp(2*samples)/2)
        assert samples.max() <= ks <= 32.71891177986164+27.26575981655137e-6
        errors["ks"] = abs(ks/float(ks_history[-1]["ks_von_mises_stress"])-1)
        errors["ks_compliance"] = abs(c/float(ks_history[-1]["compliance"])-1)
        ks_results = dict(ks=ks, sampled_peak=float(samples.max()), compliance=c,
                          sampled_count=len(samples), history_rows=len(ks_history))
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        case = json.loads((CASE.parent/f"l-bracket-{n}x{n}-design-regions.json").read_text())
        case["mesh"]["file"] = os.path.relpath(CASE.parent/case["mesh"]["file"], tmp)
        case["optimization"].update(iterations=1, initial_design_file=os.path.relpath(
            directory/"raw.json", tmp))
        case["realization"]["enabled"] = False
        path = folder/"case.json"
        path.write_text(json.dumps(case))
        subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", path,
                        "--executable", exe, "--backend", backend, "--output-dir", folder],
                       check=True, timeout=60, stdout=subprocess.DEVNULL)
        restart = json.loads(next(folder.glob("*.optimization.json")).read_text())
        errors["restart"] = abs(restart["initial_compliance"]/native["final_compliance"]-1)
        gradients = derivatives(folder, exe, backend, model, pad, void, order, n)
    if not max(errors.values()) < 1e-7:
        raise ValueError(errors)
    return dict(errors=errors, directional_errors=gradients, conservative=ks_results, budget=budget,
                retained=int(mask.sum()),
                sharp_design_fraction=float(mask[design].mean()), peak_pa=peak,
                compliance=density, solid_compliance=solid)


def derivatives(folder, exe, backend, model, pad, void, order, n):
    resolved = json.loads(next(folder.glob("*.resolved.json")).read_text())
    mesh = resolved["mesh"]
    materials = [dict(m, young_modulus=m["young_modulus"]/70e9)
                 for m in mesh["gmsh_elastic_materials"]]
    command = [exe, "--gmsh-elasticity-optimize", ROOT/f"cases/meshes/l-bracket-{n}x{n}-regions.msh",
               "--clamp-boundary-physical-id", "1", "--load-boundary-physical-id", "2",
               "--backend", backend, "--linear-solver", "SparseDirectUMFPACK",
               "--vertical-resultant", "-1", "--young-modulus", "1", "--poisson-ratio", ".25",
               "--gmsh-design-roles-json", json.dumps(mesh["gmsh_design_roles"]),
               "--gmsh-elastic-materials-json", json.dumps(materials),
               "--filter-radius", ".036", "--ks-stress-upper-bound", "60",
               "--ks-stress-scale", "30", "--ks-stress-parameter", "2",
               "--initial-design-csv", folder/"probe.csv", "--initial-design-structured-order", "true",
               "--export-initial-gradients", "true", "--iterations", "0"]
    direction = np.sin(.37*np.arange(len(model.origins)))
    direction[pad | void] = 0.
    initial = np.where(pad, 1., np.where(void, .001, .4))

    def probe(delta):
        raw = initial + delta*direction
        (folder/"probe.csv").write_text("active_design_index,design_value\n" +
                                       "".join(f"{i},{v}\n" for i, v in enumerate(raw)))
        return json.loads(subprocess.check_output(command, timeout=60, text=True))

    step = 1e-5
    base, plus, minus = probe(0.), probe(step), probe(-step)
    errors = {}
    for name, key, scale in (("volume", "final_active_volume_fraction", 990/1600),
                             ("objective", "initial_compliance", 1.),
                             ("stress", "initial_ks_von_mises_stress", 1.)):
        gradient = np.asarray(base["initial_design_"+name+"_gradient"])
        assert np.all(gradient[(pad | void)[order]] == 0.)
        fd = scale*(plus[key]-minus[key])/(2*step)
        adjoint = float(direction[order] @ gradient)
        errors[name] = abs(fd-adjoint)/max(abs(fd), 1e-6)
    if not max(errors.values()) < 2e-5:
        raise ValueError(errors)
    return errors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--n", type=int, choices=(40, 80), default=40)
    args = parser.parse_args()
    print(json.dumps(check(args.directory, args.executable, args.backend, args.n), indent=2, allow_nan=False))
