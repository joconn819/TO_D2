"""Independent plane-stress P1 analysis of a tagged realized planar solid."""
import argparse
import json
import math
from pathlib import Path
import sys

from planar_meshing import triangulate_profile


def remesh_elasticity(profile, record, gmsh_file, max_area, *, young=1., poisson=.25,
                      force=-1., support="TopSupport", load="InnerLoad",
                      stress_region=None, ks_parameter=2.):
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    from gmsh_mesh import _read_gmsh_mesh
    if not (math.isfinite(young) and young > 0 and math.isfinite(poisson) and
            -1 < poisson < .5 and math.isfinite(force) and force != 0):
        raise ValueError("invalid material or force")
    _, _, names, nodes, records = _read_gmsh_mesh(gmsh_file)
    groups = {}
    for element in records:
        if element.element_type == 1:
            name = names.get((1, element.physical_tag))
            if name in (support, load):
                groups.setdefault(name, []).append([nodes[i][:2] for i in element.node_tags])
    if support == load or not groups.get(support) or not groups.get(load):
        raise ValueError("distinct named support and load segments are required")
    xy, triangles, edges = triangulate_profile(profile, max_area, float(record["geometry"]["area"]))
    scale = max(float(np.ptp(xy, axis=0).max()), 1e-12)
    tol = scale*1e-8

    def on_segment(p, a, b):
        a, b = np.asarray(a), np.asarray(b)
        d = b-a
        length = np.linalg.norm(d)
        if length == 0:
            return False
        t = np.dot(p-a, d)/length**2
        return -tol/length <= t <= 1+tol/length and np.linalg.norm(p-(a+t*d)) <= tol

    tagged = {support: [], load: []}
    for edge in edges:
        for name in tagged:
            if any(all(on_segment(xy[i], a, b) for i in edge) for a, b in groups[name]):
                tagged[name].append(edge)
    for name in tagged:
        measured = sum(float(np.linalg.norm(xy[a]-xy[b])) for a, b in tagged[name])
        expected = sum(math.dist(a, b) for a, b in groups[name])
        if not math.isclose(measured, expected, rel_tol=1e-7, abs_tol=tol):
            raise ValueError(f"realized boundary does not preserve {name}")
    load_length = sum(float(np.linalg.norm(xy[a]-xy[b])) for a, b in tagged[load])
    d = young/(1-poisson**2) * np.array([[1, poisson, 0], [poisson, 1, 0],
                                         [0, 0, (1-poisson)/2]])
    rows, cols, values = [], [], []
    rhs = np.zeros(2*len(xy))
    area = 0.
    strain_matrices = []
    for nodes in triangles:
        basis = np.column_stack((np.ones(3), xy[nodes]))
        cell_area = abs(np.linalg.det(basis))/2
        if cell_area <= 0:
            raise ValueError("degenerate triangle")
        gradients = np.linalg.inv(basis)[1:, :].T
        b = np.zeros((3, 6))
        b[0, 0::2] = gradients[:, 0]
        b[1, 1::2] = gradients[:, 1]
        b[2, 0::2] = gradients[:, 1]
        b[2, 1::2] = gradients[:, 0]
        dofs = np.array([2*n+c for n in nodes for c in range(2)])
        local = cell_area*(b.T @ d @ b)
        rows.extend(np.repeat(dofs, 6))
        cols.extend(np.tile(dofs, 6))
        values.extend(local.ravel())
        strain_matrices.append((dofs, b, cell_area))
        area += cell_area
    if not math.isclose(area, float(record["geometry"]["area"]), rel_tol=1e-8, abs_tol=1e-12):
        raise ValueError("triangulated area differs from realized profile")
    for a, b in tagged[load]:
        length = float(np.linalg.norm(xy[a]-xy[b]))
        rhs[2*a+1] += force*length/(2*load_length)
        rhs[2*b+1] += force*length/(2*load_length)
    # A correct resultant alone does not guarantee the patch is in place.
    expected_moment = force * sum(math.dist(a, b)*(a[0]+b[0])/2
                                  for a, b in groups[load]) / load_length
    applied_moment = float(xy[:, 0] @ rhs[1::2])
    if abs(applied_moment-expected_moment) > 1e-8*scale*abs(force):
        raise ValueError("load moment mismatch")
    matrix = coo_matrix((values, (rows, cols)), shape=(len(rhs), len(rhs))).tocsr()
    fixed = np.zeros(len(rhs), dtype=bool)
    for edge in tagged[support]:
        for node in edge:
            fixed[2*node:2*node+2] = True
    free = ~fixed
    displacement = np.zeros(len(rhs))
    displacement[free] = spsolve(matrix[free][:, free], rhs[free])
    if not np.isfinite(displacement).all():
        raise ValueError("nonfinite displacement")
    residual = matrix @ displacement-rhs
    reaction = float(residual[1::2][fixed[1::2]].sum())
    reactions = np.where(fixed, residual, 0.).reshape(-1, 2)
    moment = float(xy[:, 0] @ reactions[:, 1] - xy[:, 1] @ reactions[:, 0])
    stresses = []
    for dofs, b, cell_area in strain_matrices:
        sx, sy, t = d @ (b @ displacement[dofs])
        stresses.append((math.sqrt(max(0., sx*sx-sx*sy+sy*sy+3*t*t)), cell_area))
    peak = max(s for s, _ in stresses)
    def stress_norm(power):
        return peak*(sum(a*(s/peak)**power for s, a in stresses)/area)**(1/power) if peak else 0.
    report = dict(nodes=len(xy), triangles=len(triangles), area=area,
                  max_triangle_area=max_area, compliance=float(rhs @ displacement),
                  applied_vertical_force=float(rhs[1::2].sum()), vertical_support_reaction=reaction,
                  relative_free_residual=float(np.linalg.norm(residual[free]) /
                                               max(np.linalg.norm(rhs[free]), 1e-30)),
                  relative_vertical_force_imbalance=abs(reaction+force)/abs(force),
                  relative_horizontal_force_imbalance=abs(float(reactions[:, 0].sum()))/abs(force),
                  applied_moment=applied_moment, support_moment=moment,
                  relative_moment_imbalance=abs(applied_moment+moment)/(scale*abs(force)),
                  maximum_displacement=float(np.linalg.norm(displacement.reshape(-1, 2), axis=1).max()),
                  maximum_element_von_mises=peak,
                  volume_weighted_von_mises_rms=stress_norm(2),
                  volume_weighted_von_mises_p4=stress_norm(4))
    if stress_region is not None:
        if not math.isfinite(ks_parameter) or ks_parameter <= 0:
            raise ValueError("KS parameter must be positive and finite")
        # P1 stress is constant on a triangle. Classify its area by centroid.
        centers = xy[triangles].mean(axis=1)
        keep = np.asarray(stress_region(centers[:, 0], centers[:, 1]))
        if keep.dtype != bool or keep.shape != (len(triangles),) or not keep.any():
            raise ValueError("invalid or empty stress region")
        vm, weights = np.asarray(stresses)[keep].T
        extreme = float(vm.max())
        normalized = np.average(np.exp(ks_parameter*(vm-extreme)), weights=weights)
        report["regional_response"] = dict(
            value=extreme+math.log(normalized)/ks_parameter,
            sampled_extreme=extreme, sample_count=int(keep.sum()),
            sampled_area=float(weights.sum()), ks_parameter=ks_parameter,
            aggregation="volume_normalized_log_mean_exp")
    return report, (xy, triangles, displacement.reshape(-1, 2))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("profile", "record", "gmsh", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--max-area", required=True, type=float)
    p.add_argument("--levels", default=3, type=int)
    p.add_argument("--young", default=1., type=float)
    p.add_argument("--poisson", default=.25, type=float)
    p.add_argument("--force", default=-1., type=float)
    p.add_argument("--support", default="TopSupport")
    p.add_argument("--load", default="InnerLoad")
    p.add_argument("--reference", type=Path)
    a = p.parse_args()
    if not 1 <= a.levels <= 4:
        p.error("levels must be between 1 and 4")
    a.output.mkdir(parents=True, exist_ok=False)
    import numpy as np
    profile, record = json.loads(a.profile.read_text()), json.loads(a.record.read_text())
    reports = []
    for level in range(a.levels):
        report, (xy, triangles, displacement) = remesh_elasticity(
            profile, record, a.gmsh, a.max_area/4**level, young=a.young,
            poisson=a.poisson, force=a.force, support=a.support, load=a.load)
        np.savez_compressed(a.output / f"mesh-{level}.npz", points=xy, triangles=triangles,
                            displacement=displacement)
        reports.append(report)
    (a.output / "report.json").write_text(json.dumps(reports, indent=2)+"\n")
    if a.reference:
        ref = json.loads(a.reference.read_text())["compliance"]
        comparison = dict(grid_solid_compliance=ref,
                          relative_gaps=[abs(r["compliance"]-ref)/abs(ref) for r in reports])
        (a.output / "comparison.json").write_text(json.dumps(comparison, indent=2)+"\n")
    print(json.dumps(reports, indent=2))


if __name__ == "__main__":
    main()
