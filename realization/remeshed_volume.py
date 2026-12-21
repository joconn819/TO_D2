"""Independent tetrahedral heat and elasticity reanalysis of voxel STL solids."""
import argparse
import json
import math
from pathlib import Path

from extrude import read_ascii_stl, validate_closed_surface


def tetra_mesh(stl, record, max_volume, *, preserve_facets=False):
    import numpy as np
    import tetgen
    if not math.isfinite(max_volume) or max_volume <= 0:
        raise ValueError("maximum tetrahedron volume must be positive")
    if Path(stl).stat().st_size > 64*1024**2:
        raise ValueError("STL exceeds 64 MiB")
    surface = read_ascii_stl(stl)
    expected = float(record["geometry"]["enclosed_volume"])
    if not math.isclose(validate_closed_surface(surface), expected, rel_tol=1e-8):
        raise ValueError("STL volume differs from realization record")
    if expected/max_volume > 60000:
        raise ValueError("requested mesh exceeds 60000 tetrahedron estimate")
    generator = tetgen.TetGen(np.asarray(surface.vertices), np.asarray(surface.triangles, dtype=np.int32))
    points, cells, *_ = generator.tetrahedralize(
        plc=True, quality=True, fixedvolume=True, maxvolume=max_volume,
        nomergefacet=True, nobisect=preserve_facets,
        steinerleft=7000 if preserve_facets else 60000, quiet=True)
    if len(cells) > 100000:
        raise ValueError("generated mesh exceeds 100000 tetrahedra")
    coordinates = points[cells]
    volume = np.abs(np.linalg.det(coordinates[:, 1:]-coordinates[:, :1])).sum()/6
    if not math.isclose(volume, expected, rel_tol=1e-8):
        raise ValueError("tetrahedral volume differs from realization")
    return points, cells, np.asarray(generator.trifaces, dtype=int), float(volume)


def attachment_faces(points, faces, record, kind, name=None):
    import numpy as np
    matches = [a for a in record["attachments"] if a["kind"] == kind and
               (name is None or a["name"] == name)]
    if len(matches) != 1:
        raise ValueError(f"select exactly one {kind} attachment")
    attachment = matches[0]
    origin, spacing = record["mesh"]["origin"], record["mesh"]["spacing"]
    face_name = attachment["face"]
    if face_name not in {axis + side for axis in "xyz" for side in ("_min", "_max")}:
        raise ValueError("unknown attachment face")
    axis = "xyz".index(face_name[0])
    other = [d for d in range(3) if d != axis]
    counts = [round(length/h) for length, h in zip(record["mesh"]["physical_dimensions"], spacing)]
    cells = attachment["cells"]
    if not cells or any(len(c) != 3 or any(type(v) is not int or not 0 <= v < counts[d]
                                           for d, v in enumerate(c)) for c in cells):
        raise ValueError("invalid attachment cell")
    planes = {c[axis] + int(face_name.endswith("_max")) for c in cells}
    if len(planes) != 1:
        raise ValueError("attachment cells must select one plane")
    plane = origin[axis] + planes.pop() * spacing[axis]
    selected_cells = {tuple(c[d] for d in other) for c in cells}
    if len(selected_cells) != len(cells):
        raise ValueError("duplicate attachment cell")
    chosen = []
    areas = dict.fromkeys(selected_cells, 0.)
    tol = min(spacing)*1e-7
    for face in faces:
        xyz = points[face]
        if not np.all(abs(xyz[:, axis]-plane) <= tol):
            continue
        center = xyz.mean(axis=0)
        cell = tuple(math.floor((center[d]-origin[d])/spacing[d]) for d in other)
        if cell in areas:
            # TetGen retains the voxel face seams with nomergefacet.
            for d, index in zip(other, cell):
                low = origin[d]+index*spacing[d]
                if xyz[:, d].min() < low-tol or xyz[:, d].max() > low+spacing[d]+tol:
                    raise ValueError("boundary facet crosses an attachment cell edge")
            chosen.append(face)
            areas[cell] += float(np.linalg.norm(np.cross(xyz[1]-xyz[0], xyz[2]-xyz[0]))/2)
    expected = math.prod(spacing[d] for d in other)
    if not all(math.isclose(area, expected, rel_tol=1e-7, abs_tol=tol**2)
               for area in areas.values()):
        raise ValueError(f"{kind} boundary area differs from attachment")
    area = math.fsum(areas.values())
    return chosen, area


def rectangular_patch(points, faces, mesh, tag, *, fitted=False):
    """Integrate P1 traces over a rectangular box patch, including cut faces."""
    import numpy as np
    face = tag["face"]
    if face not in {a+s for a in "xyz" for s in ("_min", "_max")}:
        raise ValueError("invalid rectangular patch face")
    axis = "xyz".index(face[0])
    origin, extent = mesh["origin"], mesh["physical_dimensions"]
    plane = origin[axis] + (extent[axis] if face.endswith("_max") else 0.)
    axes = [i for i in range(3) if i != axis]
    bounds = []
    for i in axes:
        lo, hi = tag["ranges"]["xyz"[i]]
        if not 0 <= lo < hi <= 1:
            raise ValueError("invalid rectangular patch bounds")
        bounds.append((origin[i]+lo*extent[i], origin[i]+hi*extent[i]))
    target = math.prod(hi-lo for lo, hi in bounds)
    tolerance = max(extent)*1e-10
    weights = np.zeros(len(points))
    coplanar = np.all(np.abs(points[faces, axis]-plane) <= tolerance, axis=1)
    for nodes in faces[coplanar]:
        uv = points[nodes][:, axes]
        # Interpolate the three original basis functions at every clip vertex.
        polygon = list(np.column_stack((uv, np.eye(3))))
        for d, interval in enumerate(bounds):
            for cut, sign in zip(interval, (1, -1)):
                clipped = []
                for a, b in zip(polygon, polygon[1:]+polygon[:1]):
                    keep = sign*(a[d]-cut) >= 0
                    if keep:
                        clipped.append(a)
                    if keep != (sign*(b[d]-cut) >= 0):
                        clipped.append(a + (cut-a[d])/(b[d]-a[d])*(b-a))
                polygon = clipped
        for i in range(1, len(polygon)-1):
            sub = np.array([polygon[0], polygon[i], polygon[i+1]])
            area = abs(np.linalg.det(sub[1:, :2]-sub[0, :2]))/2
            if area <= tolerance**2:
                continue
            if fitted and any(uv[:, d].min() < lo-tolerance or uv[:, d].max() > hi+tolerance
                              for d, (lo, hi) in enumerate(bounds)):
                raise ValueError("Dirichlet patch must be fitted to boundary facets")
            weights[nodes] += area*sub[:, 2:].mean(axis=0)
    if not math.isclose(float(weights.sum()), target, rel_tol=1e-8):
        raise ValueError("incomplete rectangular patch area")
    centroid = np.array([(lo+hi)/2 for lo, hi in bounds])
    if not np.allclose(weights @ points[:, axes]/target, centroid, atol=tolerance, rtol=1e-9):
        raise ValueError("incorrect rectangular patch centroid")
    return weights, target


def reanalyze(stl, record, max_volume, physics, *, conductivity=1., source=1.,
              young=1., poisson=.3, force=-.04, preserve_facets=False):
    import numpy as np
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import cg
    if physics not in ("heat", "elasticity"):
        raise ValueError("unsupported physics")
    has_flux = physics == "heat" and "physical_patches" in record
    if not (all(math.isfinite(v) and v > 0 for v in (conductivity, young)) and
            math.isfinite(source) and (source > 0 or (source == 0 and has_flux)) and
            math.isfinite(poisson) and -1 < poisson < .5 and math.isfinite(force) and force != 0):
        raise ValueError("invalid material or load")
    xy, cells, faces, volume = tetra_mesh(stl, record, max_volume, preserve_facets=preserve_facets)
    components = 1 if physics == "heat" else 3
    ndof = components*len(xy)
    rhs = np.zeros(ndof)
    rows, cols, values = [], [], []
    if physics == "heat":
        if has_flux:
            patches = record["physical_patches"]
            flux = patches["source"]["inward_flux"]
            if not math.isfinite(flux) or flux <= 0:
                raise ValueError("inward heat flux must be positive")
            support, sink_area = rectangular_patch(
                xy, faces, record["mesh"], patches["sink"], fitted=True)
            weights, source_area = rectangular_patch(xy, faces, record["mesh"], patches["source"])
            if np.any((support > 0) & (weights > 0)):
                raise ValueError("heat source and sink must have disjoint nodal support")
            attachments = [np.flatnonzero(support > 0)]
            rhs[:] = flux*weights
        else:
            attachments, sink_area = attachment_faces(xy, faces, record, "sink")
    else:
        if "physical_patches" in record:
            patches = record["physical_patches"]
            support, support_area = rectangular_patch(
                xy, faces, record["mesh"], patches["support"], fitted=True)
            weights, load_area = rectangular_patch(xy, faces, record["mesh"], patches["load"])
            attachments = [np.flatnonzero(support > 0)]
            rhs[1::3] = force*weights/load_area
        else:
            attachments, support_area = attachment_faces(xy, faces, record, "support")
            loaded, load_area = attachment_faces(xy, faces, record, "load")
            for face in loaded:
                a, b, c = xy[face]
                area = np.linalg.norm(np.cross(b-a, c-a))/2
                rhs[3*face+1] += force*area/(3*load_area)
        mu = young/(2*(1+poisson))
        lam = young*poisson/((1+poisson)*(1-2*poisson))
        d = np.zeros((6, 6))
        d[:3, :3] = lam
        d[np.arange(3), np.arange(3)] += 2*mu
        d[3:, 3:] = mu*np.eye(3)
    min_volume, largest_volume = math.inf, 0.
    for nodes in cells:
        basis = np.column_stack((np.ones(4), xy[nodes]))
        vol = abs(np.linalg.det(basis))/6
        min_volume = min(vol, min_volume)
        largest_volume = max(vol, largest_volume)
        grad = np.linalg.inv(basis)[1:, :].T
        if physics == "heat":
            dofs = nodes
            local = conductivity*vol*(grad @ grad.T)
            rhs[nodes] += source*vol/4
        else:
            dofs = np.array([3*n+i for n in nodes for i in range(3)])
            b = np.zeros((6, 12))
            for j, (gx, gy, gz) in enumerate(grad):
                k = 3*j
                b[:, k:k+3] = ((gx, 0, 0), (0, gy, 0), (0, 0, gz),
                                (gy, gx, 0), (0, gz, gy), (gz, 0, gx))
            local = vol*(b.T @ d @ b)
        rows.extend(np.repeat(dofs, len(dofs)))
        cols.extend(np.tile(dofs, len(dofs)))
        values.extend(local.ravel())
    matrix = coo_matrix((values, (rows, cols)), shape=(ndof, ndof)).tocsr()
    fixed = np.zeros(ndof, dtype=bool)
    for face in attachments:
        for node in face:
            fixed[components*node:components*(node+1)] = True
    free = ~fixed
    reduced = matrix[free][:, free]
    invdiag = 1/reduced.diagonal()
    solution = np.zeros(ndof)
    solution[free], info = cg(reduced, rhs[free], M=diags(invdiag), rtol=1e-10,
                              atol=0., maxiter=20000)
    if info or not np.isfinite(solution).all():
        raise ValueError(f"CG failed with status {info}")
    residual = matrix @ solution-rhs
    report = dict(nodes=len(xy), tetrahedra=len(cells), volume=volume,
                  max_tetrahedron_volume=max_volume, compliance=float(rhs @ solution),
                  relative_free_residual=float(np.linalg.norm(residual[free]) /
                                               max(np.linalg.norm(rhs[free]), 1e-30)))
    if preserve_facets:
        report.update(preserve_facets=True, measured_min_volume=min_volume,
                      measured_max_volume=largest_volume)
    if physics == "heat":
        generated = float(rhs.sum())
        sink = float(-residual[fixed].sum())
        if has_flux:
            report.update(source_area=source_area, surface_heat=source_area*flux,
                          body_heat=volume*source, sink_area=sink_area,
                          source_name=patches["source"]["name"], sink_name=patches["sink"]["name"])
        report.update(generated_heat=generated, sink_heat_rate=sink,
                      relative_heat_imbalance=abs(sink-generated)/generated)
    else:
        reaction = float(residual[1::3][fixed[1::3]].sum())
        peak_stress = 0.
        stresses = []
        for nodes in cells:
            basis = np.column_stack((np.ones(4), xy[nodes]))
            grad = np.linalg.inv(basis)[1:, :].T
            strain = np.zeros(6)
            for node, (gx, gy, gz) in zip(nodes, grad):
                ux, uy, uz = solution[3*node:3*node+3]
                strain += (gx*ux, gy*uy, gz*uz, gy*ux+gx*uy,
                           gz*uy+gy*uz, gz*ux+gx*uz)
            sx, sy, sz, txy, tyz, txz = d @ strain
            von_mises = math.sqrt(max(0., .5*((sx-sy)**2+(sy-sz)**2+(sz-sx)**2) +
                                      3*(txy*txy+tyz*tyz+txz*txz)))
            cell_volume = abs(np.linalg.det(basis))/6
            stresses.append((von_mises, cell_volume))
            peak_stress = max(peak_stress, von_mises)
        def stress_norm(power):
            return (peak_stress*(sum(v*(s/peak_stress)**power for s, v in stresses)/volume)**(1/power)
                    if peak_stress else 0.)
        external = (rhs + np.where(fixed, residual, 0.)).reshape(-1, 3)
        report.update(support_area=support_area, load_area=load_area,
                      force_imbalance=float(np.linalg.norm(external.sum(axis=0))),
                      moment_imbalance=float(np.linalg.norm(np.cross(xy, external).sum(axis=0))),
                      maximum_element_von_mises=peak_stress,
                      volume_weighted_von_mises_rms=stress_norm(2),
                      volume_weighted_von_mises_p4=stress_norm(4),
                      applied_moment=np.cross(xy, rhs.reshape(-1, 3)).sum(axis=0).tolist(),
                      applied_vertical_force=float(rhs[1::3].sum()),
                      vertical_support_reaction=reaction,
                      relative_vertical_force_imbalance=abs(reaction+force)/abs(force),
                      maximum_displacement=float(np.linalg.norm(solution.reshape(-1, 3), axis=1).max()))
    return report, (xy, cells, solution.reshape(-1, components))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("stl", "record", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--physics", choices=("heat", "elasticity"), required=True)
    p.add_argument("--max-volume", type=float, required=True)
    p.add_argument("--levels", type=int, default=2)
    p.add_argument("--conductivity", type=float, default=1.)
    p.add_argument("--source", type=float, default=1.)
    p.add_argument("--young", type=float, default=1.)
    p.add_argument("--poisson", type=float, default=.3)
    p.add_argument("--force", type=float, default=-.04)
    p.add_argument("--reference", type=Path)
    a = p.parse_args()
    if not 1 <= a.levels <= 3:
        p.error("levels must be between 1 and 3")
    a.output.mkdir(parents=True, exist_ok=False)
    import numpy as np
    record = json.loads(a.record.read_text())
    reports = []
    for level in range(a.levels):
        result, (points, cells, state) = reanalyze(
            a.stl, record, a.max_volume/4**level, a.physics,
            conductivity=a.conductivity, source=a.source, young=a.young,
            poisson=a.poisson, force=a.force)
        np.savez_compressed(a.output / f"mesh-{level}.npz", points=points, cells=cells, state=state)
        reports.append(result)
    (a.output / "report.json").write_text(json.dumps(reports, indent=2)+"\n")
    if a.reference:
        ref = json.loads(a.reference.read_text())
        value = ref["thermal_compliance" if a.physics == "heat" else "compliance"]
        (a.output / "comparison.json").write_text(json.dumps(dict(
            grid_solid_compliance=value,
            relative_gaps=[abs(r["compliance"]-value)/abs(value) for r in reports]), indent=2)+"\n")
    print(json.dumps(reports, indent=2))


if __name__ == "__main__":
    main()
