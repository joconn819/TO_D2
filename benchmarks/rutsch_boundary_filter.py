"""Load/support-aware exterior padding hypothesis for the L-bracket filter."""
import numpy as np


def segment_distance(points, a, b):
    a, b = np.asarray(a), np.asarray(b)
    t = np.clip(((points-a) @ (b-a))/((b-a) @ (b-a)), 0., 1.)
    return np.linalg.norm(points-(a+t[:, None]*(b-a)), axis=1)


def boundary_solid_offset(pilot, n):
    origins = np.asarray(pilot.model.origins, dtype=int)
    active = set(map(tuple, origins))
    radius = .015
    reach = int(np.ceil(radius*n))
    offset = np.zeros(pilot.ns)
    stencil = [(i, j, max(0., radius-np.hypot(i/n, j/n)))
               for i in range(-reach, reach+1) for j in range(-reach, reach+1)]
    total = sum(w for _, _, w in stencil)
    for i, j, weight in stencil:
        if not weight:
            continue
        neighbors = origins + (i, j)
        exterior = np.fromiter((tuple(p) not in active for p in neighbors),
                               dtype=bool, count=len(neighbors))
        points = (neighbors+.5)/n
        solid = ((segment_distance(points, (0., 1.), (.4, 1.)) <= radius) |
                 (segment_distance(points, (.95, .4), (1., .4)) <= radius))
        offset += (weight/total)*(exterior & solid)
    return offset
