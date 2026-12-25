#!/usr/bin/env python3
"""Check frozen patch responses, gradients, and invalid parent selections."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

def main(executable):
    with tempfile.TemporaryDirectory() as temporary:
        path = Path(temporary)/"request.json"

        def call(request, option, valid=True):
            path.write_text(json.dumps(request))
            result = subprocess.run([executable, option, str(path)], capture_output=True, text=True,
                                    timeout=180)
            if not valid:
                if result.returncode == 0:
                    raise ValueError("invalid selection accepted")
                return
            if result.returncode:
                raise ValueError(result.stderr)
            return json.loads(result.stdout)

        for dim in (2, 3):
            for physics in ("heat", "elasticity"):
                n = 4 if dim == 2 else 3
                count = n**dim
                mesh = dict(nx=n, ny=n, width=2. if physics == "elasticity" else 1.,
                            height=1., roles=[0]*count, filter_radius=.38)
                if dim == 3:
                    mesh.update(nz=n, depth=1.)
                material = (dict(young_modulus=1., void_modulus=.001, poisson_ratio=.3,
                                 vertical_traction=-1.) if physics == "elasticity" else
                            dict(conductivity=1., void_conductivity=.001, source=1.))
                option = f"--local-{physics}-transfer" + ("-3d" if dim == 3 else "")
                x = [.4 + .08*math.sin(i*1.7) for i in range(count)]
                request = dict(mesh, **material, design=x, policy="adaptive_patch")
                adaptive = call(request, option)
                fixed = dict(request, policy="fixed_patch", fixed_parents=adaptive["selected_parents"])
                result = call(fixed, option)
                for key in ("compliance", "volume", "gradient", "volume_gradient"):
                    a, b = adaptive[key], result[key]
                    if isinstance(a, list):
                        matches = len(a) == len(b) and all(
                            math.isclose(u, v, rel_tol=1e-10, abs_tol=1e-10) for u, v in zip(a, b))
                    else:
                        matches = math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-10)
                    if not matches:
                        raise ValueError(f"{physics} {dim}D {key} mismatch")
                direction = [math.cos(i*.9) for i in range(count)]
                eps = 1e-5
                plus = call(dict(fixed, design=[a+eps*b for a, b in zip(x, direction)]), option)["compliance"]
                minus = call(dict(fixed, design=[a-eps*b for a, b in zip(x, direction)]), option)["compliance"]
                derivative = sum(a*b for a, b in zip(result["gradient"], direction))
                if abs((plus-minus)/(2*eps)-derivative) > 2e-5*max(1., abs(derivative)):
                    raise ValueError(f"{physics} {dim}D fixed gradient mismatch")
                for invalid in ([], [count], [0, 0], [-1]):
                    call(dict(fixed, fixed_parents=invalid), option, valid=False)


if __name__ == "__main__":
    main(sys.argv[1])
