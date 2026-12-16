#!/usr/bin/env python3
"""Compare a bridge's uniform initial field with the native Q1 solver."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from bridge_topology_reference import run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    args = parser.parse_args()
    case = json.loads(args.case.read_text())
    mesh = case["mesh"]
    dim = 3 if "nz" in mesh else 2
    counts = np.array([mesh[k] for k in (("nx", "ny", "nz") if dim == 3 else ("nx", "ny"))])
    request = dict(mesh, **case["material"], vertical_traction=case["load"]["vertical_traction"],
                   bridge_support=True, policy="coarse",
                   filter_radius=case["optimization"]["filter_radius"],
                   design=[.3]*mesh["roles"].count(0))
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
        json.dump(request, stream)
        stream.flush()
        option = "--local-elasticity-transfer" + ("-3d" if dim == 3 else "")
        native = json.loads(subprocess.check_output(
            [str(args.executable.resolve()), option, stream.name], text=True))
    direction = np.array(native["gradient"])
    direction /= np.max(abs(direction))
    values = []
    h = 1e-6
    for sign in (1, -1):
        request["design"] = (.3 + sign*h*direction).tolist()
        with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
            json.dump(request, stream)
            stream.flush()
            values.append(json.loads(subprocess.check_output(
                [str(args.executable.resolve()), option, stream.name], text=True))["compliance"])
    fd = (values[0]-values[1])/(2*h)
    gradient_error = abs(fd-np.array(native["gradient"]) @ direction)/max(abs(fd), 1e-12)
    reference = run(dim, counts, 1)["history"][0]["compliance"]
    error = abs(native["compliance"]-reference)/reference
    if error > 1e-8 or gradient_error > 1e-5 or native["free_residual"] > 1e-8:
        raise ValueError(f"native bridge comparison failed: {error}")
    print(json.dumps(dict(dimension=dim, native_compliance=native["compliance"],
                          reference_compliance=reference, relative_error=error,
                          gradient_relative_error=gradient_error,
                          native_residual=native["free_residual"]), indent=2))


if __name__ == "__main__":
    main()
