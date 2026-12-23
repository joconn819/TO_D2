"""Exercise the compiled Serial response stream and audit all classical pilots."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

from check_trust_region_pilot import ROOT, check


def verify_stream(executable):
    command = [executable, "--classical-nand-pilot", "heat", "--nx"]
    valid = " ".join(["0.4"] * 32)
    for nx, line in [(12, valid), (8, ".4"), (8, valid+" 1"),
                     (8, valid.replace("0.4", "nan", 1)),
                     (8, valid.replace("0.4", "0", 1)),
                     (8, valid.replace("0.4", "1.01", 1))]:
        result = subprocess.run(command+[str(nx)], input=line+"\n", text=True,
                                capture_output=True, timeout=30)
        assert result.returncode and not result.stdout
    lines = subprocess.run(command+["8"], input=(valid+"\n")*2, text=True,
                           capture_output=True, check=True, timeout=30).stdout.splitlines()
    assert len(lines) == 2 and lines[0] == lines[1] and len(lines[0].split()) == 33


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve()
    verify_stream(executable)
    args.directory.mkdir(parents=True, exist_ok=True)
    summary = {}
    for physics in ("heat", "elasticity"):
        for method in ("slsqp", "trust-constr"):
            template = ROOT / f"cases/{physics}-{method}-pilot.json"
            for nx in (8, 16):
                name = f"{physics}-{method}-{nx}"
                case = json.loads(template.read_text())
                case.update(name=name, mesh=dict(nx=nx, ny=nx//2))
                path = args.directory / (name+".json")
                path.write_text(json.dumps(case, indent=2)+"\n")
                subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", path,
                                "--executable", executable, "--output-dir", args.directory],
                               check=True, timeout=180)
                row = json.loads((args.directory / (name+".optimization.json")).read_text())
                assert row["state_solver"] == "topd2_serial"
                assert len(row["native_check_errors"]) == 3
                summary[name] = dict(check(args.directory/name), iterations=row["iterations"],
                                     compliance=row["final_compliance"],
                                     max_check_error=max(row["native_check_errors"]))
    (args.directory/"comparison.json").write_text(json.dumps(summary, indent=2)+"\n")


if __name__ == "__main__":
    main()
