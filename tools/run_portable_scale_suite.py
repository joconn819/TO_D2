#!/usr/bin/env python3
"""Run matched portable scale pilots and eligible 20-update repeats in order."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--serial-dir", required=True, type=Path)
    parser.add_argument("--cuda-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--stack", choices=("default", "high-cost"), default="default")
    parser.add_argument("--export-fields", action="store_true")
    parser.add_argument("--case", action="append", choices=("heat-2d", "heat-3d", "elasticity-2d", "elasticity-3d"),
                        help="Run only these cases; repeat to select several")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    here = Path(__file__).resolve().parent
    status = []
    for physics in ("heat", "elasticity"):
        for dim in (2, 3):
            if args.case and f"{physics}-{dim}d" not in args.case:
                continue
            base = args.output/f"{physics}-{dim}d"
            pilots = {}
            for backend, directory in (("serial", args.serial_dir), ("cuda", args.cuda_dir)):
                out = Path(f"{base}-{backend}-pilot")
                cmd = [sys.executable, str(here/"run_portable_scale.py"),
                       "--executable", str(directory/f"portable_{physics}_q1"),
                       "--physics", physics, "--backend", backend, "--dimension", str(dim),
                       "--updates", "1", "--stack", args.stack, "--output", str(out)]
                if args.export_fields:
                    cmd.append("--export-fields")
                print(f"Starting {out}", flush=True)
                result = subprocess.run(cmd, stdout=subprocess.DEVNULL)
                pilots[backend] = out
                status.append(dict(run=str(out), return_code=result.returncode))
            eligible = all((p/"execution.json").exists() and
                (r := json.loads((p/"execution.json").read_text()))["accepted"] and
                r["elapsed_seconds"]*20 <= 3600 for p in pilots.values())
            if eligible:
                comparison = subprocess.run([sys.executable, str(here/"compare_portable_scale.py"),
                    str(pilots["serial"]), str(pilots["cuda"]),
                    "--output", f"{base}-pilot-parity.json"], stdout=subprocess.DEVNULL)
                eligible = comparison.returncode == 0
            if not eligible:
                status.append(dict(physics=physics, dimension=dim, full="skipped",
                                   reason="pilot failed, mismatched, or projected beyond budget"))
            else:
                full = {}
                for backend, directory in (("serial", args.serial_dir), ("cuda", args.cuda_dir)):
                    out = Path(f"{base}-{backend}-20")
                    cmd = [sys.executable, str(here/"run_portable_scale.py"),
                           "--executable", str(directory/f"portable_{physics}_q1"),
                           "--physics", physics, "--backend", backend, "--dimension", str(dim),
                           "--updates", "20", "--stack", args.stack,
                           "--pilot", str(pilots[backend]/"execution.json"),
                           "--output", str(out)]
                    if args.export_fields:
                        cmd.append("--export-fields")
                    print(f"Starting {out}", flush=True)
                    result = subprocess.run(cmd, stdout=subprocess.DEVNULL)
                    full[backend] = out
                    status.append(dict(run=str(out), return_code=result.returncode))
                if len(full) == 2 and all(json.loads((p/"execution.json").read_text())["accepted"]
                                          for p in full.values()):
                    result = subprocess.run([sys.executable, str(here/"compare_portable_scale.py"),
                        str(full["serial"]), str(full["cuda"]),
                        "--output", f"{base}-20-parity.json"], stdout=subprocess.DEVNULL)
                    status.append(dict(physics=physics, dimension=dim, parity_return_code=result.returncode))
            (args.output/"suite-status.json").write_text(json.dumps(status, indent=2)+"\n")


if __name__ == "__main__":
    main()
