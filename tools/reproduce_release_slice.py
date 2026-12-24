#!/usr/bin/env python3
"""Run a bounded release reproduction slice from a clean source checkout."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import resource
import shutil
import signal
import subprocess
import sys
import time


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_identity(executable):
    """Collect the available build and runtime dependency information."""
    executable = executable.resolve()
    result = {"platform": platform.platform(), "python": platform.python_version()}
    for directory in (executable.parent, executable.parent.parent):
        cache = directory / "CMakeCache.txt"
        if cache.is_file():
            keys = {"CMAKE_BUILD_TYPE", "CMAKE_CXX_COMPILER", "DEAL_II_DIR",
                    "Kokkos_DIR", "CUDAToolkit_ROOT"}
            values = {}
            for line in cache.read_text().splitlines():
                match = re.match(r"([^:#=]+):[^=]+=(.*)", line)
                if match and match[1] in keys:
                    values[match[1]] = match[2]
            result.update(cmake_cache_sha256=sha(cache), cmake=values)
            compiler = values.get("CMAKE_CXX_COMPILER")
            if compiler:
                try:
                    result["compiler_version"] = subprocess.check_output(
                        [compiler, "--version"], text=True, stderr=subprocess.STDOUT
                    ).splitlines()[0]
                except (OSError, subprocess.CalledProcessError):
                    result["compiler_version"] = "unavailable"
            break
    try:
        libraries = subprocess.check_output(["ldd", str(executable)], text=True,
                                            stderr=subprocess.STDOUT)
        result["runtime_libraries"] = re.sub(r" \(0x[0-9a-fA-F]+\)", "", libraries).splitlines()
        paths = set(re.findall(r"(?:=>\s*|^\s*)(/[^\s]+)", libraries, re.MULTILINE))
        result["runtime_library_sha256"] = {
            path: sha(Path(path)) for path in sorted(paths) if Path(path).is_file()}
    except (OSError, subprocess.CalledProcessError):
        result["runtime_libraries"] = None
    packages = {}
    for name in ("numpy", "scipy", "gmsh", "tetgen"):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            pass
    result["python_packages"] = packages
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--executable", type=Path, required=True)
    p.add_argument("--implicit-executable", type=Path)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--large", action="store_true", help="include the two 3D large runs")
    args = p.parse_args()
    source, exe, output = args.source.resolve(), args.executable.resolve(), args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=source, text=True).strip()
    dirty = subprocess.check_output(["git", "status", "--porcelain"], cwd=source, text=True).strip()
    if dirty:
        raise SystemExit("source checkout must be clean")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")

    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (4*1024**3, 4*1024**3))

    cases = [
        ("mvp", "cases/mvp-cantilever-solid.json"),
        ("heat", "cases/heat-two-sinks-2d-refined.json"),
        ("elasticity", "cases/prismatic-cantilever-3d-12.json"),
        ("sand", "cases/sand-sqp-heat-mean-temperature-constraint-2d.json"),
    ]
    commands = [(name, [sys.executable, str(source/"tools/topd2.py"), "run",
                        str(source/case), "--executable", str(exe),
                        "--output-dir", str(output/name)] +
                        ([] if name == "mvp" else ["--no-realization"]))
                for name, case in cases]
    if args.implicit_executable:
        commands.append(("implicit", [str(args.implicit_executable.resolve()),
                                      str(output/"implicit")]))
    figure_inputs = output/"figure-manifests"
    figure_inputs.mkdir(exist_ok=True)
    for manifest in (source/"docs/assets/data/mbb-hp-convergence").rglob("manifest.json"):
        shutil.copyfile(manifest, figure_inputs/(manifest.parent.name+".json"))
    commands.append(("figure", [sys.executable, str(source/"tools/render_mbb_hp_convergence.py"),
        "--manifest-dir", str(figure_inputs),
        "--output", str(output/"figure.svg")]))
    if args.large:
        for name, case in [
            ("large-default", "cases/c3-convergence-extended/c3-convergence-extended-elasticity-3d-default.json"),
            ("large-high-cost", "cases/c3-mg3d-convergence-extended/c3-mg3d-elasticity-stress-225.json"),
        ]:
            commands.append((name, [sys.executable, str(source/"tools/topd2.py"), "run",
                str(source/case), "--executable", str(exe), "--output-dir",
                str(output/name), "--no-realization"]))
    identity = dict(source_revision=revision, executable_sha256=sha(exe),
                    memory_limit_bytes=4*1024**3, threads=1,
                    build_identity=build_identity(exe))
    if args.implicit_executable:
        identity["implicit_executable_sha256"] = sha(args.implicit_executable.resolve())
        identity["implicit_build_identity"] = build_identity(args.implicit_executable)
    for name, command in commands:
        record = output / (name+".execution.json")
        if record.exists():
            previous = json.loads(record.read_text())
            if previous.get("command") != command or any(previous.get(k) != v for k, v in identity.items()):
                raise SystemExit(f"record identity differs: {record}")
            print(name, "already recorded", flush=True)
            continue
        start = time.monotonic()
        with (output/(name+".log")).open("w") as log:
            proc = subprocess.Popen(["/usr/bin/time", "-v", "-o", str(output/(name+".time.txt")),
                                     *command], cwd=source, env=env, stdout=log,
                                    stderr=subprocess.STDOUT, start_new_session=True,
                                    preexec_fn=limit)
            timed_out = False
            try:
                code = proc.wait(timeout=3600)
            except subprocess.TimeoutExpired:
                timed_out = True
                os.killpg(proc.pid, signal.SIGKILL)
                code = proc.wait()
        result = dict(identity, command=command, return_code=code,
                      timed_out=timed_out, elapsed_seconds=time.monotonic()-start)
        if name == "figure" and code == 0:
            expected = source/"docs/assets/data/mbb-hp-convergence/compliance-vs-dofs.svg"
            result["figure_matches_archive"] = sha(output/"figure.svg") == sha(expected)
            if not result["figure_matches_archive"]:
                result["return_code"] = 1
        record.write_text(json.dumps(result, indent=2)+"\n")
        print(name, code, flush=True)
    return 0 if all(json.loads((output/(name+".execution.json")).read_text())["return_code"] == 0
                    for name, _ in commands) else 1


if __name__ == "__main__":
    raise SystemExit(main())
