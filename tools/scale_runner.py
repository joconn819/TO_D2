"""Run optimization and solid-profile cases and collect scale manifests.

The runner captures whole-process time/RSS and existing response artifacts for
the optimizer CLI, plus the app's 2D elasticity solid-only reanalysis mode.
App timing and per-evaluation 2D elasticity solver traces are collected when
present. Finite-element setup, heat/3D solver traces, and per-iteration density
output control remain unavailable and are declared in the manifest.
"""

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import re
import socket
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from case_config import CaseConfigError, load_case


FORMAT = "TO_D2_SCALE_MANIFEST"
TIERS = {"routine", "reference", "large_cpu", "stretch"}
ACCEPTANCE_TIERS = {
    "routine": {"purpose": "checked-in cases and switch checks"},
    "reference": {
        "2d_cells": 3200,
        "2d_mesh_nx_ny": [80, 40],
        "elasticity_3d_cells": 8192,
        "elasticity_3d_mesh_nx_ny_nz": [16, 16, 32],
        "purpose": "direct/iterative parity, derivatives, and debugging",
    },
    "large_cpu": {
        "2d_cells": 131072,
        "2d_mesh_nx_ny": [512, 256],
        "elasticity_3d_cells": 65536,
        "elasticity_3d_mesh_nx_ny_nz": [64, 32, 32],
        "heat_3d_cells": 64000,
        "heat_3d_mesh_nx_ny_nz": [40, 40, 40],
        "max_host_rss_bytes": 48 * 1024**3,
        "max_wall_seconds_for_20_iterations": 3600,
        "purpose": "CPU scale gate with assembled and matrix-free iterative paths",
    },
    "stretch": {
        "2d_cells": 524288,
        "2d_mesh_nx_ny": [1024, 512],
        "elasticity_3d_cells": 524288,
        "elasticity_3d_mesh_nx_ny_nz": [128, 64, 64],
        "heat_3d_cells": 512000,
        "heat_3d_mesh_nx_ny_nz": [80, 80, 80],
        "purpose": "locate memory, convergence, and runtime limits",
    },
}
TIME_RSS_PATTERN = re.compile(r"Maximum resident set size \(kbytes\):\s*(\d+)")
TIME_ELAPSED_PATTERN = re.compile(
    r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*([\d:.]+)"
)


class ScaleManifestError(ValueError):
    """Raised for invalid scale manifests or artifacts."""


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _source_revision():
    """Return the checked-out revision and whether tracked/untracked changes exist."""
    repository = Path(__file__).resolve().parents[1]
    try:
        revision = subprocess.run(
            ["git", "-C", str(repository), "rev-parse", "HEAD"],
            check=True, capture_output=True, text=True,
        ).stdout.strip()
        changes = subprocess.run(
            ["git", "-C", str(repository), "status", "--porcelain"],
            check=True, capture_output=True, text=True,
        ).stdout
    except (OSError, subprocess.CalledProcessError):
        return {"commit": None, "working_tree_dirty": None}
    return {"commit": revision, "working_tree_dirty": bool(changes)}


def _cmake_cache_entries(path):
    entries = {}
    try:
        lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return entries
    for line in lines:
        if not line or line.startswith(("#", "//")) or ":" not in line:
            continue
        key, remainder = line.split(":", 1)
        _, separator, value = remainder.partition("=")
        if separator:
            entries[key] = value
    return entries


def _cmake_variable(path, name):
    try:
        contents = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    match = re.search(
        rf'^\s*set\(\s*{re.escape(name)}\s+"([^"]*)"\s*\)',
        contents,
        flags=re.MULTILINE,
    )
    return match.group(1) if match else None


def _package_version(config_directory, filename):
    if not config_directory or config_directory.endswith("-NOTFOUND"):
        return None
    if filename == "deal.IIConfigVersion.cmake":
        # The installed CMake compatibility file can lag the deal.II headers
        # by a prerelease suffix. Prefer the version compiled into deal.II.
        prefix = Path(config_directory).resolve().parents[2]
        config_header = prefix / "include" / "deal.II" / "base" / "config.h"
        try:
            contents = config_header.read_text(encoding="utf-8", errors="replace")
        except OSError:
            contents = ""
        match = re.search(
            r'^\s*#\s*define\s+DEAL_II_PACKAGE_VERSION\s+"([^"]+)"',
            contents,
            flags=re.MULTILINE,
        )
        if match:
            return match.group(1)
    version_file = Path(config_directory) / filename
    try:
        contents = version_file.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    match = re.search(
        r'^\s*set\(\s*PACKAGE_VERSION\s+"([^"]+)"\s*\)',
        contents,
        flags=re.MULTILINE,
    )
    return match.group(1) if match else None


def _build_metadata(application_executable):
    """Read reproducible build facts from an executable's matching CMake tree.

    Missing or mismatched metadata remains unavailable. The runner never
    guesses package versions from the current Python environment.
    """
    result = {
        "source": None,
        "compiler": None,
        "dependency_versions": None,
        "build_mode": None,
        "build_generator": None,
    }
    if application_executable is None:
        return result

    executable = Path(application_executable).resolve()
    repository = Path(__file__).resolve().parents[1]
    cache_path = next(
        (directory / "CMakeCache.txt"
         for directory in executable.parents
         if (directory / "CMakeCache.txt").is_file()),
        None,
    )
    if cache_path is None:
        return result
    build_directory = cache_path.parent
    cache = _cmake_cache_entries(cache_path)
    source_directory = cache.get("CMAKE_HOME_DIRECTORY")
    if not source_directory or Path(source_directory).resolve() != repository:
        return result

    result["source"] = str(cache_path)
    result["dependency_versions"] = {}
    compiler_path = cache.get("CMAKE_CXX_COMPILER")
    if compiler_path:
        compiler_path = Path(compiler_path)
        if not compiler_path.is_absolute():
            compiler_path = build_directory / compiler_path
        compiler_path = compiler_path.resolve()
        compiler_metadata_files = sorted(
            (build_directory / "CMakeFiles").glob("*/CMakeCXXCompiler.cmake")
        )
        compiler_id = None
        compiler_version = None
        version_source = None
        for metadata_file in compiler_metadata_files:
            compiler_id = _cmake_variable(metadata_file, "CMAKE_CXX_COMPILER_ID")
            compiler_version = _cmake_variable(
                metadata_file, "CMAKE_CXX_COMPILER_VERSION"
            )
            if compiler_id or compiler_version:
                version_source = "CMakeFiles/CMakeCXXCompiler.cmake"
                break
        if compiler_version is None and compiler_path.is_file():
            try:
                version_result = subprocess.run(
                    [str(compiler_path), "--version"],
                    check=False,
                    capture_output=True,
                    text=True,
                    timeout=5,
                )
            except (OSError, subprocess.TimeoutExpired):
                version_result = None
            if version_result is not None and version_result.returncode == 0:
                version_text = version_result.stdout or version_result.stderr
                first_line = next(
                    (line.strip() for line in version_text.splitlines() if line.strip()),
                    None,
                )
                if first_line:
                    compiler_version = first_line
                    version_source = "compiler --version"
        result["compiler"] = {
            "path": str(compiler_path),
            "id": compiler_id,
            "version": compiler_version,
            "version_source": version_source,
        }

    for name, directory_key, version_file in (
        ("deal.II", "deal.II_DIR", "deal.IIConfigVersion.cmake"),
        ("Kokkos", "Kokkos_DIR", "KokkosConfigVersion.cmake"),
    ):
        version = _package_version(cache.get(directory_key), version_file)
        if version is not None:
            result["dependency_versions"][name] = version
    if not result["dependency_versions"]:
        result["dependency_versions"] = None

    build_mode = cache.get("CMAKE_BUILD_TYPE", "").strip()
    if build_mode:
        result["build_mode"] = build_mode
    build_generator = cache.get("CMAKE_GENERATOR", "").strip()
    if build_generator:
        result["build_generator"] = build_generator
    return result


def _cpu_model():
    processor = platform.processor().strip()
    if processor:
        return processor
    cpuinfo = Path("/proc/cpuinfo")
    try:
        for line in cpuinfo.read_text(encoding="utf-8", errors="replace").splitlines():
            key, separator, value = line.partition(":")
            if separator and key.strip().lower() in {"model name", "hardware"}:
                return value.strip()
    except OSError:
        pass
    return None


def _cell_count(case):
    mesh = case["mesh"]
    return math.prod(mesh["effective_subdivisions"])


def _estimated_unconstrained_dofs(case):
    degree = case["discretization"]["polynomial_degree"]
    polynomial_nodes = [degree * n + 1
                        for n in case["mesh"]["effective_subdivisions"]]
    count = math.prod(polynomial_nodes)
    if case["physics"] == "elasticity":
        count *= case["dimension"]
    return count


def _filter_radius_in_cell_widths(case):
    mesh = case["mesh"]
    nx, ny = mesh["effective_subdivisions"][:2]
    radius = case["optimization"]["filter_radius"]
    widths = {
        "x": mesh["width"] / nx,
        "y": mesh["height"] / ny,
    }
    if case["dimension"] == 3:
        widths["z"] = mesh["depth"] / mesh["effective_subdivisions"][2]
    return {axis: radius / width for axis, width in widths.items()}


def parse_gnu_time(text):
    """Parse total process elapsed time and peak host RSS from GNU time -v."""
    elapsed_match = TIME_ELAPSED_PATTERN.search(text)
    rss_match = TIME_RSS_PATTERN.search(text)
    if not elapsed_match and not rss_match:
        raise ScaleManifestError("GNU time output contains no supported measurements")
    result = {"elapsed_wall_seconds": None, "peak_host_rss_bytes": None}
    if elapsed_match:
        parts = elapsed_match.group(1).split(":")
        try:
            seconds = float(parts[-1])
            if len(parts) == 2:
                seconds += 60 * int(parts[0])
            elif len(parts) == 3:
                seconds += 60 * int(parts[1]) + 3600 * int(parts[0])
            else:
                raise ValueError
        except ValueError as error:
            raise ScaleManifestError("invalid elapsed time in GNU time output") from error
        if not math.isfinite(seconds):
            raise ScaleManifestError("elapsed time must be finite")
        result["elapsed_wall_seconds"] = seconds
    if rss_match:
        result["peak_host_rss_bytes"] = int(rss_match.group(1)) * 1024
    return result


def parse_application_timing(path):
    """Parse app-reported phase timings with explicit boundaries.

    ``optimization_call_seconds`` includes all optimizer setup and finalization;
    the iteration loop and nested counters are separately reported. In schema
    v2, gradient evaluation includes each full design evaluation (PDE solve and
    sensitivity work), including the initial design, so it is bounded by the
    whole optimization call rather than the outer loop.
    """
    try:
        payload = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ScaleManifestError("cannot read application timing JSON") from error
    schema_version = payload.get("schema_version")
    if schema_version not in {1, 2}:
        raise ScaleManifestError("unsupported application timing schema version")
    seconds = payload.get("seconds")
    if not isinstance(seconds, dict):
        raise ScaleManifestError("application timing JSON must contain a seconds object")
    names = {
        "application_initialization": "application_initialization_seconds",
        "optimization_call": "optimization_call_seconds",
        "optimization_loop": "optimization_loop_seconds",
        "output_files": "output_seconds",
    }
    if schema_version == 2:
        names.update({
            "model_setup": "model_setup_seconds",
            "projection_volume_correction": "projection_volume_correction_seconds",
            "gradient_evaluation": "gradient_evaluation_seconds",
            "optimizer_update": "optimizer_update_seconds",
        })
    result = {}
    for source, destination in names.items():
        value = seconds.get(source)
        if isinstance(value, bool) or not isinstance(value, (int, float)) \
                or not math.isfinite(value) or value < 0:
            raise ScaleManifestError(f"application timing {source} must be finite and non-negative")
        result[destination] = float(value)
    tolerance = max(1e-9, result["optimization_call_seconds"] * 1e-9)
    if result["optimization_loop_seconds"] > result["optimization_call_seconds"] + tolerance:
        raise ScaleManifestError("optimization loop time exceeds optimizer call time")
    result["optimization_nonloop_seconds"] = max(
        0.0,
        result["optimization_call_seconds"] - result["optimization_loop_seconds"],
    )
    if schema_version == 2:
        if result["model_setup_seconds"] > result["optimization_nonloop_seconds"] + tolerance:
            raise ScaleManifestError("model setup time exceeds optimization nonloop time")
        if result["gradient_evaluation_seconds"] > result["optimization_call_seconds"] + tolerance:
            raise ScaleManifestError("gradient evaluation time exceeds optimizer call time")
        if result["optimizer_update_seconds"] > result["optimization_loop_seconds"] + tolerance:
            raise ScaleManifestError("optimizer update time exceeds optimization loop time")
        if result["projection_volume_correction_seconds"] > result["optimization_call_seconds"] + tolerance:
            raise ScaleManifestError("projection volume correction time exceeds optimizer call time")
    return result


def parse_history(path, physics):
    """Read available outer-loop response values from the app history CSV."""
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
        columns = reader.fieldnames or []
    objective_column = "compliance" if physics == "elasticity" else "objective"
    required = {"iteration", objective_column, "volume_fraction", "max_design_change"}
    if not required.issubset(columns) or not rows:
        raise ScaleManifestError("history CSV is missing required outer-loop columns")
    parsed = []
    for expected_iteration, row in enumerate(rows):
        try:
            iteration = int(row["iteration"])
            objective = float(row[objective_column])
            volume = float(row["volume_fraction"])
            change = float(row["max_design_change"])
        except (TypeError, ValueError) as error:
            raise ScaleManifestError("history CSV contains an invalid numeric value") from error
        if iteration != expected_iteration:
            raise ScaleManifestError("history iterations must start at zero and be contiguous")
        if not all(math.isfinite(value) for value in (objective, volume, change)):
            raise ScaleManifestError("history values must be finite")
        parsed.append({
            "iteration": iteration,
            "objective": objective,
            "volume_fraction": volume,
            "max_design_change": change,
        })
    return parsed


def parse_linear_solve_history(path, physics="elasticity", require_adjoint=False,
                              allow_adjoint=True):
    """Validate solver traces, accepting archived traces without timing fields."""
    required = {
        "evaluation", "optimization_iteration", "phase", "solve_role",
        "iterations", "relative_true_residual",
    }
    timing_columns = {
        "preconditioner_setup_seconds", "preconditioner_apply_seconds",
    }
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        rows = list(reader)
        columns = frozenset(reader.fieldnames or [])
    if not rows or columns not in {frozenset(required),
                                   frozenset(required | timing_columns)}:
        raise ScaleManifestError(
            "linear solve history is empty or has an unexpected schema"
        )
    has_timing = timing_columns.issubset(columns)
    if physics not in {"elasticity", "heat"}:
        raise ScaleManifestError(
            "linear solve history supports elasticity and heat only"
        )
    expected_state_role = (
        "state_for_compliance" if physics == "elasticity" else "state_for_response"
    )
    allowed_roles = {expected_state_role}
    if physics == "heat":
        allowed_roles.add("adjoint_for_mean_temperature")

    previous_iteration = 0
    parsed = []
    evaluation_rows = []
    current_evaluation = None
    next_evaluation = 0
    for row in rows:
        try:
            evaluation = int(row["evaluation"])
            optimization_iteration = int(row["optimization_iteration"])
            iterations = int(row["iterations"])
            residual = float(row["relative_true_residual"])
            setup_seconds = (float(row["preconditioner_setup_seconds"])
                             if has_timing else None)
            apply_seconds = (float(row["preconditioner_apply_seconds"])
                             if has_timing else None)
        except (TypeError, ValueError) as error:
            raise ScaleManifestError(
                "linear solve history contains an invalid numeric value"
            ) from error
        if evaluation < 0 or optimization_iteration < 0:
            raise ScaleManifestError(
                "linear solve evaluation indices and outer iterations must be non-negative"
            )
        if row["phase"] not in {
            "initial_design", "pre_update_projected_design", "updated_design",
            "gcmma_conservative_candidate", "oc_line_search_candidate", "line_search_restore",
        } and not (physics == "elasticity" and row["phase"] == "best_beso_design_reanalysis"):
            raise ScaleManifestError("linear solve history contains an unknown phase")
        if row["solve_role"] not in allowed_roles:
            raise ScaleManifestError(
                f"{physics} linear solve history contains an unsupported solve_role"
            )
        if (iterations < 1 or not math.isfinite(residual) or residual < 0.0 or
                (has_timing and (
                    not math.isfinite(setup_seconds) or setup_seconds < 0.0 or
                    not math.isfinite(apply_seconds) or apply_seconds < 0.0
                ))):
            raise ScaleManifestError(
                "linear solve iterations, residual, and timing must be finite and valid"
            )
        parsed_row = {
            "evaluation": evaluation,
            "optimization_iteration": optimization_iteration,
            "phase": row["phase"],
            "solve_role": row["solve_role"],
            "iterations": iterations,
            "relative_true_residual": residual,
            "preconditioner_setup_seconds": setup_seconds,
            "preconditioner_apply_seconds": apply_seconds,
        }
        if current_evaluation is None or evaluation != current_evaluation:
            if current_evaluation is not None:
                _validate_linear_solve_evaluation(
                    evaluation_rows, expected_state_role, physics, require_adjoint,
                    allow_adjoint,
                )
                previous_iteration = evaluation_rows[0]["optimization_iteration"]
            if evaluation != next_evaluation:
                raise ScaleManifestError(
                    "linear solve evaluation indices must be contiguous"
                )
            if current_evaluation is not None and optimization_iteration < previous_iteration:
                raise ScaleManifestError(
                    "linear solve optimization iterations must be non-decreasing"
                )
            if current_evaluation is None and (
                evaluation != 0 or optimization_iteration != 0 or
                row["phase"] != "initial_design"
            ):
                raise ScaleManifestError(
                    "the first linear solve evaluation must be the initial design"
                )
            current_evaluation = evaluation
            evaluation_rows = []
            next_evaluation += 1
        elif (optimization_iteration != evaluation_rows[0]["optimization_iteration"] or
              row["phase"] != evaluation_rows[0]["phase"]):
            raise ScaleManifestError(
                "all linear solves for an evaluation must share its iteration and phase"
            )
        if any(item["solve_role"] == row["solve_role"] for item in evaluation_rows):
            raise ScaleManifestError(
                "linear solve history has duplicate solve roles for an evaluation"
            )
        if (row["solve_role"] == expected_state_role and evaluation_rows and
                evaluation_rows[0]["solve_role"] == "adjoint_for_mean_temperature"):
            raise ScaleManifestError(
                "the state solve must precede the mean-temperature adjoint solve"
            )
        evaluation_rows.append(parsed_row)
        parsed.append(parsed_row)
    _validate_linear_solve_evaluation(
        evaluation_rows, expected_state_role, physics, require_adjoint,
        allow_adjoint,
    )
    if any(row["phase"] == "best_beso_design_reanalysis" for row in parsed[:-1]):
        raise ScaleManifestError("restored BESO reanalysis must be the final solve")
    return parsed


def _validate_linear_solve_evaluation(rows, expected_state_role, physics,
                                      require_adjoint=False,
                                      allow_adjoint=True):
    roles = [row["solve_role"] for row in rows]
    if roles.count(expected_state_role) != 1:
        raise ScaleManifestError(
            f"each {physics} evaluation must have exactly one {expected_state_role} row"
        )
    if physics == "elasticity" and len(rows) != 1:
        raise ScaleManifestError(
            "each elasticity evaluation must have one compliance state row"
        )
    if physics == "heat" and len(rows) not in {1, 2}:
        raise ScaleManifestError(
            "each heat evaluation must have a state row and at most one adjoint row"
        )
    if physics == "heat" and require_adjoint and "adjoint_for_mean_temperature" not in roles:
        raise ScaleManifestError(
            "each mean-temperature evaluation must have an adjoint solve row"
        )
    if physics == "heat" and not allow_adjoint and "adjoint_for_mean_temperature" in roles:
        raise ScaleManifestError(
            "thermal-compliance evaluations must not have an adjoint solve row"
        )


def create_manifest(case_path, run_id, tier, output_cadence="normal",
                    application_executable=None):
    """Create an unexecuted manifest from a validated case file."""
    if tier not in TIERS:
        raise ScaleManifestError(f"tier must be one of {', '.join(sorted(TIERS))}")
    if not run_id or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", run_id):
        raise ScaleManifestError("run_id must contain only letters, digits, dot, underscore, or dash")
    if output_cadence not in {"optimization_only", "normal"}:
        raise ScaleManifestError("output cadence must be optimization_only or normal")
    path = Path(case_path).resolve()
    case = load_case(path)
    mesh = case["mesh"]
    degree = case["discretization"]["polynomial_degree"]
    estimated_dofs = _estimated_unconstrained_dofs(case)
    radii_in_cells = _filter_radius_in_cell_widths(case)
    density_output = "none" if output_cadence == "optimization_only" else case[
        "outputs"
    ]["density_field"]
    cpu_model = _cpu_model()
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    unavailable = {
        "degrees_of_freedom": "A solid-only fixed-design reanalysis DOF count is unavailable.",
        "optimization_dofs": "The optimization summary is unavailable or predates measured optimization DOFs.",
        "filter_neighbor_count": "The optimization summary is unavailable or predates stored filter-entry reporting.",
        "setup_seconds": "The current app exposes no setup-only timing boundary.",
        "model_setup_seconds": "The timing artifact is unavailable or predates model-setup timing.",
        "application_initialization_seconds": "Not collected until the application writes its phase timing artifact.",
        "optimization_call_seconds": "Not collected until the application writes its phase timing artifact.",
        "optimization_nonloop_seconds": "Not collected until the application writes its phase timing artifact.",
        "fixed_design_solve_seconds": "The app exposes no isolated timing boundary around fixed-design solver work.",
        "fixed_design_process_seconds": "No standalone fixed-design analysis was run.",
        "state_and_adjoint_iterations": "No per-evaluation solver trace is available for this physics, dimension, or optimization path.",
        "true_linear_residuals": "No per-evaluation recomputed solver residual trace is available for this physics, dimension, or optimization path.",
        "preconditioner_setup_seconds": "The trace is archived without preconditioner timing columns, or no compatible solver trace is available.",
        "preconditioner_apply_seconds": "The trace is archived without preconditioner timing columns, or no compatible solver trace is available.",
        "projection_volume_correction_work": "The current app does not expose projection volume-correction iteration or reduction work.",
        "projection_volume_correction_seconds": "The timing artifact is unavailable or predates projection volume-correction timing.",
        "gradient_evaluation_seconds": "The timing artifact is unavailable or predates design-evaluation timing.",
        "optimizer_update_seconds": "The timing artifact is unavailable or predates optimizer-update timing.",
        "stop_reason": "The application optimization summary is unavailable.",
        "host_device_transfer_bytes": "The current app does not report bytes transferred between host and device.",
        "host_device_transfer_seconds": "The current app does not time host/device transfers.",
        "device_memory_bytes": "The current app does not report peak device memory.",
        "output_seconds": "Not collected until the application writes its phase timing artifact.",
        "realization_seconds": "The Python postprocess does not yet write a separate realization timing record.",
        "cpu_model": "No CPU model identifier was available from platform metadata or /proc/cpuinfo.",
        "compiler": "No matching CMake compiler metadata or usable compiler version is available beside the application executable.",
        "dependency_versions": "No deal.II or Kokkos package versions could be read from the matching build's CMake package files.",
        "build_mode": "The matching CMake cache does not define a single-configuration build mode.",
        "build_generator": "The matching CMake cache does not record its generator.",
        "thread_count": "Requested and effective solver thread counts are not recorded in the case artifacts.",
        "optimization_loop_seconds": "Not collected until the application writes its phase timing artifact.",
        "elapsed_wall_seconds": "Not collected until GNU time output is supplied.",
        "peak_host_rss_bytes": "Not collected until GNU time output is supplied.",
        "runner_wall_seconds": "Not yet collected by the scale run command.",
        "outer_iterations": "Not collected until optimization history is supplied.",
    }
    if cpu_model is not None:
        unavailable.pop("cpu_model", None)
    build_metadata = _build_metadata(application_executable)
    compiler = build_metadata["compiler"]
    dependency_versions = build_metadata["dependency_versions"]
    build_mode = build_metadata["build_mode"]
    build_generator = build_metadata["build_generator"]
    if compiler and compiler["id"] and compiler["version"]:
        unavailable.pop("compiler", None)
    elif compiler:
        unavailable["compiler"] = (
            "Compiler path was captured, but its ID or version was unavailable "
            "from CMake compiler metadata and a bounded --version query."
        )
    if dependency_versions:
        missing_dependencies = sorted({"deal.II", "Kokkos"} - set(dependency_versions))
        if not missing_dependencies:
            unavailable.pop("dependency_versions", None)
        else:
            unavailable["dependency_versions"] = (
                "Captured available package versions; could not resolve: "
                + ", ".join(missing_dependencies)
                + "."
            )
    if build_mode:
        unavailable.pop("build_mode", None)
    if build_generator:
        unavailable.pop("build_generator", None)
    return {
        "format": FORMAT,
        "schema_version": 1,
        "run_id": run_id,
        "tier": tier,
        "acceptance_tiers": ACCEPTANCE_TIERS,
        "created_utc": now,
        "status": "planned",
        "source": _source_revision(),
        "environment": {
            "hostname": socket.gethostname(),
            "platform": platform.platform(),
            "logical_cpu_count": os.cpu_count(),
            "process_cpu_affinity_count": len(os.sched_getaffinity(0))
            if hasattr(os, "sched_getaffinity") else None,
            "thread_environment": {
                key: os.environ[key]
                for key in ("OMP_NUM_THREADS", "DEAL_II_NUM_THREADS", "KOKKOS_NUM_THREADS")
                if key in os.environ
            },
            "cpu_model": cpu_model,
            "thread_count": None,
            "compiler": compiler,
            "dependency_versions": dependency_versions,
            "build_mode": build_mode,
            "build_generator": build_generator,
            "build_metadata_source": build_metadata["source"],
        },
        "case": {
            "source_path": str(path),
            "sha256": _sha256(path),
            "name": case["name"],
            "physics": case["physics"],
            "benchmark": case["benchmark"],
            "formulation": case["formulation"],
            "dimension": case["dimension"],
            "backend": case["backend"],
            "optimizer": case["optimizer"],
            "linear_solver": case["linear_solver"],
            "operator_representation": case["operator_representation"],
            "discretization": {
                "polynomial_degree": degree,
                "estimated_unconstrained_dofs": estimated_dofs,
            },
            "settings": case,
            "mesh": {
                "nx": mesh["effective_subdivisions"][0],
                "ny": mesh["effective_subdivisions"][1],
                "nz": mesh["effective_subdivisions"][2] if case["dimension"] == 3 else None,
                "base_nx": mesh["nx"],
                "base_ny": mesh["ny"],
                "base_nz": mesh["nz"] if case["dimension"] == 3 else None,
                "refinement_level": mesh["refinement_level"],
                "cell_count": _cell_count(case),
                "width": mesh["width"],
                "height": mesh["height"],
                "depth": mesh["depth"] if case["dimension"] == 3 else None,
            },
            "filter": {
                "storage": case["optimization"].get("filter_storage", "csr"),
                "radius_physical": case["optimization"]["filter_radius"],
                "radius_in_cell_widths": radii_in_cells,
                "neighbor_count": None,
            },
            "optimization": {
                "maximum_outer_iterations": case["optimization"]["iterations"],
                "volume_fraction": case["optimization"]["volume_fraction"],
                "change_tolerance": case["optimization"].get("change_tolerance", 0.0),
            },
        },
        "protocol": {
            "execution_mode": "artifact_collection_only",
            "stages": ["setup", "fixed_design_solve", "optimization_loop", "output"],
            "restart_checkpoint": {
                "enabled": False,
                "schema_version": None,
                "every_updates": None,
                "resumed": False,
            },
            "stage_capabilities": {
                "setup": {
                    "execution": "included_in_app_process",
                    "separate_timing": True,
                    "timing_source": "v2 application timing JSON model_setup counter",
                    "reason": "Model-owned design arrays, filter, optimizer state, and initial mapping are timed before the first design evaluation. Finite-element setup is repeated within each full design evaluation and remains included in gradient_evaluation_seconds.",
                },
                "fixed_design_solve": {
                    "execution": "optimizer_initial_state_or_2d_solid_profile_reanalysis",
                    "response_source": "iteration_zero_history_or_solid_reanalysis_json",
                    "separate_mode_or_timing": False,
                    "reason": "Standalone solid-only reanalysis is available for 2D elasticity; fixed-density solves and isolated solve timing are not.",
                },
                "optimization_loop": {
                    "execution": "full_case_run",
                    "iteration_source": "optimization_history_csv",
                    "separate_timing": True,
                    "timing_source": "application timing JSON around the model outer loop",
                    "reason": "The loop timer includes state/adjoint work, sensitivities, updates, and in-memory history; optimizer setup/finalization remain outside it.",
                },
                "output": {
                    "history_cadence": "each_outer_iteration",
                    "linear_solve_history_cadence": "each_2d_or_3d_elasticity_or_heat_evaluation_when_supported",
                    "density_field_cadence": density_output,
                    "timing_source": "application timing JSON around history, optimization summary, and selected density-file writes",
                    "realization_toggle": "case_enabled_or_optimization_only_skip",
                    "per_iteration_density_control": False,
                },
            },
            "requested_output_cadence": output_cadence,
            "output_cadence_supported_by_current_cli": True,
            "output_cadence_limit": "History is written every outer iteration. The final density field can be written once or omitted; per-iteration density output is unsupported.",
            "optimization_only_skips_density_field": output_cadence == "optimization_only",
            "optimization_only_skips_realization": output_cadence == "optimization_only",
            "current_cli_output": {
                "optimization_history": "each_outer_iteration",
                "linear_solve_history": "each_state_and_optional_adjoint_solve_for_supported_elasticity_and_heat_cases",
                "density_field": density_output,
                "heat_design_field": "none" if output_cadence == "optimization_only" else "final",
                "timing_summary": "optimization_summary_and_timing_json_after_output",
                "realization": "case_controlled_after_optimization",
            },
        },
        "measurements": {
            "cell_count": _cell_count(case),
            "elapsed_wall_seconds": None,
            "runner_wall_seconds": None,
            "peak_host_rss_bytes": None,
            "setup_seconds": None,
            "model_setup_seconds": None,
            "application_initialization_seconds": None,
            "optimization_call_seconds": None,
            "optimization_nonloop_seconds": None,
            "fixed_design_solve_seconds": None,
            "fixed_design_process_seconds": None,
            "fixed_design": None,
            "optimization_loop_seconds": None,
            "gradient_evaluation_seconds": None,
            "optimizer_update_seconds": None,
            "preconditioner_setup_seconds": None,
            "preconditioner_apply_seconds": None,
            "projection_volume_correction_work": None,
            "projection_volume_correction_seconds": None,
            "host_device_transfer_bytes": None,
            "host_device_transfer_seconds": None,
            "device_memory_bytes": None,
            "output_seconds": None,
            "realization_seconds": None,
            "filter_neighbor_count": None,
            "state_and_adjoint_iterations": None,
            "true_linear_residuals": None,
            "degrees_of_freedom": None,
            "optimization_dofs": None,
            "outer_iterations": None,
            "initial_objective": None,
            "final_objective": None,
            "final_volume_fraction": None,
            "stop_reason": None,
            "artifact_bytes": {},
        },
        "unavailable_metrics": unavailable,
        "artifacts": {},
    }


def collect_manifest(manifest, resolved_path=None, history_path=None,
                     time_path=None, artifacts=None,
                     linear_solve_path=None,
                     optimization_summary_path=None):
    """Update a planned manifest with only metrics evidenced by given files."""
    if manifest.get("format") != FORMAT or manifest.get("schema_version") != 1:
        raise ScaleManifestError("unsupported scale manifest format or version")
    measurements = manifest["measurements"]
    history = None
    summary = None
    if time_path is not None:
        timing = parse_gnu_time(Path(time_path).read_text(encoding="utf-8", errors="replace"))
        for key, value in timing.items():
            if value is not None:
                measurements[key] = value
                manifest["unavailable_metrics"].pop(key, None)
    if resolved_path is not None:
        resolved = json.loads(Path(resolved_path).read_text(encoding="utf-8"))
        if resolved.get("name") != manifest["case"]["name"]:
            raise ScaleManifestError("resolved case name does not match manifest")
        manifest["artifacts"]["resolved_case"] = str(Path(resolved_path).resolve())
        measurements["artifact_bytes"]["resolved_case"] = Path(resolved_path).stat().st_size
    if history_path is not None:
        history = parse_history(history_path, manifest["case"]["physics"])
        measurements["outer_iterations"] = history[-1]["iteration"]
        measurements["initial_objective"] = history[0]["objective"]
        measurements["final_objective"] = history[-1]["objective"]
        measurements["final_volume_fraction"] = history[-1]["volume_fraction"]
        manifest["artifacts"]["optimization_history"] = str(Path(history_path).resolve())
        measurements["artifact_bytes"]["optimization_history"] = Path(history_path).stat().st_size
        manifest["unavailable_metrics"].pop("outer_iterations", None)
    if optimization_summary_path is not None:
        summary_path = Path(optimization_summary_path)
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise ScaleManifestError(
                "cannot read optimization summary JSON"
            ) from error
        if (not isinstance(summary, dict) or
                summary.get("schema_version") != 1 or
                summary.get("physics") != manifest.get("case", {}).get("physics") or
                summary.get("stop_reason") not in {
                    "iteration_limit", "change_tolerance",
                    "fixed_density_reference", "beso_stability_window", "eso_target_volume",
                }):
            raise ScaleManifestError(
                "optimization summary has an unsupported schema, physics, or stop reason"
            )
        try:
            raw_iterations = summary["iterations"]
            raw_objective = summary["final_objective"]
            raw_volume = summary["volume_fraction"]
        except (KeyError, TypeError, ValueError) as error:
            raise ScaleManifestError(
                "optimization summary is missing valid final measurements"
            ) from error
        if (type(raw_iterations) is not int or
                isinstance(raw_objective, bool) or
                not isinstance(raw_objective, (int, float)) or
                isinstance(raw_volume, bool) or
                not isinstance(raw_volume, (int, float))):
            raise ScaleManifestError(
                "optimization summary is missing valid final measurements"
            )
        summary_iterations = raw_iterations
        summary_objective = float(raw_objective)
        summary_volume = float(raw_volume)
        if (summary_iterations < 0 or not math.isfinite(summary_objective) or
                not math.isfinite(summary_volume) or
                not 0.0 <= summary_volume <= 1.0):
            raise ScaleManifestError(
                "optimization summary contains invalid final measurements"
            )
        if (measurements.get("outer_iterations") is not None and
                summary_iterations != measurements["outer_iterations"]):
            raise ScaleManifestError(
                "optimization summary iteration count does not match history"
            )
        if "best_design_restored" in summary and type(summary["best_design_restored"]) is not bool:
            raise ScaleManifestError("invalid best-design restoration flag")
        if summary.get("best_design_restored"):
            selected = summary.get("best_design_iteration")
            if (manifest.get("case", {}).get("optimizer") not in {"BESO", "BESO_CONNECTED"} or
                    type(selected) is not int or not 1 <= selected <= summary_iterations or
                    history is None):
                raise ScaleManifestError("invalid restored BESO design iteration")
            selected_rows = [row for row in history if row["iteration"] == selected]
            if len(selected_rows) != 1:
                raise ScaleManifestError("restored BESO design is missing from history")
            measurements["last_history_objective"] = measurements.get("final_objective")
            measurements["last_history_volume_fraction"] = measurements.get("final_volume_fraction")
            measurements["best_design_iteration"] = selected
            measurements["final_objective"] = selected_rows[0]["objective"]
            measurements["final_volume_fraction"] = selected_rows[0]["volume_fraction"]
        if (measurements.get("final_objective") is not None and
                not math.isclose(summary_objective,
                                 measurements["final_objective"],
                                 rel_tol=1e-12, abs_tol=1e-14)):
            raise ScaleManifestError(
                "optimization summary objective does not match history"
            )
        if (measurements.get("final_volume_fraction") is not None and
                not math.isclose(summary_volume,
                                 measurements["final_volume_fraction"],
                                 rel_tol=1e-12, abs_tol=1e-14)):
            raise ScaleManifestError(
                "optimization summary volume does not match history"
            )
        if summary["stop_reason"] == "eso_target_volume":
            case = manifest["case"]
            if case.get("optimizer") != "ESO" or not history:
                raise ScaleManifestError("ESO target stop requires an ESO case and history")
            settings = case["settings"]
            opt = settings["optimization"]
            cells = math.prod(settings["mesh"]["effective_subdivisions"])
            target = math.floor(opt["volume_fraction"] * cells + 1e-12)
            budget = math.floor(min(.02, opt["move_limit"]) * cells + 1e-12)
            if (summary_iterations > opt["iterations"] or
                    not math.isclose(summary_volume, target/cells, rel_tol=0, abs_tol=1e-10)):
                raise ScaleManifestError("ESO target stop does not match the discrete volume")
            previous = cells
            for row in history:
                count = max(target, cells - row["iteration"] * budget)
                if ((row["iteration"] and previous == target) or
                        not math.isclose(row["volume_fraction"], count/cells, rel_tol=0, abs_tol=1e-10) or
                        not math.isclose(row["max_design_change"], (previous-count)/cells,
                                         rel_tol=0, abs_tol=1e-12)):
                    raise ScaleManifestError("ESO history violates the removal budget or first target stop")
                previous = count
        if history is not None:
            case_data = manifest.get("case", {})
            case_settings = case_data.get("settings", {})
            optimization = case_settings.get(
                "optimization", case_data.get("optimization", {})
            )
            change_tolerance = optimization.get("change_tolerance", 0.0)
            final_change = history[-1]["max_design_change"]
            supports_change_tolerance = (
                case_data.get("physics") in {"elasticity", "heat"} and
                case_data.get("dimension") in {2, 3}
            )
            should_have_stopped_on_tolerance = (
                supports_change_tolerance and change_tolerance > 0.0 and
                final_change <= change_tolerance
            )
            # Line-search modes additionally require projected KKT and volume
            # checks. A small change alone cannot establish their stop.
            kkt_gated = optimization.get("oc_line_search", False)
            if (kkt_gated and summary["stop_reason"] == "iteration_limit" and
                    summary_iterations != optimization.get("iterations")):
                raise ScaleManifestError("line-search iteration limit does not match the case budget")
            if ((summary["stop_reason"] == "change_tolerance" and
                 not should_have_stopped_on_tolerance) or
                (summary["stop_reason"] != "change_tolerance" and
                 should_have_stopped_on_tolerance and not kkt_gated)):
                raise ScaleManifestError(
                    "optimization summary stop reason does not match the case tolerance and history"
                )
            if summary["stop_reason"] == "beso_stability_window":
                window = optimization.get("beso_stability_window", 0)
                mesh_settings = case_settings.get("mesh", {})
                subdivisions = mesh_settings.get("effective_subdivisions")
                if subdivisions is None:
                    mesh = case_data.get("mesh", {})
                    subdivisions = [mesh.get("nx"), mesh.get("ny")]
                if (case_data.get("optimizer") not in {"BESO", "BESO_CONNECTED"} or
                        type(window) is not int or window <= 0 or
                        len(subdivisions) != 2 or not history):
                    raise ScaleManifestError(
                        "BESO stability stop is not supported by the resolved case"
                    )
                cell_count = math.prod(subdivisions)
                target_volume = math.floor(
                    optimization["volume_fraction"] * cell_count + 1e-12
                ) / cell_count
                stable_tail = history[-window:]
                if (len(stable_tail) != window or any(
                        row["max_design_change"] != 0.0 or
                        not math.isclose(row["volume_fraction"], target_volume,
                                         rel_tol=0.0, abs_tol=1e-12)
                        for row in stable_tail)):
                    raise ScaleManifestError(
                        "BESO stability stop does not match the final unchanged exact-volume history"
                    )
        measurements["stop_reason"] = summary["stop_reason"]
        manifest["artifacts"]["optimization_summary"] = str(
            summary_path.resolve()
        )
        measurements["artifact_bytes"]["optimization_summary"] = (
            summary_path.stat().st_size
        )
        manifest["unavailable_metrics"].pop("stop_reason", None)
        raw_optimization_dofs = summary.get("optimization_dofs")
        if raw_optimization_dofs is not None:
            if type(raw_optimization_dofs) is not int or raw_optimization_dofs <= 0:
                raise ScaleManifestError(
                    "optimization summary has an invalid optimization_dofs value"
                )
            measurements["optimization_dofs"] = raw_optimization_dofs
            manifest["unavailable_metrics"].pop("optimization_dofs", None)
        raw_filter_neighbor_count = summary.get("filter_neighbor_count")
        if raw_filter_neighbor_count is not None:
            if (type(raw_filter_neighbor_count) is not int or
                    raw_filter_neighbor_count < 0):
                raise ScaleManifestError(
                    "optimization summary has an invalid filter_neighbor_count value"
                )
            measurements["filter_neighbor_count"] = raw_filter_neighbor_count
            manifest["case"]["filter"]["neighbor_count"] = raw_filter_neighbor_count
            manifest["unavailable_metrics"].pop("filter_neighbor_count", None)
        raw_filter_storage = summary.get("filter_storage")
        if raw_filter_storage is not None:
            if (not isinstance(raw_filter_storage, str) or
                    raw_filter_storage not in {"csr", "on_the_fly"}):
                raise ScaleManifestError(
                    "optimization summary has an invalid filter_storage value"
                )
            if raw_filter_storage != manifest["case"]["filter"].get("storage", "csr"):
                raise ScaleManifestError(
                    "optimization summary filter_storage does not match the case"
                )
    if linear_solve_path is not None:
        case = manifest.get("case", {})
        supported_case = (
            case.get("dimension") in {2, 3} and
            ((case.get("physics") == "elasticity" and
              case.get("benchmark") in {"cantilever", "mbb_half", "mbb_full"} and
              (case.get("benchmark") == "cantilever" or
               case.get("dimension") == 2)) or
             case.get("physics") == "heat")
        )
        if not supported_case:
            raise ScaleManifestError(
                "linear solve trace is currently supported for 2D/3D elasticity cantilevers, 2D MBB, and heat"
            )
        response_type = case.get("settings", {}).get("response", {}).get("type")
        mean_temperature_constraint = any(
            isinstance(constraint, dict) and
            constraint.get("type") == "mean_temperature"
            for constraint in case.get("settings", {}).get("constraints", [])
        )
        require_adjoint = case["physics"] == "heat" and (
            response_type == "mean_temperature" or mean_temperature_constraint
        )
        allow_adjoint = not (
            case["physics"] == "heat" and
            response_type == "thermal_compliance" and
            not mean_temperature_constraint
        )
        if case["physics"] == "heat" and response_type not in {
            "mean_temperature", "thermal_compliance"
        }:
            raise ScaleManifestError(
                "heat solve history requires a recognized response type"
            )
        solves = parse_linear_solve_history(
            linear_solve_path,
            physics=case["physics"],
            require_adjoint=require_adjoint,
            allow_adjoint=allow_adjoint,
        )
        if any(row["phase"] == "best_beso_design_reanalysis" for row in solves):
            if (case.get("optimizer") not in {"BESO", "BESO_CONNECTED"} or
                    not summary or not summary.get("best_design_restored")):
                raise ScaleManifestError("restored BESO solve lacks a matching summary")
        evaluation_count = len({row["evaluation"] for row in solves})
        if (measurements.get("outer_iterations") is not None and
                evaluation_count < measurements["outer_iterations"] + 1):
            raise ScaleManifestError(
                "linear solve history omits one or more outer design evaluations"
            )
        iterations_by_role = {}
        residuals_by_role = {}
        for role in dict.fromkeys(row["solve_role"] for row in solves):
            role_rows = [row for row in solves if row["solve_role"] == role]
            role_iterations = [row["iterations"] for row in role_rows]
            role_residuals = [row["relative_true_residual"] for row in role_rows]
            iterations_by_role[role] = {
                "solve_count": len(role_rows),
                "minimum": min(role_iterations),
                "mean": sum(role_iterations) / len(role_iterations),
                "maximum": max(role_iterations),
            }
            residuals_by_role[role] = {
                "solve_count": len(role_rows),
                "minimum": min(role_residuals),
                "mean": sum(role_residuals) / len(role_residuals),
                "maximum": max(role_residuals),
            }
        iteration_summary = {
            "evaluation_count": evaluation_count,
            **iterations_by_role,
        }
        if case["physics"] == "elasticity":
            iteration_summary["adjoint"] = (
                "state solution reused for symmetric compliance; no separate solve"
            )
        measurements["state_and_adjoint_iterations"] = iteration_summary
        residual_summary = {
            "scope": "recomputed constrained-system algebraic residual; distinct from unconstrained free-equilibrium residual",
            **residuals_by_role,
        }
        measurements["true_linear_residuals"] = residual_summary
        setup_times = [row["preconditioner_setup_seconds"] for row in solves]
        apply_times = [row["preconditioner_apply_seconds"] for row in solves]
        if all(value is not None for value in setup_times):
            measurements["preconditioner_setup_seconds"] = sum(setup_times)
            manifest["unavailable_metrics"].pop(
                "preconditioner_setup_seconds", None
            )
        if all(value is not None for value in apply_times):
            measurements["preconditioner_apply_seconds"] = sum(apply_times)
            manifest["unavailable_metrics"].pop(
                "preconditioner_apply_seconds", None
            )
        manifest["artifacts"]["linear_solve_history"] = str(
            Path(linear_solve_path).resolve()
        )
        measurements["artifact_bytes"]["linear_solve_history"] = Path(
            linear_solve_path
        ).stat().st_size
        manifest["unavailable_metrics"].pop("state_and_adjoint_iterations", None)
        manifest["unavailable_metrics"].pop("true_linear_residuals", None)
    for key, artifact_path in (artifacts or {}).items():
        path = Path(artifact_path)
        if path.is_file():
            manifest["artifacts"][key] = str(path.resolve())
            measurements["artifact_bytes"][key] = path.stat().st_size
    if measurements["outer_iterations"] is not None:
        manifest["status"] = "collected"
    return manifest


def execute_scale_run(case_path, executable, run_id, tier, output_dir,
                      output_cadence="normal", gnu_time=None,
                      checkpoint_file=None, resume_from=None,
                      checkpoint_every=1):
    """Run the current optimization CLI and collect process/artifact evidence.

    GNU time wraps the compiled app itself through tools/topd2.py, so its peak
    RSS and elapsed time include app setup, the complete optimizer, and app
    output. The app timing JSON separately records initialization, the full
    optimizer call, the model iteration loop, and history/VTU file writes.
    Neither source splits finite-element setup or includes Python realization.
    """
    executable_path = Path(executable).resolve()
    if not executable_path.is_file():
        raise ScaleManifestError(f"application executable not found: {executable_path}")
    manifest = create_manifest(
        case_path,
        run_id,
        tier,
        output_cadence,
        application_executable=executable_path,
    )
    time_executable = Path(gnu_time).resolve() if gnu_time else Path("/usr/bin/time")
    if gnu_time and not time_executable.is_file():
        raise ScaleManifestError(f"GNU time executable not found: {time_executable}")
    output_root = Path(output_dir).resolve()
    output_path = output_root / run_id
    if output_path.exists() and any(output_path.iterdir()):
        raise ScaleManifestError(
            f"run output directory already exists and is not empty: {output_path}"
        )
    output_path.mkdir(parents=True, exist_ok=True)
    if manifest["case"].get("settings", {}).get("run_mode") == "fixed_density_reference":
        manifest["protocol"]["execution_mode"] = "fixed_density_reference_cli"
        manifest["protocol"]["stages"] = [
            "setup", "fixed_design_solve", "output"
        ]
        fixed_design_stage = manifest["protocol"]["stage_capabilities"]["fixed_design_solve"]
        fixed_design_stage.update({
            "execution": "fixed_density_reference_cli",
            "response_source": "fixed_density_reference_iteration_zero",
            "separate_mode_or_timing": True,
            "reason": (
                "The fixed-density reference CLI solves the uniform initial design "
                "with zero optimizer updates. Arbitrary saved-density solves and "
                "isolated solve timing are not yet supported."
            ),
        })
        manifest["protocol"]["fixed_density_reference"] = {
            "density_source": "uniform initial design at configured volume fraction",
            "optimizer_updates": 0,
            "response_source": "initial optimization evaluation",
        }
    else:
        manifest["protocol"]["execution_mode"] = "optimization_cli"
    checkpoint_enabled = bool(checkpoint_file or resume_from)
    if checkpoint_every < 1:
        raise ScaleManifestError("checkpoint_every must be positive")
    if checkpoint_enabled:
        if not checkpoint_file:
            checkpoint_file = resume_from
        manifest["protocol"]["restart_checkpoint"] = {
            "enabled": True,
            "schema_version": 1,
            "every_updates": checkpoint_every,
            "resumed": bool(resume_from),
        }
    prefix = output_path / manifest["case"]["name"]
    time_log = output_path / f"{run_id}.gnu-time.txt"
    stdout_path = output_path / f"{run_id}.stdout.log"
    stderr_path = output_path / f"{run_id}.stderr.log"
    command = [
        sys.executable,
        str(Path(__file__).resolve().with_name("topd2.py")),
        "run",
        str(Path(case_path).resolve()),
        "--executable",
        str(executable_path),
        "--output-dir",
        str(output_path),
    ]
    use_gnu_time = time_executable.is_file()
    if use_gnu_time:
        command.extend(["--gnu-time", str(time_executable), "--gnu-time-log", str(time_log)])
    if output_cadence == "optimization_only":
        command.extend(["--no-realization", "--density-output", "none",
                        "--design-output", "none"])
    if checkpoint_enabled:
        command.extend(["--checkpoint-file", str(Path(checkpoint_file).resolve()),
                        "--checkpoint-every", str(checkpoint_every)])
        if resume_from:
            command.extend(["--resume-from", str(Path(resume_from).resolve())])

    started_utc = datetime.now(timezone.utc).isoformat(timespec="seconds")
    start = time.perf_counter()
    with stdout_path.open("w", encoding="utf-8") as stdout_stream, \
            stderr_path.open("w", encoding="utf-8") as stderr_stream:
        result = subprocess.run(command, stdout=stdout_stream, stderr=stderr_stream,
                                check=False)
    runner_wall_seconds = time.perf_counter() - start
    manifest["measurements"]["runner_wall_seconds"] = runner_wall_seconds
    manifest["unavailable_metrics"].pop("runner_wall_seconds", None)

    resolved_path = Path(str(prefix) + ".resolved.json")
    history_path = Path(str(prefix) + ".csv")
    artifact_paths = {
        "density_field": Path(str(prefix) + ".vtu"),
        "realized_profile": Path(str(prefix) + ".profile.json"),
        "realized_surface": Path(str(prefix) + ".stl"),
        "realization_record": Path(str(prefix) + ".realization.json"),
        "solid_reanalysis": Path(str(prefix) + ".reanalysis.json"),
        "runner_stdout": stdout_path,
        "runner_stderr": stderr_path,
        "gnu_time_report": time_log,
        "application_timing": Path(str(prefix) + ".timing.json"),
        "optimization_summary": Path(str(prefix) + ".optimization.json"),
        "linear_solve_history": Path(str(prefix) + ".linear-solves.csv"),
    }
    if checkpoint_enabled:
        artifact_paths["restart_checkpoint"] = Path(checkpoint_file).resolve()
    linear_solve_path = Path(str(prefix) + ".linear-solves.csv")
    manifest = collect_manifest(
        manifest,
        resolved_path if resolved_path.is_file() else None,
        history_path if history_path.is_file() else None,
        time_log if use_gnu_time and time_log.is_file() else None,
        artifact_paths,
        linear_solve_path if linear_solve_path.is_file() else None,
        artifact_paths["optimization_summary"]
        if artifact_paths["optimization_summary"].is_file() else None,
    )
    timing_path = Path(str(prefix) + ".timing.json")
    if timing_path.is_file():
        for key, value in parse_application_timing(timing_path).items():
            manifest["measurements"][key] = value
            manifest["unavailable_metrics"].pop(key, None)
    manifest["execution"] = {
        "command": command,
        "application_executable": str(executable_path),
        "application_sha256": _sha256(executable_path),
        "gnu_time_executable": str(time_executable) if use_gnu_time else None,
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "exit_code": result.returncode,
        "app_wall_scope": "GNU time covers the compiled app process, including initialization, all optimizer iterations, and app output.",
        "runner_wall_scope": "perf_counter covers the Python case runner and any requested realization/reanalysis postprocess.",
    }
    resolved_case = load_case(case_path)
    requires_linear_solve_trace = (
        resolved_case["dimension"] in {2, 3} and
        ((resolved_case["physics"] == "elasticity" and
          resolved_case["benchmark"] == "cantilever") or
         resolved_case["physics"] == "heat")
    )
    trace_available = linear_solve_path.is_file()
    if (result.returncode == 0 and history_path.is_file() and
            resolved_path.is_file() and
            (not requires_linear_solve_trace or trace_available) and
            artifact_paths["optimization_summary"].is_file()):
        manifest["status"] = "completed"
    else:
        manifest["status"] = "failed"
        manifest["execution"]["artifact_error"] = (
            "app exited nonzero or omitted a required resolved-case, history, optimization summary, or linear-solve trace output"
        )
    if not use_gnu_time:
        manifest["unavailable_metrics"]["elapsed_wall_seconds"] = (
            "GNU time was unavailable; runner_wall_seconds is a broader fallback measure."
        )
        manifest["unavailable_metrics"]["peak_host_rss_bytes"] = (
            "GNU time was unavailable, so peak host RSS was not captured."
        )
    return manifest


def execute_fixed_design_run(case_path, profile_path, executable, run_id, tier,
                             output_dir, gnu_time=None):
    """Run the app's 2D solid-profile reanalysis and collect its JSON response.

    GNU time measures the whole app process, including startup, mesh/setup,
    solve, and JSON writing. The app does not expose an isolated solve timer,
    so ``fixed_design_solve_seconds`` remains unavailable.
    """
    case_file = Path(case_path).resolve()
    profile_file = Path(profile_path).resolve()
    executable_path = Path(executable).resolve()
    if not executable_path.is_file():
        raise ScaleManifestError(f"application executable not found: {executable_path}")
    if not profile_file.is_file():
        raise ScaleManifestError(f"solid profile not found: {profile_file}")
    case = load_case(case_file)
    if case["physics"] != "elasticity" or case["dimension"] != 2:
        raise ScaleManifestError("fixed-design CLI currently supports 2D elasticity only")
    if case["benchmark"] != "cantilever":
        raise ScaleManifestError("fixed-design CLI currently supports cantilever cases only")
    time_executable = Path(gnu_time).resolve() if gnu_time else Path("/usr/bin/time")
    if gnu_time and not time_executable.is_file():
        raise ScaleManifestError(f"GNU time executable not found: {time_executable}")
    manifest = create_manifest(
        case_file, run_id, tier, application_executable=executable_path
    )
    manifest["protocol"]["execution_mode"] = "fixed_design_cli"
    manifest["protocol"]["stages"] = ["setup", "fixed_design_solve", "output"]
    manifest["protocol"]["stage_capabilities"]["fixed_design_solve"] = {
        "execution": "standalone_solid_profile_reanalysis",
        "response_source": "solid_reanalysis_json",
        "separate_mode_or_timing": True,
        "process_timing_scope": "startup_setup_solve_and_json_output",
        "reason": "The CLI exposes solid-only reanalysis but not an isolated solve timer.",
    }
    manifest["protocol"]["output_cadence_limit"] = (
        "Fixed-design mode writes one JSON response; no cadence setting applies."
    )
    manifest["protocol"]["output_cadence_supported_by_current_cli"] = False
    manifest["protocol"]["current_cli_output"] = {"solid_reanalysis": "one_json_record"}
    manifest["protocol"]["optimization_only_skips_realization"] = False
    manifest["protocol"]["optimization_only_skips_density_field"] = False
    manifest["protocol"]["requested_output_cadence"] = "normal"
    manifest["fixed_design_input"] = {
        "profile_path": str(profile_file),
        "profile_sha256": _sha256(profile_file),
    }

    output_root = Path(output_dir).resolve()
    output_path = output_root / run_id
    if output_path.exists() and any(output_path.iterdir()):
        raise ScaleManifestError(
            f"run output directory already exists and is not empty: {output_path}"
        )
    output_path.mkdir(parents=True, exist_ok=True)
    response_path = output_path / f"{run_id}.solid-reanalysis.json"
    time_log = output_path / f"{run_id}.gnu-time.txt"
    stdout_path = output_path / f"{run_id}.stdout.log"
    stderr_path = output_path / f"{run_id}.stderr.log"
    command = [
        str(executable_path), "--solid-profile", str(profile_file),
        "--solid-output", str(response_path),
        "--young-modulus", str(case["material"]["young_modulus"]),
        "--poisson-ratio", str(case["material"]["poisson_ratio"]),
        "--vertical-traction", str(case["load"]["vertical_traction"]),
        "--linear-solver", case["linear_solver"],
        "--solver-tolerance", str(case["solver_options"]["relative_tolerance"]),
        "--solver-max-iterations", str(case["solver_options"]["maximum_iterations"]),
    ]
    use_gnu_time = time_executable.is_file()
    wrapped_command = ([str(time_executable), "-v", "-o", str(time_log)] + command
                       if use_gnu_time else command)
    started_utc = datetime.now(timezone.utc).isoformat(timespec="seconds")
    start = time.perf_counter()
    with stdout_path.open("w", encoding="utf-8") as stdout_stream, \
            stderr_path.open("w", encoding="utf-8") as stderr_stream:
        result = subprocess.run(wrapped_command, stdout=stdout_stream,
                                stderr=stderr_stream, check=False)
    runner_wall_seconds = time.perf_counter() - start
    measurements = manifest["measurements"]
    measurements["runner_wall_seconds"] = runner_wall_seconds
    measurements["fixed_design_solve_seconds"] = None
    manifest["unavailable_metrics"].pop("runner_wall_seconds", None)
    if result.returncode == 0 and response_path.is_file():
        try:
            response = json.loads(response_path.read_text(encoding="utf-8"))
            required = ("dofs", "retained_cells", "compliance", "maximum_displacement",
                        "relative_free_residual", "relative_vertical_force_imbalance")
            if any(key not in response for key in required):
                raise ScaleManifestError("solid reanalysis JSON is missing response fields")
            for key in required[2:]:
                if not math.isfinite(float(response[key])):
                    raise ScaleManifestError("solid reanalysis response must be finite")
            measurements["degrees_of_freedom"] = int(response["dofs"])
            measurements["fixed_design"] = {
                "retained_cells": int(response["retained_cells"]),
                "compliance": float(response["compliance"]),
                "maximum_displacement": float(response["maximum_displacement"]),
                "relative_free_residual": float(response["relative_free_residual"]),
                "relative_vertical_force_imbalance": float(
                    response["relative_vertical_force_imbalance"]),
            }
            manifest["unavailable_metrics"].pop("degrees_of_freedom", None)
        except (OSError, json.JSONDecodeError) as error:
            raise ScaleManifestError("cannot read solid reanalysis JSON") from error
    timing_available = False
    if use_gnu_time and time_log.is_file():
        timing = parse_gnu_time(time_log.read_text(encoding="utf-8", errors="replace"))
        if timing["elapsed_wall_seconds"] is not None:
            measurements["fixed_design_process_seconds"] = timing["elapsed_wall_seconds"]
            measurements["elapsed_wall_seconds"] = timing["elapsed_wall_seconds"]
            manifest["unavailable_metrics"].pop("fixed_design_process_seconds", None)
            manifest["unavailable_metrics"].pop("elapsed_wall_seconds", None)
            timing_available = True
        if timing["peak_host_rss_bytes"] is not None:
            measurements["peak_host_rss_bytes"] = timing["peak_host_rss_bytes"]
            manifest["unavailable_metrics"].pop("peak_host_rss_bytes", None)
    manifest["artifacts"].update({
        "solid_profile": str(profile_file),
        "solid_reanalysis": str(response_path),
        "runner_stdout": str(stdout_path),
        "runner_stderr": str(stderr_path),
    })
    if use_gnu_time and time_log.is_file():
        manifest["artifacts"]["gnu_time_report"] = str(time_log)
    for name, path in (("solid_profile", profile_file), ("solid_reanalysis", response_path),
                       ("runner_stdout", stdout_path), ("runner_stderr", stderr_path),
                       ("gnu_time_report", time_log)):
        if path.is_file():
            measurements["artifact_bytes"][name] = path.stat().st_size
    manifest["execution"] = {
        "stage": "fixed_design_solve",
        "command": wrapped_command,
        "application_executable": str(executable_path),
        "application_sha256": _sha256(executable_path),
        "gnu_time_executable": str(time_executable) if use_gnu_time else None,
        "started_utc": started_utc,
        "finished_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "exit_code": result.returncode,
        "app_wall_scope": "Whole solid reanalysis app process: startup, setup, solve, and JSON output.",
        "runner_wall_scope": "perf_counter around the wrapped solid reanalysis process.",
    }
    manifest["status"] = "fixed_design_completed" if (
        result.returncode == 0 and response_path.is_file()
        and measurements["fixed_design"] is not None
    ) else "failed"
    if manifest["status"] == "failed":
        manifest["execution"]["artifact_error"] = (
            "solid reanalysis exited nonzero or omitted valid response JSON"
        )
    if not timing_available:
        manifest["unavailable_metrics"]["fixed_design_process_seconds"] = (
            "GNU time did not provide whole-process elapsed time."
        )
    if measurements["peak_host_rss_bytes"] is None:
        manifest["unavailable_metrics"]["peak_host_rss_bytes"] = (
            "GNU time did not provide peak host RSS."
        )
    return manifest


def main():
    parser = argparse.ArgumentParser(prog="scale-runner")
    commands = parser.add_subparsers(dest="command", required=True)
    create = commands.add_parser("create", help="create a planned scale manifest")
    create.add_argument("case")
    create.add_argument("--run-id", required=True)
    create.add_argument("--tier", choices=sorted(TIERS), required=True)
    create.add_argument("--output-cadence", choices=("optimization_only", "normal"),
                        default="normal")
    create.add_argument("--output", required=True)
    collect = commands.add_parser("collect", help="collect measurements from existing artifacts")
    collect.add_argument("manifest")
    collect.add_argument("--resolved")
    collect.add_argument("--history")
    collect.add_argument("--linear-solve-history")
    collect.add_argument("--optimization-summary")
    collect.add_argument("--gnu-time-log", help="path to GNU time -v output")
    collect.add_argument("--artifact", action="append", default=[], metavar="NAME=PATH")
    collect.add_argument("--output", required=True)
    run = commands.add_parser("run", help="run a case and collect its scale manifest")
    run.add_argument("case")
    run.add_argument("--executable", required=True)
    run.add_argument("--run-id", required=True)
    run.add_argument("--tier", choices=sorted(TIERS), required=True)
    run.add_argument("--output-dir", required=True)
    run.add_argument("--output-cadence", choices=("optimization_only", "normal"),
                     default="normal")
    run.add_argument("--gnu-time", help="GNU time executable; defaults to /usr/bin/time")
    run.add_argument("--checkpoint-file", help="write a versioned optimization checkpoint")
    run.add_argument("--resume-from", help="resume from a compatible checkpoint")
    run.add_argument("--checkpoint-every", type=int, default=1)
    run.add_argument("--manifest-output", required=True)
    fixed = commands.add_parser("fixed-design", help="run solid-only fixed-design reanalysis")
    fixed.add_argument("case")
    fixed.add_argument("profile")
    fixed.add_argument("--executable", required=True)
    fixed.add_argument("--run-id", required=True)
    fixed.add_argument("--tier", choices=sorted(TIERS), required=True)
    fixed.add_argument("--output-dir", required=True)
    fixed.add_argument("--gnu-time", help="GNU time executable; defaults to /usr/bin/time")
    fixed.add_argument("--manifest-output", required=True)
    args = parser.parse_args()
    try:
        if args.command == "create":
            result = create_manifest(args.case, args.run_id, args.tier, args.output_cadence)
            output_file = args.output
        elif args.command == "collect":
            manifest = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
            artifact_map = {}
            for item in args.artifact:
                if "=" not in item:
                    raise ScaleManifestError("--artifact must use NAME=PATH")
                name, value = item.split("=", 1)
                artifact_map[name] = value
            result = collect_manifest(manifest, args.resolved, args.history,
                                      args.gnu_time_log, artifact_map,
                                      args.linear_solve_history,
                                      args.optimization_summary)
            output_file = args.output
        elif args.command == "run":
            result = execute_scale_run(
                args.case, args.executable, args.run_id, args.tier,
                args.output_dir, args.output_cadence, args.gnu_time,
                args.checkpoint_file, args.resume_from, args.checkpoint_every,
            )
            output_file = args.manifest_output
        else:
            result = execute_fixed_design_run(
                args.case, args.profile, args.executable, args.run_id, args.tier,
                args.output_dir, args.gnu_time,
            )
            output_file = args.manifest_output
        Path(output_file).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n",
                                     encoding="utf-8")
    except (CaseConfigError, OSError, json.JSONDecodeError, ScaleManifestError) as error:
        parser.error(str(error))
    return 0 if result["status"] != "failed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
