import json
import math
import sys
from pathlib import Path


def main(output_prefix, manifest_path):
    prefix = Path(output_prefix)
    resolved = json.loads(
        Path(str(prefix) + ".resolved.json").read_text(encoding="utf-8")
    )
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    setup = manifest["reference"]
    reference = manifest["reference_result"]
    tolerances = manifest["comparison_tolerances"]
    nx, ny = setup["mesh_elements"]
    assert resolved["benchmark"] == "mbb_half"
    assert resolved["mesh"]["nx"] == nx and resolved["mesh"]["ny"] == ny
    assert resolved["optimization"]["volume_fraction"] == setup["volume_fraction"]
    assert resolved["optimization"]["penalty"] == setup["simp_penalty"]
    assert resolved["optimization"]["minimum_density"] == (
        setup["minimum_design_density"]
    )
    assert resolved["optimization"]["minimum_stiffness_ratio"] == (
        setup["minimum_stiffness_ratio"]
    )
    # The Top88 oracle expresses r_min in cell widths.  The application stores
    # a physical radius, so derive the matching physical value from the
    # vertical cell size (the benchmark meshes have square cells).
    physical_filter_radius = (
        resolved["mesh"]["height"] / ny * setup["filter_radius_elements"]
    )
    assert math.isclose(
        resolved["optimization"]["filter_radius"],
        physical_filter_radius,
        rel_tol=1e-12,
        abs_tol=1e-14,
    )
    assert resolved["optimization"]["change_tolerance"] == (
        setup["maximum_design_change"]
    )
    assert resolved["optimization"]["iterations"] == (
        setup["maximum_iterations"]
    )
    rows = Path(str(prefix) + ".csv").read_text(encoding="utf-8").splitlines()
    final = rows[-1].split(",")
    iterations = int(final[0])
    compliance = float(final[1])
    volume_fraction = float(final[2])
    change = float(final[3])

    assert math.isfinite(compliance) and compliance > 0.0
    assert abs(compliance / reference["compliance"] - 1.0) <= (
        tolerances["compliance_relative"]
    )
    assert abs(volume_fraction - reference["volume_fraction"]) <= (
        tolerances["volume_fraction_absolute"]
    )
    assert change <= manifest["reference"]["maximum_design_change"]
    assert abs(iterations - reference["iterations"]) <= (
        tolerances["iterations_absolute"]
    )


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: check_mbb_reference.py OUTPUT_PREFIX MANIFEST")
    main(sys.argv[1], sys.argv[2])
