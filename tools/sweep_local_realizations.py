#!/usr/bin/env python3
"""Check thresholded solids from saved local-policy density fields."""
import argparse
import json
from pathlib import Path
import tempfile

from compare_local_policies import case_attachments
from realization_pipeline import realize_vtu_to_solid
from voxel_realization import realize_vtu_to_voxel_solid


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--thresholds", type=float, nargs="+", required=True)
    args = parser.parse_args()
    if any(not 0 <= value <= 1 for value in args.thresholds):
        parser.error("thresholds must be in [0, 1]")
    case = json.loads(args.case.read_text())
    records = []
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        for threshold in args.thresholds:
            policies, masks = {}, {}
            for policy in ("coarse", "local", "hp", "uniform", "p"):
                name = case["name"] + "-" + policy
                try:
                    if "nz" in case["mesh"]:
                        mask_path = root / "mask.bin"
                        result = realize_vtu_to_voxel_solid(
                            args.results / (name + ".vtu"), stl_path=root / "solid.stl",
                            record_path=root / "record.json", mask_path=mask_path,
                            source_run_id=name, units="model_length", threshold=threshold,
                            attachments=case_attachments(case))
                        geometry = result.record["geometry"]
                        policies[policy] = dict(valid=True, volume=geometry["enclosed_volume"],
                                                attachment_added_cells=geometry["attachment_added_voxel_count"])
                        masks[policy] = {i for i, kept in enumerate(mask_path.read_bytes()) if kept}
                    else:
                        result = realize_vtu_to_solid(
                            args.results / (name + ".vtu"), profile_path=root / "profile.json",
                            stl_path=root / "solid.stl", record_path=root / "record.json",
                            source_run_id=name, units="model_length", threshold=threshold,
                            thickness=.05*case["mesh"]["height"],
                            attachments=case_attachments(case), physics=case["physics"])
                        policies[policy] = dict(valid=True, area=result.profile.area,
                                                attachment_added_cells=result.attachments.added_cells)
                        masks[policy] = {(i, j) for j, row in enumerate(result.profile.mask)
                                         for i, kept in enumerate(row) if kept}
                except ValueError as error:
                    policies[policy] = dict(valid=False, reason=str(error))
            overlap = {policy: len(mask & masks["uniform"]) / len(mask | masks["uniform"])
                       for policy, mask in masks.items() if "uniform" in masks}
            records.append(dict(threshold=threshold, policies=policies,
                                overlap_with_uniform=overlap))
    (args.results / "threshold-sweep.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
