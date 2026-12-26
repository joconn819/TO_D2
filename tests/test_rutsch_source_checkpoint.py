"""Check design checkpoint recovery without a source-grid solve."""
import json
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
import rutsch_source_local_descent as descent


class SmallPilot:
    ns, nstress, nd = 2, 0, 1

    def __init__(self, *args):
        pass

    def evaluate(self, x, *args):
        return 0., np.array([-1.]), dict(volume=float(x.mean()),
                                        stress_utilization=0., displacement_utilization=0.,
                                        maximum_violation=0.)


def linearize(pilot, x, *args):
    return np.ones(2), np.empty((0, 2)), np.empty(0), pilot.evaluate(x)[2]


def main():
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        seed, checkpoint = root / "seed.json", root / "checkpoint.json"
        seed.write_text(json.dumps(dict(grid=[200, 200], stiffness_floor=0.,
                                        padding="active", design=[.8, .9])))
        with patch.object(descent, "Pilot", SmallPilot), patch.object(descent, "linearize", linearize):
            result = descent.run(seed, padding="active", max_evaluations=16,
                                 checkpoint_file=checkpoint)
            saved = json.loads(checkpoint.read_text())
            assert saved["stop_reason"] == "checkpoint"
            assert saved["design"] == result["design"] and saved["volume"] < .85
            resumed = descent.run(checkpoint, padding="active", max_evaluations=16)
            assert resumed["volume"] < saved["volume"]


if __name__ == "__main__":
    main()
