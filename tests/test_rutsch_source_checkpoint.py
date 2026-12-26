"""Check design checkpoint recovery without a source-grid solve."""
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
import rutsch_source_local_descent as descent
import rutsch_source_barrier as barrier
import rutsch_source_al_refined as augmented
from rutsch_local_linearization import linearize as local_linearize
from rutsch_refined_state import RefinedPilot
from check_rutsch_local_kkt import fit_maximum


class SmallPilot:
    ns, nstress, nd = 2, 0, 1

    def __init__(self, *args):
        self.stress_limit = 70.
        self.displacement_limit = .003

    def evaluate(self, x, *args):
        return 0., np.array([-1.]), dict(volume=float(x.mean()),
                                        stress_utilization=0., displacement_utilization=0.,
                                        maximum_violation=0.)


def linearize(pilot, x, *args):
    return np.ones(2), np.empty((0, 2)), np.empty(0), pilot.evaluate(x)[2]


def main():
    z = fit_maximum(np.array([.5, .5]), 0., np.array([1., -1.]),
                    np.array([[-1.], [1.]]), np.array([0.]), np.array([0.]))
    assert abs(z[0]-1.) < 1e-6
    assert barrier.check_gradient(refined=True) < 2e-5
    pilot = RefinedPilot(20, 1e-5, "active")
    x = .65+.04*np.sin(.31*np.arange(pilot.ns))
    direction = np.cos(.37*np.arange(pilot.ns))
    zeros = np.zeros(pilot.nstress+pilot.nd)
    ones = np.ones_like(zeros)
    _, g, _ = pilot.evaluate(x, 5., zeros, ones, False)
    _, jac, selected, _ = local_linearize(pilot, x, 1e6)
    assert jac.dtype == selected.dtype == np.float64
    candidates = np.argsort(g)[-64:]
    indices = np.r_[candidates[candidates < pilot.nstress],
                    candidates[candidates >= pilot.nstress]]
    h = 1e-5
    plus = pilot.evaluate(x+h*direction, 5., zeros, ones, False)[1]
    minus = pilot.evaluate(x-h*direction, 5., zeros, ones, False)[1]
    finite = (plus[indices]-minus[indices])/(2*h)
    assert np.max(abs(jac @ direction-finite)/np.maximum(1., abs(finite))) < 2e-5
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
        def reject_changed_design(record):
            if record["design"][0] < .8:
                raise ValueError("independent mismatch")

        with patch.object(descent, "RefinedPilot", SmallPilot), \
             patch.object(descent, "linearize", linearize), \
             patch.object(descent, "check_data", reject_changed_design):
            guarded = descent.run(seed, padding="active", refined=True, max_evaluations=16)
            assert guarded["design"] == [.8, .9]
            assert any(a["reason"] == "independent_reassembly_failed" for a in guarded["attempts"])
        def evaluate(pilot, x, beta, multipliers, penalties, gradient=True, details=False):
            metrics = pilot_metrics = dict(volume=float(x.mean()), stress_utilization=0.,
                                           displacement_utilization=0., maximum_violation=0.)
            g = np.array([-1.])
            if details:
                return 0., np.ones(2)/2, g, pilot_metrics
            return 0., g, metrics

        def minimize(objective, x, **kwargs):
            objective(x)
            return SimpleNamespace(x=x, nit=0, message="test")

        output = root / "barrier.json"
        with patch.object(barrier, "Pilot", SmallPilot), \
             patch.object(barrier, "RefinedPilot", SmallPilot), \
             patch.object(SmallPilot, "evaluate", evaluate), \
             patch.object(barrier, "minimize", minimize):
            result = barrier.run(seed, output)
            progress = root / "barrier.json.progress.json"
            saved = json.loads(progress.read_text())
            assert saved["next_stage"] == len(result["history"]) == 5
            resumed = barrier.run(seed, output, resume_from=progress)
            assert resumed["design"] == result["design"]
            bounded = barrier.run(seed, output, refined=True, design_minimum=.85)
            saved = json.loads(progress.read_text())
            assert saved["design_minimum"] == .85
            assert min(saved["design"]) >= .85
            try:
                barrier.run(seed, output, resume_from=progress, refined=True)
            except ValueError as error:
                assert "identity mismatch" in str(error)
            else:
                raise AssertionError("accepted a different design bound")
        def al_evaluate(pilot, x, beta, multipliers, penalties, gradient=True):
            metrics = dict(volume=float(x.mean()), stress_utilization=0.,
                           displacement_utilization=0., maximum_violation=0.)
            return (0., np.zeros_like(x)) if gradient else (0., np.array([-1.]), metrics)

        def al_minimize(objective, x, **kwargs):
            objective(x)
            return SimpleNamespace(x=x, nit=0, message="test")

        audit = root / "audit.json"
        audit.write_text(json.dumps(dict(objective_gradient_scale=1., active_tolerance=.001,
                                         fitted_multipliers=[], volume=.85)))
        with patch.object(augmented, "RefinedPilot", SmallPilot), \
             patch.object(SmallPilot, "evaluate", al_evaluate), \
             patch.object(augmented, "check_data"), patch.object(augmented, "minimize", al_minimize):
            result = augmented.run(seed, audit, root / "al.json")
            assert result["stop_reason"] == "kkt_tolerance"


if __name__ == "__main__":
    main()
