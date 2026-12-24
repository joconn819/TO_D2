"""Unit tests for the production portable operator profile checker."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from check_portable_case_profile import check  # noqa: E402

PHASES = ("setup", "coefficients", "solve", "energy")
PROFILE_ROOT = (
    ROOT / "docs/assets/data/portable-production-profile-20261220"
)


def region(calls=1, seconds=0.01, h2d_bytes=1024, d2h_bytes=0):
    return {
        "calls": calls,
        "host_region_seconds": seconds,
        "h2d_bytes": h2d_bytes,
        "d2h_bytes": d2h_bytes,
        "h2d_calls": 1 if h2d_bytes else 0,
        "d2h_calls": 1 if d2h_bytes else 0,
    }


def profile(physics="heat", **overrides):
    """Synthetic profile with a resident solve region and non-zero setup H2D."""
    data = {"outside": region(calls=0, seconds=0.0, h2d_bytes=64, d2h_bytes=64)}
    data[f"topd2.{physics}.setup"] = region(calls=3, h2d_bytes=4096)
    data[f"topd2.{physics}.coefficients"] = region(calls=3, h2d_bytes=256)
    data[f"topd2.{physics}.energy"] = region(calls=3, h2d_bytes=0, d2h_bytes=256)
    data[f"topd2.{physics}.solve"] = region(calls=3, h2d_bytes=512, d2h_bytes=0)
    for suffix, row in overrides.items():
        prefix = f"topd2.{physics}."
        key = prefix + suffix if not suffix.startswith("topd2.") else suffix
        if row is None:
            data.pop(key, None)
        else:
            data[key] = row
    return data


class PortableCaseProfileTests(unittest.TestCase):
    def write(self, data):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        path = Path(directory.name) / "profile.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        return path

    def test_resident_solve_profile_is_accepted(self):
        data = profile()
        self.assertEqual(check(self.write(data), "heat", True), data)

    def test_setup_reuse_count(self):
        path = self.write(profile("elasticity", setup=region(calls=1)))
        check(path, "elasticity", False, expected_setup_calls=1)
        with self.assertRaisesRegex(ValueError, "unexpected operator setup count"):
            check(path, "elasticity", False, expected_setup_calls=3)

    def test_stress_ks_reuses_mask(self):
        data = profile("elasticity")
        data["outside"] = region(calls=0, seconds=0, h2d_bytes=0)
        data["topd2.elasticity.stress_ks"] = region(calls=3, h2d_bytes=4096, d2h_bytes=768)
        check(self.write(data), "elasticity", True, require_stress_ks=True)
        data["topd2.elasticity.stress_ks"]["h2d_calls"] = 3
        with self.assertRaisesRegex(ValueError, "mask must be reused"):
            check(self.write(data), "elasticity", True, require_stress_ks=True)
        data["topd2.elasticity.stress_ks"]["h2d_calls"] = 1
        data["outside"]["h2d_bytes"] = 4096
        with self.assertRaisesRegex(ValueError, "outside operator regions"):
            check(self.write(data), "elasticity", True, require_stress_ks=True)

    def test_outside_transfer_guard(self):
        path = self.write(profile())
        with self.assertRaisesRegex(ValueError, "outside operator regions"):
            check(path, "heat", True, require_no_outside_d2h=True)
        data = profile()
        data["outside"]["d2h_bytes"] = 0
        data["outside"]["d2h_calls"] = 0
        check(self.write(data), "heat", True, require_no_outside_d2h=True)

    def test_solve_d2h_is_rejected_only_when_residency_required(self):
        path = self.write(profile(solve=region(calls=3, h2d_bytes=512, d2h_bytes=512)))
        self.assertEqual(check(path, "heat", False)["topd2.heat.solve"]["d2h_bytes"], 512)
        with self.assertRaisesRegex(ValueError, "unexpected device-to-host transfer during solve"):
            check(path, "heat", True)

    def test_solve_requires_a_right_hand_side_transfer(self):
        path = self.write(profile(solve=region(calls=3, h2d_bytes=0)))
        with self.assertRaisesRegex(ValueError, "expected CUDA right-hand-side transfers"):
            check(path, "heat", False)

    def test_missing_phase_is_reported_as_missing_key(self):
        for phase in PHASES:
            with self.subTest(phase=phase):
                data = profile()
                del data[f"topd2.heat.{phase}"]
                with self.assertRaises(KeyError):
                    check(self.write(data), "heat", False)

    def test_physics_prefix_must_match_the_selected_physics(self):
        with self.assertRaises(KeyError):
            check(self.write(profile("elasticity")), "heat", False)

    def test_phase_with_no_calls_or_negative_time_is_invalid(self):
        for field, value in (("calls", 0), ("host_region_seconds", -0.1)):
            for phase in PHASES:
                with self.subTest(phase=phase, field=field):
                    bad = profile()["topd2.heat." + phase]
                    bad[field] = value
                    path = self.write(profile(**{phase: bad}))
                    with self.assertRaisesRegex(ValueError, f"invalid {phase} region"):
                        check(path, "heat", False)

    def test_negative_copy_counters_are_invalid(self):
        keys = ("h2d_bytes", "d2h_bytes", "h2d_calls", "d2h_calls")
        for key in keys:
            with self.subTest(key=key):
                bad = profile()["topd2.heat.setup"]
                bad[key] = -1
                path = self.write(profile(setup=bad))
                with self.assertRaisesRegex(ValueError, "invalid setup copy count"):
                    check(path, "heat", False)

    def test_cli_exit_status_distinguishes_resident_and_host_round_trip(self):
        script = str(ROOT / "tools/check_portable_case_profile.py")
        resident = self.write(profile())
        round_trip = self.write(
            profile(solve=region(calls=3, h2d_bytes=512, d2h_bytes=512))
        )
        ok = subprocess.run(
            [sys.executable, script, str(resident), "--physics", "heat", "--require-resident"],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(ok.returncode, 0, ok.stderr)
        self.assertEqual(json.loads(ok.stdout)["topd2.heat.solve"]["d2h_bytes"], 0)
        failed = subprocess.run(
            [sys.executable, script, str(round_trip), "--physics", "heat", "--require-resident"],
            capture_output=True, text=True, check=False,
        )
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn("unexpected device-to-host transfer during solve", failed.stderr)
        allowed = subprocess.run(
            [sys.executable, script, str(round_trip), "--physics", "heat"],
            capture_output=True, text=True, check=False,
        )
        self.assertEqual(allowed.returncode, 0, allowed.stderr)

    def test_archived_profiles_have_the_expected_residency(self):
        after = PROFILE_ROOT / "after"
        before = PROFILE_ROOT / "before"
        if not after.is_dir() or not before.is_dir():
            self.skipTest("archived production profile fixtures are absent")
        for name, physics in (
            ("resident-profile-heat-2d.json", "heat"),
            ("resident-profile-heat-3d.json", "heat"),
        ):
            data = check(after / name, physics, True)
            self.assertEqual(data[f"topd2.{physics}.solve"]["d2h_bytes"], 0)
            self.assertGreater(data[f"topd2.{physics}.solve"]["h2d_bytes"], 0)
        for name, physics, expected_d2h in (
            ("profile-heat-2d-cuda.json", "heat", 19992),
            ("profile-elasticity-2d-cuda.json", "elasticity", 28512),
            ("profile-elasticity-3d-cuda.json", "elasticity", 128304),
        ):
            path = before / name
            self.assertEqual(check(path, physics, False)[f"topd2.{physics}.solve"]["d2h_bytes"],
                             expected_d2h)
            with self.assertRaisesRegex(ValueError, "unexpected device-to-host transfer"):
                check(path, physics, True)


if __name__ == "__main__":
    unittest.main()
