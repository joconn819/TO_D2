import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import CaseConfigError, _resolve_case_components, load_case


class ComponentTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / "parts").mkdir()
        self.case = self.root / "case.json"

    def component(self, name, section, values):
        (self.root / "parts" / name).write_text(json.dumps(
            {"section": section, "values": values}), encoding="utf-8")
        return "parts/" + name

    def test_nested_override_and_path_rebase(self):
        ref = self.component("load.json", "load", {
            "sampled_source": "source.csv", "sink": {"center_y": 0.5, "width_y": 0.2},
            "cases": [1, 2]})
        result = _resolve_case_components({
            "components": [ref], "load": {"sink": {"width_y": 0.4}, "cases": [3]}
        }, self.case)
        self.assertEqual(result["load"]["sampled_source"], "parts/source.csv")
        self.assertEqual(result["load"]["sink"], {"center_y": 0.5, "width_y": 0.4})
        self.assertEqual(result["load"]["cases"], [3])
        self.assertNotIn("components", result)

    def test_invalid_references(self):
        ref = self.component("material.json", "material", {})
        for references in ([ref, ref], ["missing.json"], ["/absolute.json"], "bad", [""]):
            with self.subTest(references=references), self.assertRaises(CaseConfigError):
                _resolve_case_components({"components": references}, self.case)

    def test_invalid_section_and_absolute_asset(self):
        bad = self.component("bad.json", "unknown", {})
        absolute = self.component("mesh.json", "mesh", {"file": "/mesh.msh"})
        for ref in (bad, absolute):
            with self.subTest(ref=ref), self.assertRaises(CaseConfigError):
                _resolve_case_components({"components": [ref]}, self.case)

    def test_templates_resolve(self):
        for name, physics in (("heat-volume-to-sink-2d", "heat"),
                              ("elasticity-cantilever-2d", "elasticity")):
            with self.subTest(name=name):
                case = load_case(ROOT / "cases" / "templates" / (name + ".json"))
                self.assertEqual(case["physics"], physics)
                self.assertEqual(case["mesh"]["effective_subdivisions"], [40, 20])
                self.assertEqual(case["optimization"]["iterations"], 5)
                self.assertNotIn("components", case)

    def test_response_and_constraint_template_matches_explicit_case(self):
        name = "elasticity-displacement-constraint-2d.json"
        template = ROOT / "cases/templates" / name
        explicit = ROOT / "cases" / name
        self.assertEqual(load_case(template), load_case(explicit))
        reports = []
        for path in (template, explicit):
            output = subprocess.check_output([
                sys.executable, str(ROOT / "tools/topd2.py"), "validate",
                str(path), "--explain"], text=True)
            reports.append(json.loads(output))
        self.assertEqual(reports[0], reports[1])
        self.assertEqual(reports[0]["model"]["selected"]["constraints"],
                         ["displacement_projection"])


if __name__ == "__main__":
    unittest.main()
