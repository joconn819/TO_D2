"""Check named Gmsh region roles independently from material names."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'tools'))
from case_config import CaseConfigError, load_case, structured_design_domain_identity
from generate_l_bracket_mesh import generate
from refine_bracket_regions import transfer
from case_config import bracket_filtered_volume


class BracketRegionTests(unittest.TestCase):
    fixture = ROOT/'cases/l-bracket-40x40-design-regions.json'

    def test_mesh_and_assignment(self):
        case = load_case(self.fixture)
        mesh = case['mesh']
        self.assertEqual((self.fixture.parent/mesh['file']).read_text(),
                         generate(40, 40, .4, .05, regions=True))
        self.assertEqual([r['physical_id'] for r in mesh['gmsh_elastic_materials']], [4, 6])
        self.assertEqual([mesh['domain_role_codes_yx'].count(i) for i in range(3)],
                         [990, 18, 576+16])
        self.assertEqual(structured_design_domain_identity(case, self.fixture)[1], 990)

    def test_nested_role_transfer_preserves_budget_and_checks_identity(self):
        case = load_case(self.fixture)
        identity, count, order = structured_design_domain_identity(case, self.fixture)
        target = ROOT/'cases/l-bracket-80x80-design-regions.json'
        refined = load_case(target)
        with tempfile.TemporaryDirectory() as tmp:
            raw = Path(tmp)/'raw.json'
            doc = dict(schema_version=1, dimension=2, effective_subdivisions=[40, 40],
                       design_domain_identity=identity, design_order=order, values=[.5]*count)
            raw.write_text(json.dumps(doc))
            result = transfer(self.fixture, raw, target)
            self.assertEqual(len(result['values']), 3960)
            self.assertAlmostEqual(bracket_filtered_volume(
                refined['mesh'], refined['optimization'], result['values']), .4)
            doc['values'] = [.3]*count
            raw.write_text(json.dumps(doc))
            self.assertEqual(transfer(self.fixture, raw, target)['values'], [.3]*3960)
            doc['design_domain_identity'] = 'wrong'
            raw.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, 'identity'):
                transfer(self.fixture, raw, target)

    def test_rejections(self):
        original = json.loads(self.fixture.read_text())
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder/'meshes').symlink_to(self.fixture.parent/'meshes', target_is_directory=True)
            path = folder/'case.json'
            for name in ('duplicate', 'unmapped', 'void_load', 'void_material', 'threshold',
                         'missing_material', 'unused_material', 'infeasible'):
                with self.subTest(name=name):
                    data = deepcopy(original)
                    regions = data['domain_regions']
                    if name == 'duplicate':
                        regions[-1]['physical_group'] = 'Foot'
                    elif name == 'unmapped':
                        regions.pop()
                    elif name == 'void_load':
                        regions[2]['role'] = 'nondesign_void'
                        regions[2].pop('material')
                        data['material_table'].pop('insert')
                    elif name == 'void_material':
                        regions[-1]['material'] = 'alloy'
                    elif name == 'threshold':
                        data['realization']['threshold'] = .001
                    elif name == 'missing_material':
                        regions[0]['material'] = 'unknown'
                    elif name == 'unused_material':
                        regions[0].pop('material')
                    elif name == 'infeasible':
                        data['optimization']['volume_fraction'] = .0011
                    path.write_text(json.dumps(data))
                    with self.assertRaises(CaseConfigError) as failure:
                        load_case(path)
                    if name == 'infeasible':
                        self.assertIn('infeasible', str(failure.exception))


if __name__ == '__main__':
    unittest.main()
