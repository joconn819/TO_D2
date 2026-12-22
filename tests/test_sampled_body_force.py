import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'tools'))
from case_config import CaseConfigError, load_body_force_grid, load_case


class SampledBodyForceTests(unittest.TestCase):
    def test_valid_fixture(self):
        case = load_case(ROOT/'cases/elasticity-sampled-body-force-2d.json')
        self.assertEqual(case['load']['vertical_traction'], 0.)
        case = load_case(ROOT/'cases/elasticity-sampled-body-force-3d.json')
        self.assertEqual(case['mesh']['effective_subdivisions'], [8, 4, 4])

    def test_imported_piecewise_force_alignment(self):
        fixture = ROOT/'cases/l-bracket-piecewise-body-force-2d.json'
        case = load_case(fixture)
        self.assertEqual(case['mesh']['effective_subdivisions'], [20, 20])
        grid = json.loads((fixture.parent/case['load']['sampled_body_force']).read_text())
        self.assertEqual((grid['nx'], grid['ny']), (5, 3))
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder/'meshes').symlink_to(fixture.parent/'meshes', target_is_directory=True)
            data = json.loads(fixture.read_text())
            data['load']['sampled_body_force'] = 'grid.json'
            (folder/'case.json').write_text(json.dumps(data))
            grid.update(nx=4, values=grid['values'][:12])
            (folder/'grid.json').write_text(json.dumps(grid))
            with self.assertRaisesRegex(CaseConfigError, 'aligned with mesh faces'):
                load_case(folder/'case.json')

    def test_invalid_grids(self):
        grid = json.loads((ROOT/'cases/loads/cantilever-body-force-2d.json').read_text())
        mesh = dict(origin=[1., -.5], width=2., height=1., effective_subdivisions=[8, 4])
        with tempfile.TemporaryDirectory() as tmp:
            case = Path(tmp)/'case.json'
            path = Path(tmp)/'force.json'
            for key, value in [('frame', 'local'), ('units', ''), ('interpolation', 'nearest'),
                               ('lower', [0., 0.]), ('nx', 4), ('values', [[0., float('nan')]])]:
                with self.subTest(key=key):
                    path.write_text(json.dumps(dict(grid, **{key: value})))
                    with self.assertRaises(CaseConfigError):
                        load_body_force_grid('force.json', case, mesh)
            with self.assertRaises(CaseConfigError):
                load_body_force_grid(str(path), case, mesh)

    def test_3d_requires_trilinear_aligned_vectors(self):
        grid = json.loads((ROOT/'cases/loads/cantilever-body-force-3d.json').read_text())
        mesh = dict(origin=[0., 0., 0.], width=2., height=1., depth=1.,
                    effective_subdivisions=[8, 4, 4])
        with tempfile.TemporaryDirectory() as tmp:
            case = Path(tmp)/'case.json'
            path = Path(tmp)/'force.json'
            for key, value in [('interpolation', 'bilinear'), ('nz', 4),
                               ('upper', [2., 1., 2.]), ('values', [[1., 2.]])]:
                with self.subTest(key=key):
                    path.write_text(json.dumps(dict(grid, **{key: value})))
                    with self.assertRaises(CaseConfigError):
                        load_body_force_grid('force.json', case, mesh)


if __name__ == '__main__':
    unittest.main()
