#!/usr/bin/env python3
"""Exercise the true-notch stress case through the application runner."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]



def check_compliance(executable, directory):
    case = json.loads((ROOT / 'cases/l-bracket-40x40-realization.json').read_text())
    case['mesh']['file'] = os.path.relpath(ROOT / 'cases' / case['mesh']['file'], directory)
    case['realization']['enabled'] = False
    case['optimization']['iterations'] = 4
    for tolerance, count, reason in ((.3, 1, 'change_tolerance'), (0., 4, 'iteration_limit')):
        case['name'] = f'change-{count}'
        case['optimization']['change_tolerance'] = tolerance
        path = directory / (case['name'] + '.json')
        path.write_text(json.dumps(case))
        subprocess.run([sys.executable, str(ROOT / 'tools/topd2.py'), 'run', str(path),
                        '--executable', executable, '--output-dir', directory],
                       check=True, stdout=subprocess.DEVNULL, timeout=60)
        result = json.loads(path.with_suffix('.optimization.json').read_text())
        assert (result['iterations'], result['stop_reason']) == (count, reason)
        with path.with_suffix('.history.csv').open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == count + 1
        # The objective uses the full budget here. A raw-area gradient
        # misses the target from the very first filtered MMA update.
        assert all(abs(float(row['volume_fraction']) - .4) < 1e-9 for row in rows)


def check_force_grid(executable, directory):
    # Bypass the case inspector to exercise the imported-cell vertex checks.
    grid = json.loads((ROOT / 'cases/loads/l-bracket-piecewise-body-force-2d.json').read_text())
    path = directory / 'grid.json'
    command = [executable, '--gmsh-elasticity-optimize',
               str(ROOT / 'cases/meshes/l-bracket-20x20.msh'),
               '--clamp-boundary-physical-id', '1', '--load-boundary-physical-id', '2',
               '--linear-solver', 'SparseDirectUMFPACK', '--iterations', '0',
               '--gmsh-body-force-file', str(path)]
    for change, message in (({}, None), ({'nx': 4, 'values': grid['values'][:12]}, 'align'),
                            ({'lower': [.0001, 0.]}, 'outside body-force bounds'),
                            ({'ny': 0}, 'finite bilinear grid')):
        path.write_text(json.dumps(dict(grid, **change)))
        result = subprocess.run(command, capture_output=True, text=True, timeout=30)
        if message is None:
            assert result.returncode == 0, result.stderr
        else:
            assert result.returncode and message in result.stderr, result.stderr


def check_regions(executable, directory):
    case = ROOT / 'cases/l-bracket-40x40-design-regions.json'
    raw = directory / 'raw.json'
    subprocess.run([sys.executable, str(ROOT / 'tools/topd2.py'), 'run', str(case),
                    '--executable', executable, '--output-dir', directory,
                    '--raw-design-output', raw], check=True, stdout=subprocess.DEVNULL,
                   timeout=90)
    prefix = directory / case.stem
    volumes = json.loads(prefix.with_suffix('.volumes.json').read_text())
    assert len(json.loads(raw.read_text())['values']) == volumes['design_cells'] == 990
    assert abs(volumes['design_material']-.2475) < 1e-9
    assert abs(volumes['total_material']-.25875) < 1e-9
    assert volumes['outside_domain_ersatz_density_volume'] == 0
    with prefix.with_suffix('.history.csv').open() as stream:
        assert all(abs(float(row['volume_fraction'])-.4) < 1e-9 for row in csv.DictReader(stream))
    summary = json.loads(prefix.with_suffix('.optimization.json').read_text())
    assert summary['stop_reason'] == 'change_tolerance'
    assert abs(summary['final_compliance']-128.63680259) < 1e-4
    assert summary['solid_reanalysis']['retained_cells'] == 420
    assert summary['solid_reanalysis']['relative_free_residual'] < 1e-8


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        subprocess.run([sys.executable, str(ROOT / 'tools/topd2.py'), 'run',
                        str(ROOT / 'cases/l-bracket-20x20-ks-stress.json'),
                        '--executable', args.executable, '--output-dir', directory],
                       check=True, stdout=subprocess.DEVNULL)
        check_compliance(args.executable, Path(directory))
        check_force_grid(args.executable, Path(directory))
        check_regions(args.executable, Path(directory))
        prefix = Path(directory) / 'l-bracket-20x20-ks-stress'
        result = json.loads(Path(str(prefix) + '.optimization.json').read_text())
        with Path(str(prefix) + '.history.csv').open() as stream:
            history = list(csv.DictReader(stream))
        assert len(history) == 101
        assert result['active_cells'] == 256
        assert abs(result['initial_ks_von_mises_stress'] - 27.26575981655) < 1e-8
        assert result['final_ks_von_mises_stress'] <= 1.001 * 32.71891177986164
        assert result['final_active_volume_fraction'] <= .401
        assert result['final_compliance'] < result['initial_compliance']
        assert result['relative_solve_residual'] < 1e-8
        assert float(history[-1]['ks_von_mises_stress']) == result['final_ks_von_mises_stress']


if __name__ == '__main__':
    main()
