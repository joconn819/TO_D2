#!/usr/bin/env python3
"""Exercise the true-notch stress case through the application runner."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        subprocess.run([sys.executable, str(ROOT / 'tools/topd2.py'), 'run',
                        str(ROOT / 'cases/l-bracket-20x20-ks-stress.json'),
                        '--executable', args.executable, '--output-dir', directory],
                       check=True, stdout=subprocess.DEVNULL)
        prefix = Path(directory) / 'l-bracket-20x20-ks-stress'
        result = json.loads(Path(str(prefix) + '.optimization.json').read_text())
        with Path(str(prefix) + '.history.csv').open() as stream:
            history = list(csv.DictReader(stream))
        assert len(history) == 101
        assert result['active_cells'] == 256
        assert abs(result['initial_ks_von_mises_stress'] - 30.66917449675) < 1e-8
        assert result['final_ks_von_mises_stress'] <= 1.001 * 36.12232646005773
        assert result['final_active_volume_fraction'] <= .401
        assert result['final_compliance'] < result['initial_compliance']
        assert result['relative_solve_residual'] < 1e-8
        assert float(history[-1]['ks_von_mises_stress']) == result['final_ks_von_mises_stress']


if __name__ == '__main__':
    main()
