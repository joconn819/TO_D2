#!/usr/bin/env python3
"""Check the native 3D L-bracket pilot CLI and its output fields."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        prefix = Path(directory) / 'pilot'
        output = subprocess.check_output([
            args.executable, '--l-bracket-stress-3d-pilot', str(prefix),
            '--nx', '20', '--nz', '2', '--iterations', '20',
            '--move-limit', '.02', '--stress-upper-bound', '178.3360513522775',
            '--stress-scale', '145.1995745762679'], text=True)
        result = json.loads(output)
        with Path(str(prefix) + '.history.csv').open() as stream:
            history = list(csv.DictReader(stream))
        with Path(str(prefix) + '.density.csv').open() as stream:
            density = list(csv.DictReader(stream))
        assert result['iterations'] == 20 and len(history) == 21
        assert len(density) == 512 and result['sample_count'] == 3616
        assert abs(result['initial_ks_von_mises_stress'] - 149.296136437) < 1e-7
        assert result['normalized_stress_residual'] <= 1e-6
        assert result['volume_fraction'] <= .400000001
        assert result['final_compliance'] < result['initial_compliance']
        assert result['relative_residual'] < 1e-8
        assert abs(float(history[-1]['ks_von_mises_stress']) -
                   result['final_ks_von_mises_stress']) < 1e-12


if __name__ == '__main__':
    main()
