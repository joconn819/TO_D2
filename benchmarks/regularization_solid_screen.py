#!/usr/bin/env python3
"""Compare bounded phase-field schedules and thresholded elasticity solids."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def run(executable, backend):
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS='1', DEAL_II_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               KOKKOS_NUM_THREADS='1')
    env['LD_LIBRARY_PATH'] = '/home/justin/.local/cuda-13.3/lib64:' + env.get('LD_LIBRARY_PATH', '')
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for dim in (2, 3):
            mesh = dict(type='generated_rectangle' if dim == 2 else 'generated_box',
                        nx=24 if dim == 2 else 12, ny=12 if dim == 2 else 6,
                        width=2., height=1.)
            load = dict(vertical_traction=-1., patch=dict(center_y=.5, width_y=.2))
            attachments = [
                dict(name='support', kind='support', side='left', start=0, end=11),
                dict(name='load', kind='load', side='right', start=5, end=6)]
            if dim == 3:
                mesh.update(nz=6, depth=1.)
                load['patch'].update(center_z=.5, width_z=.2)
                attachments = [
                    dict(name='support', kind='support', face='x_min',
                         ranges=dict(y=[0., 1.], z=[0., 1.])),
                    dict(name='load', kind='load', face='x_max',
                         ranges=dict(y=[.4, .6], z=[.4, .6]))]
            for treatment in ('low', 'high', 'linear'):
                name = f'phase-field-{dim}d-{treatment}'
                opt = dict(iterations=20, volume_fraction=.4, filter_radius=.2,
                           change_tolerance=0., regularization_type='phase_field',
                           regularization_weight=.03 if treatment == 'high' else .01,
                           regularization_length_scale=.2)
                if treatment == 'linear':
                    opt.update(regularization_weight_final=.03,
                               regularization_continuation_iterations=10)
                case = dict(name=name, physics='elasticity', benchmark='cantilever',
                            dimension=dim, mesh=mesh, load=load, optimizer='OC',
                            optimization=opt, backend=backend,
                            realization=dict(enabled=True, threshold=.5, units='m',
                                             extrusion_thickness=.05, attachments=attachments))
                path, out = root/(name+'.json'), root/name
                path.write_text(json.dumps(case))
                process = subprocess.run(['python3', str(ROOT/'tools/topd2.py'), 'run', str(path),
                    '--executable', str(executable.resolve()), '--output-dir', str(out)],
                    env=env, capture_output=True, text=True, timeout=60)
                history_path = out/(name+'.csv')
                if not history_path.exists():
                    raise RuntimeError(f'{name} optimization failed: {process.stderr[-1000:]}')
                with history_path.open() as stream:
                    history = list(csv.DictReader(stream))
                final = history[-1]
                row = dict(dimension=dim, treatment=treatment, updates=int(final['iteration']),
                           objective=float(final['compliance']),
                           gray_fraction=float(final['gray_fraction']),
                           volume_fraction=float(final['volume_fraction']),
                           max_design_change=float(final['max_design_change']),
                           regularization_weight=float(final['regularization_weight']),
                           realization_exit_code=process.returncode)
                solid = out/(name+'.reanalysis.json')
                record = out/(name+'.realization.json')
                if process.returncode == 0 and not (solid.exists() and record.exists()):
                    raise RuntimeError(f'{name} completed without solid reanalysis artifacts')
                if solid.exists():
                    row['solid_reanalysis'] = json.loads(solid.read_text())
                if record.exists():
                    geometry = json.loads(record.read_text())
                    row['geometry'] = geometry['geometry']
                    row['validation'] = geometry['validation']
                if process.returncode:
                    row['realization_error'] = process.stderr[-1000:].strip()
                rows.append(row)
    return dict(backend=backend, iteration_budget=20, results=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--backend', choices=('serial', 'cuda'), required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.executable, args.backend), indent=2)+'\n')
