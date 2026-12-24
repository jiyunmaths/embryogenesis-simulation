"""Register, run and assess the corrected remeshing comparison.

The output directory is created once; existing studies are never overwritten.
The assessment is a saved-data screen, not independent trajectory replay.
"""
import argparse
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
from pathlib import Path

import numpy as np
import scipy

import benchmarks.centroid_remesh_release_v2 as runner
from embryo.reporting import dumps_json, write_json

ROOT = Path(__file__).resolve().parents[1]
DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
PARENT = DATA/'centroid-remesh-release-v1'
PROTOCOL = ROOT/'docs/centroid_remesh_release_v2_protocol.json'
THREADS = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS')


def sha(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def inputs():
    # Include all local modules actually imported by the runner, including the
    # modules dynamically loaded by the budgeted vertex mechanics code.
    paths = set()
    for module in tuple(sys.modules.values()):
        name = getattr(module, '__file__', None)
        if name:
            path = Path(name).resolve()
            if path.is_file() and path.is_relative_to(ROOT):
                paths.add(path)
    paths.update([Path(__file__).resolve(), PROTOCOL,
                  ROOT/'docs/centroid_remesh_release_protocol.json',
                  ROOT/'tests/test_centroid_remesh_release_v2.py',
                  ROOT/'tests/test_centroid_remesh_v2_workflow.py',
                  PARENT/'registration_pins.json'])
    parent_pins = json.loads((PARENT/'registration_pins.json').read_text())
    paths.update((ROOT/key if not Path(key).is_absolute() else Path(key)) for key in parent_pins)
    for force, dens in ((4, (512, 1024)), (24, (1024, 2048))):
        for den in dens:
            p = PARENT/f'F{force}'/f'F{force}_dt{den}'
            paths.update(Path(str(p)+suffix) for suffix in ('.npz', '.json', '_remesh.json'))
    return sorted(paths, key=str)


def verify(out):
    reg = json.loads((out/'registration.json').read_text())
    mismatches = [name for name, expected in reg['sha256'].items()
                  if not Path(name).is_file() or sha(name) != expected]
    return mismatches


def register(out):
    paths = inputs()
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError(f'missing inputs: {missing}')
    parent_pins = json.loads((PARENT/'registration_pins.json').read_text())
    stale = []
    for name, expected in parent_pins.items():
        path = ROOT/name if not Path(name).is_absolute() else Path(name)
        if sha(path) != expected:
            stale.append(str(path))
    for force, dens in ((4, (512, 1024)), (24, (1024, 2048))):
        for den in dens:
            prefix = PARENT/f'F{force}'/f'F{force}_dt{den}'
            result = json.loads(Path(str(prefix)+'.json').read_text())
            if sha(str(prefix)+'.npz') != result['npz_sha256']:
                stale.append(str(prefix)+'.npz')
    if stale:
        raise RuntimeError(f'original v1 input/output hash mismatch: {stale}')
    if any(os.environ.get(k) != '1' for k in THREADS):
        raise RuntimeError('set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMBA_NUM_THREADS to 1')
    pins = {str(p): sha(p) for p in paths}
    out.mkdir(parents=True, exist_ok=False)
    write_json(out/'registration.json', dict(protocol=str(PROTOCOL), sha256=pins,
        runtime=dict(python=sys.executable, python_version=sys.version, platform=platform.platform(),
                     numpy=np.__version__, scipy=scipy.__version__, threads={k: os.environ[k] for k in THREADS},
                     launcher_address_space_limit=list(resource.getrlimit(resource.RLIMIT_AS)),
                     child_address_space_limit_bytes=6*2**30, priority='nice 19')))
    print(f'Registered {len(pins)} source and data pins at {out}', flush=True)


def run(out, force):
    if verify(out):
        raise RuntimeError('registration inputs changed before launch')
    if any(os.environ.get(k) != '1' for k in THREADS):
        raise RuntimeError('all registered thread counts must be 1')
    os.nice(19)
    manifest = out/f'workflow_F{force}.json'
    if manifest.exists() or (out/f'F{force}').exists():
        raise FileExistsError('refusing to overwrite a prior run')
    dens = ('512', '1024') if force == 4 else ('1024', '2048')
    cmd = [sys.executable, '-m', 'benchmarks.centroid_remesh_release_v2', '--output', str(out),
           '--loads', str(force), '--dens', *dens]
    child = subprocess.run(cmd, cwd=ROOT, check=False)
    mismatches = verify(out)
    files = sorted((out/f'F{force}').glob('*'))
    write_json(manifest, dict(command=cmd, exit_code=child.returncode, pins_changed=mismatches,
                              outputs={str(p): sha(p) for p in files if p.is_file()}))
    if child.returncode != 0 or mismatches:
        raise RuntimeError(f'worker failed or pins changed: exit={child.returncode}, mismatches={mismatches}')


def audit(out):
    if (out/'qualification.json').exists():
        raise FileExistsError('refusing to overwrite existing qualification')
    mismatches = verify(out)
    reports = []
    for force, dens in ((4, (512, 1024)), (24, (1024, 2048))):
        manifest_file = out/f'workflow_F{force}.json'
        if not manifest_file.is_file():
            raise FileNotFoundError(f'not all workers complete: {manifest_file}')
        manifest = json.loads(manifest_file.read_text())
        manifest_bad = [p for p,h in manifest['outputs'].items() if not Path(p).is_file() or sha(p)!=h]
        pair = []
        for den in dens:
            p = out/f'F{force}'/f'F{force}_dt{den}'
            z = np.load(str(p)+'.npz', allow_pickle=False)
            j = json.loads(Path(str(p)+'.json').read_text())
            remesh = json.loads(Path(str(p)+'_remesh.json').read_text())
            applied = [e for e in remesh['events'] if e.get('applied')]
            parent = np.load(PARENT/f'F{force}'/f'F{force}_dt{den}.npz', allow_pickle=False)
            first = applied[0]['time'] if applied else float('inf')
            ids = np.flatnonzero(z['time'] < first-1e-12)
            ix = np.searchsorted(parent['time'], z['time'][ids])
            time_ok = bool(len(ids) and np.all(ix < len(parent['time'])) and
                           np.allclose(z['time'][ids], parent['time'][ix], atol=1e-12, rtol=0))
            prefix = max((np.max(np.abs(z[k][ids]-parent[k][ix])) for k in
                         ('reaction', 'energy', 'work', 'dissipation', 'area')), default=float('inf')) if time_ok else float('inf')
            pj = json.loads((PARENT/f'F{force}'/f'F{force}_dt{den}.json').read_text())
            pm = json.loads((PARENT/f'F{force}'/f'F{force}_dt{den}_remesh.json').read_text())
            near = {round(e['time'], 12) for e in pj['triage']}
            affected = [e['time'] for e in pm['events'] if e.get('applied') and round(e['time'], 12) in near]
            cutoff = min(affected) if affected else min(z['time'][-1], parent['time'][-1])+1e-12
            ids2 = np.flatnonzero(z['time'] < cutoff-1e-12)
            ix2 = np.searchsorted(parent['time'], z['time'][ids2])
            aligned2 = bool(len(ids2) and np.all(ix2 < len(parent['time'])) and
                            np.allclose(z['time'][ids2], parent['time'][ix2], atol=1e-12, rtol=0))
            defect_prefix = max((np.max(np.abs(z[k][ids2]-parent[k][ix2])) for k in
                                ('reaction', 'energy', 'work', 'dissipation', 'area')), default=float('inf')) if aligned2 else float('inf')
            budget = z['energy']-z['energy'][0]-z['work']+z['dissipation']
            jump_ok = all(abs(e['energy_jump']) <= 1e-12*max(1, abs(z['energy'][0])) and
                          abs(e['load_jump']) <= 1e-13 and e['volume_relative_jump'] <= 1e-13 and
                          e['inverted'] == 0 and abs(e['reaction_after']-e['reaction_before']) <= .01
                          for e in applied)
            gates = dict(source_pins_unchanged=not mismatches and not manifest['pins_changed'],
                outputs_match_manifest=not manifest_bad and j['npz_sha256']==sha(str(p)+'.npz'),
                registered_resources=(j['runtime']['address_space_limit_bytes'] == [6*2**30, 6*2**30]
                                      and j['runtime']['nice'] >= 19
                                      and all(j['runtime']['threads'].get(k) == '1' for k in THREADS)),
                prefix_before_first_remap=time_ok and prefix <= 1e-12,
                prefix_before_first_defect_affected_step=aligned2 and defect_prefix <= 1e-12,
                applied_remap_jumps=jump_ok,
                energy=float(np.max(abs(budget))) <= 1e-4*max(1.,j['total_dissipation']),
                volume=float(np.max(z['volume_error'])) <= 1e-10,
                kkt=float(max(np.max(z['kkt']), np.max(z['tangent']))) <= 1e-10,
                quality=bool(np.min(z['quality']) >= .15 and np.min(z['interface_quality']) >= .5),
                sampled_embedding=all(s.get('embedded') is not False and
                                      (s.get('max_cross_winding') is None or s['max_cross_winding'] <= .5)
                                      for s in j['snapshots']),
                completed=j['complete'])
            record = dict(label=j['label'], gates=gates, issue=j['issue'], complete=j['complete'],
                released=j['released'], events=j['events'], end_time=j['end_time'],
                end_reaction=j['end']['reaction'], end_area=j['end']['area'],
                peak_budget=float(np.max(abs(budget))), remaps_applied=j['remaps_applied'],
                remaps_during_near_release=j['remaps_during_near_release'],
                max_reaction_jump=j['max_abs_remap_reaction_jump'],
                max_prefix_abs_error=float(prefix) if np.isfinite(prefix) else None,
                defect_prefix_cutoff=float(cutoff),
                defect_prefix_abs_error=float(defect_prefix) if np.isfinite(defect_prefix) else None)
            pair.append(record)
        left,right=pair
        same = left['released']==right['released'] and left['issue']==right['issue']
        if same and left['released']:
            same = abs(left['events'][0]['time']-right['events'][0]['time']) <= max(2/dens[0], .02*right['events'][0]['time'])
        if same and not left['released'] and left['complete'] and right['complete']:
            same = abs(left['end_reaction']-right['end_reaction']) <= max(.05,.01*abs(right['end_reaction']))
        ratio = left['peak_budget']/right['peak_budget'] if right['peak_budget'] else None
        energy_ratio = left['peak_budget'] <= 1e-9 or (ratio is not None and ratio >= 3.)
        reports.append(dict(force=force, paths=pair, clock_agreement=bool(same),
                            energy_ratio=ratio, energy_ratio_pass=bool(energy_ratio)))
    write_json(out/'qualification.json', dict(scope='saved-data screen; not independent trajectory replay',
        registration_pins_changed=mismatches, loads=reports))
    print(dumps_json(reports), flush=True)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('command', choices=('register','run','audit'))
    ap.add_argument('--output', type=Path, required=True)
    ap.add_argument('--force', type=int, choices=(4,24))
    args=ap.parse_args()
    if args.command=='register': register(args.output)
    elif args.command=='run':
        if args.force is None: ap.error('--force required for run')
        run(args.output,args.force)
    else: audit(args.output)


if __name__ == '__main__':
    main()
