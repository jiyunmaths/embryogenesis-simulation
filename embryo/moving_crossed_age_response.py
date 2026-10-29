"""Six-unit moving confirmation of the frozen crossed-age response screen.

Only the experiment adapter is new. Mechanics, chemical carry, transport,
prefix checks and checkpoint encoding reuse the accepted timing experiment.
"""
import argparse
import fcntl
import os
import time
import types
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import torch

from . import crossed_age_response as frozen
from . import development_response_timing as timing
from .current_context_response import preparation
from .checkpoint_io import SinglePassOptimizedGpu, WRITER
from .moving_equal_amount_response import moving_waveform, rms
from .qualify_development_gpu import read, write, pin, digest, verify

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-crossed-age-response')
DURATION = 6.
TIMES = np.arange(41) * .15
HISTORIES = (1101, 1102, 1103)
q = timing.q
old = q.baseline.old


def cross_age_preparation(u, correction, donor, donor_correction, cell,
                          donor_cell, volumes, dose, sign):
    """Copy only a target pair, with its carry; account transfer and pulse separately."""
    du, de = u.copy(), correction.copy()
    du[:, cell], de[:, cell] = donor[:, donor_cell], donor_correction[:, donor_cell]
    if not 0 < dose <= .1 * du[0, cell] * volumes[cell]:
        raise ValueError('Unsafe common amount dose')
    return preparation(u, correction, du, de, cell, volumes, dose, sign)


def prepare(root):
    if root.exists():
        raise FileExistsError(root)
    af = Path('docs/crossed_age_response_assessment.json')
    a = read(af)
    fp = Path(a['root']) / 'protocol.json'
    if (not a['scoped_crossed_age_response_accepted'] or
            digest(a['review_path']) != a['review_sha256'] or
            digest(fp) != a['protocol_sha256']):
        raise ValueError('Frozen acceptance drift')
    f = read(fp)
    fr = read(a['review_path'])
    ta = Path('docs/development_response_timing_assessment.json')
    accepted = read(ta)
    if not accepted['scoped_development_response_timing_accepted']:
        raise ValueError('Missing timing acceptance')
    inputs = [af, fp, Path(a['review_path']), ta, Path('docs/moving_crossed_age_response.md')]
    parents, reviews, chemistry = {}, {}, {}
    reused, jobs = [], []
    for age in frozen.AGES:
        record = accepted['reviews'][str(age)]
        pf = timing.ROOT / f't{age}' / 'protocol.json'
        rf = Path(record['path'])
        if digest(pf) != record['protocol_sha256'] or digest(rf) != record['sha256']:
            raise ValueError('Timing acceptance drift')
        parent = parents[age] = read(pf)
        reviews[age] = read(rf)
        if q.provenance() != parent['backend_provenance']:
            raise ValueError('Backend drift')
        # All inherited source files remain unchanged; newly added adapters do not
        # alter historical manifests.
        for path, expected in parent['source_sha256'].items():
            if digest(path) != expected:
                raise ValueError('Inherited source drift: ' + path)
        inputs.extend([pf, rf])
        for seed in HISTORIES:
            source = timing.ROOT / f't{age}' / f'h{seed}-native-baseline.npz'
            timing.check_pinned(source, parent['input_sha256'])
            inputs.append(source)
            with np.load(source) as z:
                chemistry[seed, age] = (np.stack((z['activator'], z['inhibitor'])),
                                        z['chemical_correction'].copy(), z['ids'].tolist())
            for j in parent['jobs']:
                if j['seed'] != seed or j['recipient_context'] != 'high':
                    continue
                folder = timing.ROOT / f't{age}' / j['key']
                for name in ['result.json', 'history.json', 'chemistry.npz']:
                    path = folder / name
                    frozen.checked_source(path, reviews[age])
                    inputs.append(path)
                reused.append(dict(j, folder=str(folder), environment_age=age, state_age=age))
    for c in f['contexts']:
        if c['position'] != 'high':
            continue
        path = Path(a['root']) / c['key'] / 'paths.npz'
        frozen.checked_source(path, fr)
        inputs.append(path)
        if c['environment_age'] == c['state_age']:
            continue
        seed, env, age = c['history'], c['environment_age'], c['state_age']
        u, e, ids = chemistry[seed, env]
        du, de, dids = chemistry[seed, age]
        if ids != dids or ids != c['ids'] or ids[c['cell']] != c['cell_id']:
            raise ValueError('Cell correspondence drift')
        donor_cell = dids.index(c['donor_cell_id'])
        source = timing.ROOT / f't{env}' / f'h{seed}-native-baseline.npz'
        donor_source = timing.ROOT / f't{age}' / f'h{seed}-native-baseline.npz'
        for trial in c['trials']:
            initial, cor, transfer, delivered = cross_age_preparation(
                u, e, du, de, c['cell'], donor_cell, np.array(c['volumes']),
                c['dose'], trial['sign'])
            np.testing.assert_allclose(initial, trial['initial'], rtol=0, atol=1e-13)
            for level, dt in old.LEVELS:
                jobs.append(dict(key=f"{c['key']}_{trial['label']}_{level}", seed=seed,
                    recipient_context='high', state=c['state'], level=level, dt=dt,
                    source=str(source), source_sha256=digest(source),
                    donor_source=str(donor_source), donor_source_sha256=digest(donor_source),
                    cell=c['cell'], cell_id=c['cell_id'], donor_cell=donor_cell,
                    donor_cell_id=c['donor_cell_id'], initial=initial.tolist(),
                    initial_correction=cor.tolist(), transfer_amounts=transfer.tolist(),
                    delivered=delivered.tolist(), dose=c['dose'], sign=trial['sign'],
                    pulse_amount=trial['sign']*c['dose'], origin=float(env),
                    environment_age=env, state_age=age, frozen_context=c['key'],
                    stage='crossed_age_challenge', duration=0., final_scale=1.))
    if len(jobs) != 72 or len(reused) != 72:
        raise ValueError('Incomplete design')
    p = {k: parents[18][k] for k in ['physical_limits', 'prefix_limits', 'prefix_steps',
        'gpu_uuid', 'homologous_limits', 'interval', 'restart_steps',
        'waveform_max_error', 'backend_provenance']}
    p.update(jobs=jobs, reused=reused, frozen_root=a['root'], duration=DURATION,
        observation_count=41, restart_elapsed=[3.], windows=[DURATION],
        histories=list(HISTORIES), independent_histories=3, new_paths=72,
        reused_paths=72, mechanical_branch='polarity', recipient_position='high',
        writer=WRITER, compression=1, effect_floor=.01, solver_waveform_limit=1e-5,
        source_sha256=pin([*Path('embryo').glob('*.py'), *Path('embryo').glob('*.cu'),
                          Path('tests/test_moving_crossed_age_response.py')]),
        input_sha256=pin(set(inputs)))
    root.mkdir(parents=True)
    write(root/'protocol.json', p)
    write(root/'status.json', dict(state='prepared', protocol_sha256=digest(root/'protocol.json')))


def start(j):
    sim = timing.start(j)
    sim.config.steps = old.elapsed_steps(j['origin'] + DURATION, j['dt'])
    sim.config.validate()
    return sim


def adapted_source():
    source = timing.adapted_source()
    if source.count('len(history)!=161') != 1:
        raise ValueError('Runner drift')
    return source.replace('len(history)!=161', 'len(history)!=41')


def run_path(root, j, p):
    prefix = types.FunctionType(old.q.prefix.__code__,
        dict(old.q.prefix.__globals__, WithdrawalGpu=SinglePassOptimizedGpu))
    adapter = types.SimpleNamespace(prefix=prefix, WithdrawalGpu=SinglePassOptimizedGpu,
                                    DevelopmentGpu=old.q.DevelopmentGpu)
    ns = dict(old.run_path.__globals__, start=start, DURATION=DURATION, q=adapter)
    exec(compile(adapted_source(), '<moving-crossed-age-response>', 'exec'), ns)
    return ns['run_path'](root, j, p)


def check_grid(history, origin):
    if len(history) != len(TIMES):
        raise ValueError('Incomplete six-unit history')
    np.testing.assert_allclose([h['elapsed'] for h in history], TIMES, rtol=0, atol=1e-10)
    np.testing.assert_allclose([h['time'] for h in history], origin+TIMES, rtol=0, atol=1e-10)


def pair_gate(root, batch, p):
    histories = [read(root/j['key']/'history.json') for j in batch]
    if len(batch) != 2 or [j['level'] for j in batch] != ['fine', 'refined']:
        raise ValueError('Expected paired clocks')
    for j, h in zip(batch, histories):
        check_grid(h, j['origin'])
    errors, missing = old.homologous_errors(*histories)
    passed = not missing and all(np.isfinite(v) and v <= p['homologous_limits'][k]
                                for k, v in errors.items())
    report = dict(cases=[j['key'] for j in batch], errors=errors, missing=missing, passed=passed)
    write(root/(batch[0]['key']+'-comparison.json'), report)
    if not passed:
        raise FloatingPointError('Full-window timestep gate failed')
    return report


def load_path(root, j):
    folder = Path(j['folder']) if 'folder' in j else root/j['key']
    history = read(folder/'history.json')[:len(TIMES)]
    check_grid(history, j['origin'])
    with np.load(folder/'chemistry.npz') as z:
        np.testing.assert_allclose(z['times'][:len(TIMES)], TIMES, rtol=0, atol=1e-10)
        arrays = {name: z[name][:len(TIMES)].copy() for name in ['moving', 'frozen']}
    np.testing.assert_array_equal(arrays['moving'], [h['chemistry'] for h in history])
    return history, arrays


def classify_effect(fine, refined, floor):
    if not np.isfinite(fine).all() or not np.isfinite(refined).all():
        raise FloatingPointError('Nonfinite effect')
    threshold = max(floor, 5*rms(fine-refined, TIMES))
    distances = dict(fine=rms(fine, TIMES), refined=rms(refined, TIMES))
    if (distances['fine'] > threshold) != (distances['refined'] > threshold):
        raise FloatingPointError('Response classification changes with timestep')
    return dict(distances=distances, threshold=threshold, resolved=distances['refined'] > threshold)


def assess(root, p, seed):
    jobs = [j for j in p['jobs']+p['reused'] if j['seed'] == seed]
    index = {(j['environment_age'], j['state_age'], j['state'], j['sign'], j['level']): j for j in jobs}
    data = {k: load_path(root, j) for k, j in index.items()}
    records = []
    for sign, label in [(-1, 'minus'), (1, 'plus')]:
        waves = {level: {} for level, _ in old.LEVELS}
        frozen_waves, solver_error = {}, 0.
        for env in frozen.AGES:
            for age in frozen.AGES:
                for state in ['low', 'high']:
                    key = env, age, state
                    for level, _ in old.LEVELS:
                        j = index[(*key, sign, level)]
                        hp, zp = data[(*key, sign, level)]
                        hc, zc = data[(*key, 0, level)]
                        if any(x['ids'] != y['ids'] or x['parents'] != y['parents'] for x, y in zip(hp, hc)):
                            raise ValueError('Pulse/control lineage mismatch')
                        v, vc = np.array([h['volumes'] for h in hp]), np.array([h['volumes'] for h in hc])
                        w = moving_waveform(zp['moving'], zc['moving'], v, vc, j['cell'], j['pulse_amount'])
                        np.testing.assert_allclose(w[0], [sign, 0], rtol=0, atol=1e-9)
                        waves[level][key] = w
                        # Independent stiff-solver reference already audited in
                        # the frozen screen, including identical starting geometry.
                        name = f'h{seed}_high_env{env}_state{age}_{state}'
                        with np.load(Path(p['frozen_root'])/name/'paths.npz') as fz:
                            expected = (fz[label+'_radau'][:41, :, j['cell']] -
                                        fz['control_radau'][:41, :, j['cell']])*v[0, j['cell']]/j['dose']
                            actual = (zp['frozen'][:, :, j['cell']] - zc['frozen'][:, :, j['cell']])*v[0, j['cell']]/j['dose']
                            solver_error = max(solver_error, float(abs(actual-expected).max()))
                            frozen_waves[key] = expected
        clock = max(float(abs(waves['fine'][k]-waves['refined'][k]).max()) for k in waves['fine'])
        if not np.isfinite(clock) or clock > p['waveform_max_error']:
            raise FloatingPointError('Normalized response timestep gate failed')
        if not np.isfinite(solver_error) or solver_error > p['solver_waveform_limit']:
            raise FloatingPointError('Frozen normalized solver gate failed')
        effects = {level: frozen.effects(w) for level, w in waves.items()}
        fe = frozen.effects(frozen_waves)
        for name, fine in effects['fine'].items():
            refined = effects['refined'][name]
            report = classify_effect(fine, refined, p['effect_floor'])
            records.append(dict(history=seed, position='high', sign=sign, window=DURATION,
                effect=name, **report, waveform_clock_max=clock,
                frozen_solver_waveform_max=solver_error,
                frozen_distance=rms(fe[name], TIMES),
                moving_frozen_waveform_rms=rms(refined-fe[name], TIMES),
                primary=name in ['state_separation_env18_state78', 'state_separation_env78_state18']))
    write(root/f'h{seed}-responses.json', records)
    return records


def completed_path(root, j):
    """Reuse only a complete, unchanged result from this exact registered job."""
    folder = root/j['key']
    if (folder/'failure.json').exists():
        raise ValueError('Recorded numerical failure requires review')
    if not (folder/'result.json').exists():
        return False
    r = read(folder/'result.json')
    if (not r['passed'] or r['job'] != j or
            r['protocol_sha256'] != digest(root/'protocol.json') or
            abs(r['final_time']-j['origin']-DURATION) > 1e-10):
        raise ValueError('Completed result identity mismatch')
    for path, expected in r['evidence_sha256'].items():
        if digest(path) != expected:
            raise ValueError('Completed evidence drift: '+path)
    check_grid(read(folder/'history.json'), j['origin'])
    return True


def run(root, resume=False):
    p = read(root/'protocol.json')
    with (root/'run.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        s = read(root/'status.json')
        allowed = ['prepared', 'running', 'interrupted'] if resume else ['prepared']
        if s['state'] not in allowed or s['protocol_sha256'] != digest(root/'protocol.json'):
            raise ValueError('Not an eligible launch/resume; numerical failures require review')
        verify(p)
        if os.environ.get('CUDA_VISIBLE_DEVICES') != p['gpu_uuid'] or q.provenance() != p['backend_provenance']:
            raise ValueError('Device/backend drift')
        torch.set_num_threads(1)
        torch.backends.cuda.matmul.allow_tf32 = False
        stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
        attempts = root/'attempts'
        attempts.mkdir(exist_ok=True)
        write(attempts/(stamp+'.json'), dict(previous_status=s, resume=resume, pid=os.getpid()))
        done, began = 0, time.monotonic()
        common = dict(protocol_sha256=digest(root/'protocol.json'), total=len(p['jobs']), attempt=stamp)
        try:
            for seed in HISTORIES:
                selected = [j for j in p['jobs'] if j['seed'] == seed]
                for i in range(0, len(selected), 2):
                    batch = selected[i:i+2]
                    for j in batch:
                        write(root/'status.json', dict(common, state='running', completed=done,
                            current=j['key'], seconds=time.monotonic()-began))
                        if not (resume and completed_path(root, j)):
                            folder = root/j['key']
                            if folder.exists():
                                if not resume:
                                    raise ValueError('Existing path on fresh launch')
                                if (folder/'failure.json').exists():
                                    raise ValueError('Numerical failure requires review')
                                archive = root/'interrupted'/stamp
                                archive.mkdir(parents=True, exist_ok=True)
                                folder.rename(archive/j['key'])
                            run_path(root, j, p)
                        done += 1
                        print(j['key'], 'PASS', flush=True)
                    pair_gate(root, batch, p)
                assess(root, p, seed)
            verify(p)
            write(root/'status.json', dict(common, state='completed_pending_review', completed=done,
                                           seconds=time.monotonic()-began))
        except BaseException as error:
            state = 'interrupted' if isinstance(error, KeyboardInterrupt) else 'failed'
            write(root/'status.json', dict(common, state=state, completed=done,
                error=repr(error), seconds=time.monotonic()-began))
            raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['prepare', 'run', 'resume'])
    parser.add_argument('--root', type=Path, default=ROOT)
    args = parser.parse_args()
    if args.action == 'prepare':
        prepare(args.root)
    else:
        run(args.root, resume=args.action == 'resume')
