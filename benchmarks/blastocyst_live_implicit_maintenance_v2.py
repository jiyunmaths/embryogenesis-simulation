"""Live 3D geometry with the qualified implicit hydraulic solver (blastocyst-live-implicit-maintenance-v2).

v2 differs from v1 in two places only: the switch keeps the live Motion's `original` model functions
(v1 took them from the new law Motion, which was built while the archived loop had patched the model's
`move` with the Motion's own method, causing infinite recursion at the first geometry update), and the
build/pre-run check now runs through the first geometry update before stopping.

History 1314 runs live from the zygote with the archived persistent-compartment model (unchanged) until
the first developmental interval that starts at t >= 43.  There the same Motion object is switched to the
continuous-wetness law (as the v4 replay's setup does from its pickled checkpoint), and every later
interval's hydraulics is integrated with the v4 implicit solver (`System`, `solve`).  Cell mechanics,
contact extraction, compartment remapping and chemistry stay live: the archived loop calls them after
each interval exactly as before, now acting on the implicit hydraulic state.

All imported study code (the v4 replay and, through it, the continuous-wetness law, the common-state
helpers, the persistent-compartment runner and their predecessors) is loaded by path and pinned by
hash; nothing is edited.

Commands (from the repository root, PYTHONPATH=.):
  check             dt 0.5: live to t=43, compare the switched state with the v4 checkpoint, integrate
                    one interval and compare with the v4 replay's first interval
  register          freeze protocol, code and inputs in the output folder
  run [--workers N] repeat the check, then run the four live jobs once
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import inspect
import json
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SR = ROOT / 'archive/study-reviews'
STUDY = 'blastocyst-live-implicit-maintenance-v2'
PROTOCOL = ROOT / 'docs/blastocyst_live_implicit_maintenance_v2_protocol.md'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
V4 = SR / '2026-12-05-implicit-hydraulic-replay-v4'
V4_PIN = '3a74f908c1dc3f78'                      # first 16 hex of the v4 run.py at build
ARCHIVED_LIVE = SR / '2026-12-05-persistent-cavity-compartments/qualified/persistent/branches'
START, END = 43.0, 48.0
DEV_STEPS = (0.5, 0.25)
MAX_STEPS = (0.005, 0.0025)
OBS = 0.005
SHARE_TOL_PP = 0.1
REPLAY_MIN = 85.422435   # v4 minimum dominant share (percent), BDF 0.005
FORECASTS = {'M1': 0.70, 'M2': 0.05, 'M3': 0.65, 'M4': 0.70, 'M5': 0.85}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


_V4 = None


def v4():
    """Load the v4 replay once per process (it loads the whole chain)."""
    global _V4
    if _V4 is None:
        path = V4 / 'run.py'
        if not sha256(path).startswith(V4_PIN):
            raise ValueError('v4 replay source changed')
        spec = importlib.util.spec_from_file_location('implicit_replay_v4', path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)
        _V4 = mod
    return _V4


class StopLive(BaseException):
    """Raised by the check to stop the live loop after the first implicit interval (BaseException so
    that no generic `except Exception` in the archived loop can swallow it)."""


# ----------------------------------------------------------------------------- live switch
def switch_in_place(motion, law, live_law_class):
    """Turn a persistent-compartment Motion into the continuous-wetness Motion, in place.

    Mirrors v4 `setup`: construct law.Motion with the same constructor arguments, copy the persistent
    state except the excluded keys, update its recorder and registry from the persistent ones, then make
    the live object that law Motion (same identity, so the archived loop keeps using it)."""
    exclude = law.common.EXCLUDE
    target = law.Motion(*motion._live_args)
    vars(target).update({k: v for k, v in vars(motion).items() if k not in exclude and not k.startswith('_live')})
    # v2 fix: the live loop has patched the model's hydraulic/move/pocket_readout with this Motion's own
    # methods, so `target` captured those patched methods as its `original`.  Keep the unpatched originals
    # the live Motion captured at its construction, before the loop applied its patches.
    target.original = motion.original
    vars(target.record).update({k: v for k, v in vars(motion.record).items() if k != 'motion'})
    vars(target.registry).update(vars(motion.registry))
    keep = {k: v for k, v in vars(motion).items() if k.startswith('_live')}
    motion.__class__ = live_law_class
    vars(motion).clear()
    vars(motion).update(vars(target))
    vars(motion).update(keep)
    for obj in (motion.record, motion.registry):
        for k, v in list(vars(obj).items()):
            if v is target:
                setattr(obj, k, motion)
    motion.trial.radius_for_driver = motion.shared_pressure
    law.ACTIVE = motion
    law.persistent.current = motion
    return motion


def implicit_interval(m, g, fluid, stress, frame, max_step):
    """One developmental interval with the v4 solver; returns the archived hydraulics' 5-tuple."""
    mod = v4()
    system = mod.System(m, g, fluid, stress, frame)
    sol = mod.solve(system, 'BDF', max_step, 1.0)
    if not sol.success:
        raise RuntimeError(sol.message)
    n = system.n
    obs = np.round(np.arange(round(system.start / OBS), round(system.end / OBS) + 1) * OBS, 9)
    observed = sol.sol(obs)
    times = np.r_[sol.t, obs]
    arrays = np.column_stack((sol.accepted_y, observed))
    order = np.argsort(times, kind='stable')
    times, arrays = times[order], arrays[:, order]
    if float(arrays[:2 * n:2].min()) < -1e-9 or (system.mfilm and float(arrays[2 * n:system.core:2].min()) < -1e-12):
        raise RuntimeError('accepted positivity failed')
    rows, crossings = [], 0
    for j, t in enumerate(times):
        y = arrays[:, j]
        system.evaluate(t, y, True)
        free, _, clear, *_ = system.validate_native(t, y)
        row = m.record.individual(g, float(t), y[:2 * n:2], free, clear, free >= .001)
        row['kind'] = 'observation' if np.any(np.isclose(t, obs, atol=1e-12)) else 'accepted'
        rows.append(row)
        crossings = max(crossings, int(((free >= .001) & (clear <= 0.)).sum()))
    last = sol.y[:, -1]
    system.evaluate(system.end, last, True)
    system.validate_native(system.end, last)
    new_fluid = last[:2 * n].reshape(n, 2).copy()
    new_stress = system.stress(system.end)
    ledger = last[system.ledger_start:]
    m.native_budget += ledger[:2]
    m.injected += ledger[2:4]
    m.charged += ledger[4]
    m.released += ledger[5]
    net = system.net
    net.age = system.end
    m.modes, m.blocked = net.export()
    m.cached_free = net.last_free
    m._live_rows.extend(rows)
    m._live_stats.append(dict(start=system.start, end=system.end, nfev=sol.nfev, accepted=len(sol.t) - 1,
                              crossings=crossings, endpoint=last.tolist() if m._live_keep_endpoint else None))
    return new_fluid, new_stress, ledger[:2] + ledger[2:4], 1.0, crossings


def make_classes(max_step, stop_after_first=False):
    mod = v4()
    law = mod.law
    persistent = law.persistent

    class LiveMixin:
        def __init__(self, *args):
            super().__init__(*args)
            self._live_args = args
            self._live_switched = False
            self._live_rows = []
            self._live_boundary = []
            self._live_stats = []
            self._live_switch_state = None
            self._live_keep_endpoint = stop_after_first

        def hydraulics(self, g, fluid, stress, supply, load, rho, seal, dt, small, arm):
            scope = inspect.currentframe().f_back.f_locals
            t = float(scope['t'])
            normals, offsets = scope['normals'], scope['offsets']   # read by the archived integrator
            if t < START - 1e-9:
                return super().hydraulics(g, fluid, stress, supply, load, rho, seal, dt, small, arm)
            if not self._live_switched:
                self._live_switch_state = dict(t=t, g=law.common.graph_pack(g), fluid=fluid.copy(),
                                               stress=stress.copy())
                switch_in_place(self, law, LiveLaw)
                self._live_switched = True
            frame = dict(t=t, dt=dt, normals=normals.copy(), offsets=offsets.copy(),
                         affine=scope['affine'].copy(), rho=scope['rho'].copy(), n=scope['n'], seal=seal)
            if stop_after_first and self._live_stats:
                raise StopLive(len(self._live_stats))     # stop at the start of the second implicit interval
            return implicit_interval(self, g, fluid, stress, frame, max_step)

        def readout(self, g, fluid, previous_wet, previous_links):
            scope = inspect.currentframe().f_back.f_locals
            t_end, normals, offsets = scope['t_end'], scope['normals'], scope['offsets']   # read by the archived readout
            out = super().readout(g, fluid, previous_wet, previous_links)
            if self._live_switched:
                row = self.record.individual(g, float(t_end), fluid[:, 0], self.net.last_free, self.net.last_clear,
                                             self.net.last_free >= .001)
                row['kind'] = 'boundary'
                self._live_boundary.append(row)
            return out

    LivePersistent = type('LivePersistent', (LiveMixin, persistent.Motion), {})
    LiveLaw = type('LiveLaw', (LiveMixin, law.Motion), {})
    return law, persistent, LivePersistent


# ----------------------------------------------------------------------------- jobs
def live_job(job, folder=None, stop_after_first=False):
    dev, max_step = job
    law, persistent, LivePersistent = make_classes(max_step, stop_after_first)
    folder = Path(folder or OUT / 'runs' / f'dev{dev:g}-max{max_step:g}')
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'fixtures').mkdir(exist_ok=True)      # the archived volume constraint saves diagnostics here
    holder = {}

    def factory_class(*args):
        obj = LivePersistent(*args)
        holder['motion'] = obj
        return obj

    start = time.monotonic()
    with patch.object(persistent, 'HERE', folder), patch.object(persistent, 'Motion', factory_class):
        try:
            persistent.task(dev)
            stopped = None
        except StopLive as stop:
            stopped = stop.args[0]
    m = holder['motion']
    branch = folder / 'persistent' / 'branches' / f'{dev:g}-1.json'
    result = dict(dev=dev, max_step=max_step, elapsed=time.monotonic() - start,
                  switch_time=None if m._live_switch_state is None else m._live_switch_state['t'],
                  rows=m._live_rows, boundary=m._live_boundary, stats=m._live_stats,
                  native_rejections=len(getattr(m.record, 'failures', [])),
                  film_error=float(m.charged - m.released - m.net.inventory) if m._live_switched else None,
                  branch=str(branch) if branch.exists() else None)
    return result, m, stopped


def reproduction_against_archive(branch_path, dev, t_max=START):
    mine = json.loads(Path(branch_path).read_text())['snapshots']
    ref = json.loads((ARCHIVED_LIVE / f'{dev:g}-1.json').read_text())['snapshots']
    a = [s for s in mine if s['t'] <= t_max + 1e-9]
    b = [s for s in ref if s['t'] <= t_max + 1e-9]
    if len(a) != len(b):
        return dict(passed=False, reason=f'{len(a)} vs {len(b)} snapshots')
    bad = [s['t'] for s, r in zip(a, b) if json.dumps(s, sort_keys=True) != json.dumps(r, sort_keys=True)]
    return dict(passed=not bad, mismatched_times=bad[:5], compared=len(a))


def smoke(folder, dev):
    """Run to the start of the second implicit interval and report only completion (no shares)."""
    try:
        res, m, stopped = live_job((dev, MAX_STEPS[0]), folder=folder, stop_after_first=True)
    except Exception as err:
        return dict(dev=dev, completed=False, error=repr(err))
    return dict(dev=dev, completed=stopped == 1 and len(res['boundary']) >= 1, boundary_rows=len(res['boundary']),
                elapsed=res['elapsed'])


def check(folder):
    """dt 0.5, max step 0.005: switched state equals the v4 checkpoint; first interval equals v4's;
    the first live geometry update (move, extraction, remap, readout) then completes."""
    mod = v4()
    res, m, stopped = live_job((0.5, 0.005), folder=folder, stop_after_first=True)
    with (V4 / 'common_state.pkl').open('rb') as f:
        bundle = pickle.load(f)
    ck = bundle['checkpoint']
    sw = m._live_switch_state
    g_equal = pickle.dumps(sw['g'], protocol=5) == pickle.dumps(ck['g'], protocol=5)
    state = dict(t=sw['t'] == ck['t'], g=g_equal, fluid=bool(np.array_equal(sw['fluid'], ck['fluid'])),
                 stress=bool(np.array_equal(sw['stress'], ck['stress'])))
    ref = np.load(V4 / 'BDF-0.005-1-48' / 'interval-00.npz')['endpoint']
    mine = np.asarray(res['stats'][0]['endpoint'])
    endpoint = dict(same_size=mine.shape == ref.shape,
                    max_abs_difference=float(np.max(np.abs(mine - ref))) if mine.shape == ref.shape else None)
    geometry_update = dict(completed=stopped == 1, boundary_rows=len(res['boundary']))
    passed = (all(state.values()) and endpoint['same_size'] and endpoint['max_abs_difference'] <= 1e-9
              and geometry_update['completed'] and geometry_update['boundary_rows'] >= 1)
    return dict(passed=bool(passed), switched_state_equals_v4_checkpoint=state, first_interval=endpoint,
                first_geometry_update=geometry_update, elapsed=res['elapsed'])


# ----------------------------------------------------------------------------- scoring
def gate(result):
    rows = sorted(result['rows'] + result['boundary'], key=lambda r: r['t'])
    if not rows or result.get('error'):
        return dict(passed=False, reason=result.get('error', 'no rows'))
    label = rows[0]['label']
    bad = [r['t'] for r in rows if not (r['share'] >= .8 and r['label'] == label and (r['clearance'] or 0) >= .01)]
    crossings = max([s['crossings'] for s in result['stats']] + [0])
    film_ok = result['film_error'] is not None and abs(result['film_error']) <= 1e-10
    return dict(passed=not bad and crossings == 0 and result['native_rejections'] == 0 and film_ok,
                label=label, first_failure=bad[0] if bad else None, min_share=min(r['share'] for r in rows),
                final_share=rows[-1]['share'], crossings=crossings, film_ok=film_ok)


def clocks_agree(a, b):
    """Same leader identity and share within 0.1 percentage points at common observation times."""
    def obs(res):
        return {round(r['t'], 9): r for r in res['rows'] if r.get('kind') == 'observation'}
    oa, ob = obs(a), obs(b)
    common = sorted(set(oa) & set(ob))
    if not common:
        return dict(agree=False, reason='no common observations')
    diff = max(abs(oa[t]['share'] - ob[t]['share']) * 100 for t in common)
    same = all(oa[t]['label'] == ob[t]['label'] for t in common)
    return dict(agree=bool(same and diff <= SHARE_TOL_PP), max_share_difference_pp=diff, same_label=same,
                common=len(common))


def verdict(results, dev):
    a, b = results.get((dev, MAX_STEPS[0])), results.get((dev, MAX_STEPS[1]))
    if a is None or b is None or a.get('error') or b.get('error'):
        return 'unresolved', None
    ga, gb, agree = gate(a), gate(b), clocks_agree(a, b)
    if not agree['agree'] or ga['passed'] != gb['passed']:
        return 'unresolved', dict(gates=[ga, gb], agree=agree)
    return ('yes' if ga['passed'] else 'no'), dict(gates=[ga, gb], agree=agree)


def labels_match_archive(result, dev):
    if not result.get('branch'):
        return None
    mine = json.loads(Path(result['branch']).read_text())
    ref = json.loads((ARCHIVED_LIVE / f'{dev:g}-1.json').read_text())
    return (mine['snapshots'][-1]['labels'] == ref['snapshots'][-1]['labels'] and
            [f['final_match'] for f in mine['families']] == [f['final_match'] for f in ref['families']])


def score(results):
    v = {dev: verdict(results, dev)[0] for dev in DEV_STEPS}
    out = {}
    out['M1'] = None if v[0.5] == 'unresolved' else v[0.5] == 'yes'
    out['M2'] = None if v[0.25] == 'unresolved' else v[0.25] == 'yes'
    r = results.get((0.5, 0.005))
    out['M3'] = None if r is None or r.get('error') else abs(gate(r)['min_share'] * 100 - REPLAY_MIN) <= 1.0
    ag = []
    for dev in DEV_STEPS:
        a, b = results.get((dev, MAX_STEPS[0])), results.get((dev, MAX_STEPS[1]))
        ag.append(None if a is None or b is None or a.get('error') or b.get('error') else clocks_agree(a, b)['agree'])
    out['M4'] = None if None in ag else all(ag)
    lm = [labels_match_archive(results[(dev, MAX_STEPS[0])], dev) if results.get((dev, MAX_STEPS[0])) else None
          for dev in DEV_STEPS]
    out['M5'] = None if None in lm else all(lm)
    scored = {k: x for k, x in out.items() if isinstance(x, bool)}
    brier = float(np.mean([(FORECASTS[k] - float(x)) ** 2 for k, x in scored.items()])) if scored else None
    return dict(verdicts=v, outcomes=out, brier=brier, n_scored=len(scored))


# ----------------------------------------------------------------------------- registration and run
def pins():
    files = [Path(__file__).resolve(), PROTOCOL, ROOT / 'benchmarks/blastocyst_live_implicit_maintenance.py',
             ROOT / 'docs/blastocyst_live_implicit_maintenance_assessment.md', V4 / 'run.py', V4 / 'common_state.pkl',
             V4 / 'BDF-0.005-1-48' / 'interval-00.npz', V4 / 'BDF-0.005-1-48' / 'summary.json',
             SR / '2026-12-05-continuous-hydraulic-wetness/run.py',
             SR / '2026-12-05-common-state-hydraulic-refinement/run.py',
             SR / '2026-12-05-persistent-cavity-compartments/run.py',
             ARCHIVED_LIVE / '0.5-1.json', ARCHIVED_LIVE / '0.25-1.json',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py']
    return {str(p): sha256(p) for p in files}


def run_safe(job):
    try:
        res, _, _ = live_job(job)
        return job, res
    except Exception as err:   # recorded as unqualified, never retried
        return job, dict(dev=job[0], max_step=job[1], error=repr(err))


def cmd_register():
    if not PROTOCOL.exists():
        raise FileNotFoundError(f'{PROTOCOL} (promote the DRAFT before registering)')
    OUT.mkdir(parents=True, exist_ok=False)
    (OUT / 'protocol.md').write_bytes(PROTOCOL.read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered_unix=time.time(), pins=pins(), dev_steps=DEV_STEPS, max_steps=MAX_STEPS,
        start=START, end=END, share_tolerance_pp=SHARE_TOL_PP, forecasts=FORECASTS), indent=1))
    print('registered', OUT)


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'summary.json').exists() or (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    c = check(OUT / 'check')
    c['smoke_dt_0.25'] = smoke(OUT / 'smoke-0.25', 0.25)
    c['passed'] = c['passed'] and c['smoke_dt_0.25']['completed']
    (OUT / 'check.json').write_text(json.dumps(c, indent=1))
    if not c['passed']:
        raise SystemExit('CHECK FAILED: no live run started')
    jobs = [(d, h) for d in DEV_STEPS for h in MAX_STEPS]
    results = {}
    with ProcessPoolExecutor(workers) as pool:
        for f in as_completed([pool.submit(run_safe, j) for j in jobs]):
            job, res = f.result()
            results[job] = res
            tag = f'dev{job[0]:g}-max{job[1]:g}'
            (OUT / 'runs').mkdir(exist_ok=True)
            (OUT / 'runs' / f'{tag}.json').write_text(json.dumps(res, default=str))
            print(tag, 'error' if res.get('error') else gate(res), flush=True)
    repro = {f'dev{d:g}-max{h:g}': (reproduction_against_archive(results[(d, h)]['branch'], d)
                                    if results[(d, h)].get('branch') else None) for d, h in jobs}
    checked = [x for x in repro.values() if x is not None]
    repro_ok = bool(checked) and all(x['passed'] for x in checked)   # runs that crashed are unqualified
    summary = dict(check=c, reproduction_to_t43=repro, reproduction_passed=repro_ok,
                   score=score(results) if repro_ok else None,
                   gates={f'dev{d:g}-max{h:g}': (None if results[(d, h)].get('error') else gate(results[(d, h)]))
                          for d, h in jobs})
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1, default=str))
    print('reproduction passed' if repro_ok else 'REPRODUCTION FAILED: outcomes not scored', flush=True)


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('check'); c.add_argument('folder')
    s = sub.add_parser('smoke'); s.add_argument('folder'); s.add_argument('dev', type=float)
    sub.add_parser('register')
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    a = p.parse_args()
    if a.cmd == 'check':
        print(json.dumps(check(Path(a.folder)), indent=1))
    elif a.cmd == 'smoke':
        print(json.dumps(smoke(Path(a.folder), a.dev), indent=1))
    elif a.cmd == 'register':
        cmd_register()
    else:
        cmd_run(a.workers)


if __name__ == '__main__':
    main()
