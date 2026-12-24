"""Polarity swap under the embryo's sign of the polarity-surface coupling (polarity-sign-swap-v1).

Protocol: docs/polarity_sign_swap_protocol.md.  Codex's single-pair swap (te-icm-single-pair-swap-v1) raised the
inward lineages reaching inside at 32 cells from 41/78 to 61/78.  Before a cavity exists, polarity enters the
mechanics only through the surface-face tension 1 + 0.15 p, so a polarised surface costs more and the relaxation
pushes a polarised cell inwards; embryos have the opposite sign (Maitre et al. 2016).

Codex's SinglePair is subclassed, not edited.  At the target pair's birth, every cell's surface-face tension becomes
(1 + 0.15 p)(1 + k (1 - p)), k = 0.725 (polar-inheritance-v1), by handing the model's move a "felt" polarity whose
only use there is that tension.  Before the birth the run is the archived one.

    arm        at the target birth
    native_k   corrected sign from the birth on; native sister polarities
    swap_k     corrected sign from the birth on; the two sisters' polarities exchanged

Comparison (pinned, not rerun): Codex's native and isolated-swap records for the same 78 pairs.  Reference settings,
step 0.03125, end t = 9.5, CPU.  Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path

import numpy as np

from benchmarks import te_icm_single_pair_swap as single
from benchmarks import te_icm_polarity_swap as swap
from benchmarks import polar_inheritance as pi

STUDY = 'polarity-sign-swap-v1'
ROOT = swap.TE.ROOT
BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = BENCH / STUDY
GUIDED, BATCH, SINGLE = BENCH / 'te-icm-guided-cleavage-v1', BENCH / 'te-icm-polarity-swap-v1', BENCH / 'te-icm-single-pair-swap-v1'
PROTOCOL = ROOT / 'docs/polarity_sign_swap_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-polarity-sign-swap-verify.py'
TEST = ROOT / 'tests/test_polarity_sign_swap_study.py'
K = pi.K
ARMS = ('native_k', 'swap_k')
WORKERS = 6
MISSING_LIMIT = 8
FORECASTS = dict(S1=.85, S2=.80, S3=.70, S4=.90, S5=.60, S6=.75, S7=.65, S8=.45)


def felt(pol, k):
    """The polarity for which the model's surface tension 1 + 0.15 felt equals (1 + 0.15 p)(1 + k (1 - p))."""
    pol = np.asarray(pol, float)
    return ((1. + .15 * pol) * (1. + k * (1. - pol)) - 1.) / .15


class SignedPair(single.SinglePair):
    """Codex's single-pair branch; the corrected sign switches on at the target birth; the swap is optional."""

    def __init__(self, params, strength, target, archive, swap_pair, k=K):
        super().__init__(params, strength, target, archive)
        self.swap_pair, self.k = bool(swap_pair), float(k)
        self.signed, self.felt_steps, self.switch_time, self.assigned = False, 0, None, None

    def divide(self, plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids):
        before = self.applied
        result = super().divide(plan, addresses, batch, sites, vols, amounts, rates, pol, fit, normals, offsets, fluids)
        if self.applied and not before:                   # the target birth: Codex's checks passed, the pair is swapped
            new, _, _, _, _, polarity, _ = result
            indices = [new.index(a) for a in self.target['daughters']]
            if not self.swap_pair:                        # native arm: put the native values back
                polarity[indices] = self.target['native_polarity']
                event = next(d for d in self.divisions[-len(batch):] if d['mother'] == self.target['mother'])
                event['born_polarity'] = list(self.target['native_polarity'])
            self.assigned = polarity[indices].tolist()
            self.signed, self.switch_time = True, float(self.snapshots[-1]['t'])
        return result

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        if self.signed and self.k:
            self.felt_steps += 1
            pol = felt(pol, self.k)
        return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)


def sources():
    """Codex's 78 eligible pairs, selected from the batch files by Codex's rule."""
    registration = json.loads((BATCH / 'registration.json').read_text())
    if registration['script_sha256'] != sha256(Path(swap.__file__).read_bytes()).hexdigest():
        raise ValueError('Archived swap runner changed')
    summary = json.loads((BATCH / 'summary.json').read_text())
    archived = {(r['seed'], r['strength'], r['birth']): r for r in summary['complete']}
    out = []
    for seed in swap.TE.rm.HISTORIES:
        for strength in swap.guide.STRENGTHS:
            archive = json.loads((GUIDED / f'{seed}-{strength:g}-patch.json').read_text())['divisions']
            for birth in swap.BATCHES:
                batch = json.loads((BATCH / f'{seed}-{strength:g}-{birth:g}.json').read_text())
                if batch != archived[seed, strength, birth]:
                    raise ValueError('Batch file differs from its saved summary')
                for target in batch['pairs']:
                    i = target['inward']
                    if all(target['born_outside']) and target['native_polarity'][i] < target['native_polarity'][1 - i]:
                        out.append((seed, strength, target, archive))
    if len(out) != 78:
        raise ValueError('Eligible cohort differs from the 78 pairs')
    return out


def key(seed, strength, mother, arm=None):
    return f'{seed}-{strength:g}-{mother}' + (f'-{arm}' if arm else '')


def capture(seed, strength, target, archive, arm, k=K):
    model = SignedPair(swap.TE.rm.params(seed, dt=swap.AP.STEP, end=swap.END), strength, target, archive, arm == 'swap_k', k)
    result = model.run()
    last = result['snapshots'][-1]
    if not model.applied or last['t'] != swap.END or len(last['addresses']) != 32:
        raise ValueError('Incomplete intervention')
    final = dict(zip(last['addresses'], last['inner'], strict=True))
    sisters = target['daughters']
    inside = [sum(final[a + b] for b in ('0', '1')) for a in sisters]
    after = [s for s in result['snapshots'] if s['t'] > target['birth']]
    entered = lambda s, a: any(inner and address.startswith(a) for address, inner in zip(s['addresses'], s['inner'], strict=True))
    return dict(seed=seed, strength=strength, birth=target['birth'], mother=target['mother'], arm=arm, k=k, sisters=sisters,
                inward=target['inward'], native_polarity=target['native_polarity'], assigned=model.assigned, inside=inside,
                ever_inside=[any(entered(s, a) for s in after) for a in sisters],
                first_inside=[next((s['t'] for s in after if entered(s, a)), None) for a in sisters],
                switch_time=model.switch_time, felt_steps=model.felt_steps,
                quality=dict(lens_status=result['lens_status'], surface_area_max=result['body_surface_area_max']))


def task(args):
    seed, strength, target, archive, arm = args
    name = key(seed, strength, target['mother'], arm)
    begin = time.monotonic()
    try:
        out = capture(seed, strength, target, archive, arm)
    except Exception as error:
        out = dict(seed=seed, strength=strength, mother=target['mother'], arm=arm, error=repr(error) + '\n' + traceback.format_exc()[-1500:])
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name}.json').write_text(json.dumps(out, allow_nan=False))
    return name, round(out['wall']), out.get('error', '')[:160]


def jobs():
    return [(seed, strength, target, archive, arm) for seed, strength, target, archive in sources() for arm in ARMS]


def codex_records():
    return {(r['seed'], r['strength'], r['mother']): r
            for r in (json.loads(p.read_text()) for p in sorted(SINGLE.glob('1*.json')))}


# ----------------------------------------------------------------------------- scoring
def clean(r):
    return isinstance(r, dict) and 'error' not in r and not r['quality']['lens_status'] and r['quality']['surface_area_max'] == 0.


def score(table, codex=None):
    """table: {(seed, strength, mother, arm): record}; codex: Codex's single-pair records by (seed, strength, mother)."""
    codex = codex or codex_records()
    pairs = sorted(codex)
    done = lambda r: isinstance(r, dict) and 'error' not in r
    complete = [p for p in pairs if all(done(table.get((*p, a))) for a in ARMS)]
    rec = lambda p, a: table[(*p, a)]
    inward = lambda inside, i: inside[i] > 0
    count = lambda ps, f: sum(1 for p in ps if f(p))
    arms = {a: dict(inward=count(complete, lambda p, a=a: inward(rec(p, a)['inside'], rec(p, a)['inward'])),
                    outward=count(complete, lambda p, a=a: rec(p, a)['inside'][1 - rec(p, a)['inward']] > 0),
                    outward_ever=count(complete, lambda p, a=a: rec(p, a)['ever_inside'][1 - rec(p, a)['inward']]),
                    inside=sum(sum(rec(p, a)['inside']) for p in complete)) for a in ARMS}
    for name, field in (('codex_native', 'control_inside'), ('codex_swap', 'single_inside')):
        arms[name] = dict(inward=count(complete, lambda p, f=field: inward(codex[p][f], codex[p]['inward'])),
                          outward=count(complete, lambda p, f=field: codex[p][f][1 - codex[p]['inward']] > 0),
                          inside=sum(sum(codex[p][field]) for p in complete))
    by = lambda keyf: {str(g): {a: sum(1 for p in complete if keyf(p) == g and inward(rec(p, a)['inside'], rec(p, a)['inward'])) for a in ARMS}
                       | dict(pairs=sum(1 for p in complete if keyf(p) == g)) for g in sorted({keyf(p) for p in complete})}
    per_history = by(lambda p: p[0])
    stats = dict(pairs=len(pairs), complete=len(complete), missing=len(pairs) - len(complete),
                 failed=sorted(k for k, r in table.items() if not done(r)), arms=arms, per_history=per_history,
                 per_stratum=by(lambda p: (p[1], codex[p]['birth'])),
                 transitions=dict(native_k_vs_codex=dict(
                     gains=count(complete, lambda p: inward(rec(p, 'native_k')['inside'], codex[p]['inward']) and not inward(codex[p]['control_inside'], codex[p]['inward'])),
                     losses=count(complete, lambda p: inward(codex[p]['control_inside'], codex[p]['inward']) and not inward(rec(p, 'native_k')['inside'], codex[p]['inward']))),
                     swap_k_vs_native_k=dict(
                     gains=count(complete, lambda p: inward(rec(p, 'swap_k')['inside'], codex[p]['inward']) and not inward(rec(p, 'native_k')['inside'], codex[p]['inward'])),
                     losses=count(complete, lambda p: inward(rec(p, 'native_k')['inside'], codex[p]['inward']) and not inward(rec(p, 'swap_k')['inside'], codex[p]['inward'])))))
    out = dict.fromkeys(FORECASTS)
    out['S1'] = len(table) == 2 * len(pairs) and all(clean(r) for r in table.values())
    if stats['missing'] <= MISSING_LIMIT:
        n, s = arms['native_k'], arms['swap_k']
        out['S2'] = s['inward'] < n['inward']
        out['S3'] = n['inward'] > arms['codex_native']['inward']
        out['S4'] = s['inward'] < arms['codex_swap']['inward']
        out['S5'] = s['outward'] >= 1
        out['S6'] = n['outward'] == 0
        out['S7'] = sum(1 for h in per_history.values() if h['swap_k'] < h['native_k']) >= 4
        out['S8'] = n['inside'] - s['inside'] >= 10
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- registration and running
def pin_files():
    mods = [Path(__file__), Path(single.__file__), Path(swap.__file__), Path(swap.guide.__file__), Path(swap.AP.__file__), Path(swap.TE.__file__),
            Path(swap.follow.__file__), Path(pi.__file__), PROTOCOL, VERIFIER, TEST]
    mods += [ROOT / p for p in ('embryo/live_cavity.py', 'embryo/pocket_body.py', 'embryo/lens_hydraulics.py', 'embryo/power_cell_batch.py',
                                'embryo/reference_model.py', 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
                                'benchmarks/te_icm_partial_inheritance_refinement.py', 'benchmarks/te_icm_yap_polarity_replay.py')]
    data = sorted(GUIDED.glob('*-patch.json')) + sorted(BATCH.glob('*.json')) + sorted(SINGLE.glob('*.json'))
    return mods + data


def pins():
    return {str(p): sha256(p.read_bytes()).hexdigest() for p in pin_files()}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    n = len(sources())
    OUT.mkdir(parents=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, arms=ARMS, k=K, pairs=n, jobs=2 * n,
        step=swap.AP.STEP, end=swap.END, reference=swap.TE.rm.SETTINGS, missing_limit=MISSING_LIMIT, pins=pins()), indent=1))
    print('registered', STUDY)


def load_table():
    table = {}
    for p in sorted((OUT / 'runs').glob('*.json')):
        r = json.loads(p.read_text())
        table[r['seed'], r['strength'], r['mother'], r['arm']] = r
    return table


def cmd_score():
    summary = score(load_table())
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    if json.loads((OUT / 'registration.json').read_text())['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in jobs()]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def check_one(args):
    seed, strength, target, archive, arm = args
    return (seed, strength, target['mother'], arm), json.loads(json.dumps(capture(seed, strength, target, archive, arm)))


def cmd_check():
    """Two pairs, both arms, at the real step, through the summary and the scorer.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    picked = sources()[:2]
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, [(*s, a) for s in picked for a in ARMS]))
    for (seed, strength, mother, arm), r in made.items():
        native = r['native_polarity']
        assert r['switch_time'] == r['birth'] and r['felt_steps'] > 0, 'the corrected sign did not start at the birth'
        assert r['assigned'] == (native[::-1] if arm == 'swap_k' else native), 'assigned polarity'
        assert len(r['inside']) == 2 and clean(r), 'record or quality flags'
        print(seed, strength, mother, arm, 'completed; switch at', r['switch_time'], 'felt steps', r['felt_steps'])
    codex = codex_records()
    table = {}
    for p in codex:
        for a in ARMS:
            src = made[next(iter(k for k in made if k[3] == a))]
            table[(*p, a)] = dict(src, seed=p[0], strength=p[1], mother=p[2], inward=codex[p]['inward'])
    result = score(table, codex)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=WORKERS)
    args = parser.parse_args()
    cmd_run(args.workers) if args.cmd == 'run' else dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()
