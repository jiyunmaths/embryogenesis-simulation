"""Independent audit of Codex's entry-cue-v1 two-anchor run (requested by the user: "Codex runs; you audit").

Written while the run was in progress, before its result.json existed. Imports nothing from Codex's entry-cue modules
(entry_cue.py was edited by Codex; entry_cue_maps.py, entry_cue_part_a.py and embryo/reference_streaming.py are Codex's).
It uses only the archived reference equations (archive/study-reviews/2026-10-30-fresh-regulatory-reference/run.py:
solve_ivp dense output), embryo.regulatory_impulse and embryo.regulation.

1. Provenance: registration copy, code and input hashes, samples hashes, job manifest.
2. Independent replays (original solve_ivp path) of 12 arms: each history, fine clock, BDF, eps 0, +0.1, -0.1, +0.3.
   Compare every stored record and both anchors with Codex's saved samples.
3. Independent labels and items E1-E8 from Codex's saved concentrations, at both anchors, under the registered clock rule
   (clock-discordant items unresolved, out of the Brier) and under my draft's rule (an item holds only if both clocks hold).

Usage: OMP_NUM_THREADS=1 PYTHONPATH=. nice -n 19 python archive/study-launches/2026-11-26-entry-cue/audit/audit_entry_cue.py [--workers 2]
"""
import argparse
import hashlib
import importlib.util
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO))
from embryo.regulation import RegulatoryNetwork                       # noqa: E402
from embryo.regulatory_impulse import redistribute_first_daughters    # noqa: E402

spec = importlib.util.spec_from_file_location('archived_reference', REPO/'archive/study-reviews/2026-10-30-fresh-regulatory-reference/run.py')
R = importlib.util.module_from_spec(spec); spec.loader.exec_module(R)

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/entry-cue-v1')
STUDIES = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies')
REG = REPO/'docs/entry_cue_two_anchor_registration.json'
HERE = Path(__file__).resolve().parent
HIST, CLOCKS = (1201, 1202, 1203), ('fine', 'refined')
LADDER = (1e-6, 1e-4, 1e-3, 1e-2, 3e-2, .1, .3)
FORECAST = dict(E1=.80, E2=.85, E3=.50, E4=.60, E5=.65, E6=.55, E7=.75, E8=.40)
REPLAYS = [(h, 'fine', e, s) for h in HIST for e, s in ((0., 1), (.1, 1), (.1, -1), (.3, 1))]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def src(h, c):
    return STUDIES/'fresh-regulatory-pilot'/f'h1201_control_{c}' if h == 1201 else STUDIES/f'fresh-regulatory-h{h}'/'control'/f'h{h}_control_{c}'


def name(h, c, e, s, m='BDF'):
    return f"h{h}_{c}_eps{e:g}_{'plus' if s > 0 else 'minus'}_{m}"


def chem():
    return json.loads((STUDIES/'fresh-regulatory-pilot'/'protocol.json').read_text())['config']['chemistry']


# ---------------------------------------------------------------- independent replay (archived solve_ivp path)
def replay(arm):
    h, clock, eps, side = arm; c = chem(); d = src(h, clock)
    history, mech = R.read(d/'history.json'), R.read(d/'mechanical-events.json')
    with np.load(d/'native-geometry.npz') as z:
        arrays = dict(z)
    geos = [R.REF.Geometry(arrays, i) for i in range(32)]; maps = [R.REF.transfer(e) for e in mech]
    state = np.r_[np.array(history[0]['paths']['2']['amounts'])[0].ravel(), 0., 0., 0.]
    q, u = np.array(history[0]['q']), np.array(history[0]['u']); out = {}; last = None
    for epoch, geo in enumerate(geos):
        states, _, _ = R.integrate(geo, state, q, u, c, 'BDF', 1e-12, 1e-14, .0046875); n = len(geo.ids)
        for i, row in enumerate(history):
            if row['ids'] == geo.ids:
                k = np.flatnonzero(abs(geo.t-row['time']) < 1e-9)
                if k.size:
                    out[i] = (states[k[0], :-3]/R.REF.scales(geo.v[k[0]], c['eta'])).reshape(3, n)
        state = states[-1].copy()
        if epoch < 31:
            state, q, u, _ = R.birth(state, maps[epoch], geo.v[-1], geos[epoch+1].v[0], q, u, c['eta'])
            if epoch == 0:
                order = list(mech[0]['children']) if side > 0 else list(mech[0]['children'])[::-1]
                state, _ = redistribute_first_daughters(state, list(geos[1].ids), order, eps)
            if epoch == 30:
                last = (state[:-3]/R.REF.scales(geos[31].v[0], c['eta'])).reshape(3, 32)
    assert len(out) == 161
    return arm, {i: v.tolist() for i, v in out.items()}, last.tolist()


# ---------------------------------------------------------------- labels and items
def levels():
    c = chem(); m = RegulatoryNetwork(np.eye(32), **{k: c[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    return c['alpha']/(1+(2*c['K'])**-4), float(m.uniform()[32])


def label(conc, xm, gs, lo=.2, hi=.8):
    N, G = np.asarray(conc, float)[0], np.asarray(conc, float)[1]
    return np.where((N > hi*xm) & (G < gs), 1, np.where((N < lo*xm) & (G > gs), -1, 0))


def items_for(F):
    """F[(h, eps, side)] = (labels by address order, addresses). One clock, one anchor."""
    def bias(p, a):
        f = np.array([x[0] for x in a]); return float(np.mean(p[f == '0'] == 1)-np.mean(p[f == '1'] == 1))
    D, B, N, ok, star = {}, {}, {}, {}, {}
    for h in HIST:
        base = F[(h, 0., 1)][0]; N[(h, 0., 1)] = int((base == 1).sum()); ok[h] = [(base == 1).sum() >= 2 and (base == -1).sum() >= 2]
        for e in LADDER:
            for s in (1, -1):
                p, a = F[(h, e, s)]; D[(h, e, s)] = int((p != base).sum()); B[(h, e, s)] = bias(p, a); N[(h, e, s)] = int((p == 1).sum())
                ok[h].append((p == 1).sum() >= 2 and (p == -1).sum() >= 2)
        hits = [e for e in LADDER if max(D[(h, e, 1)], D[(h, e, -1)]) >= 4]; star[h] = hits[0] if hits else None
    mono = lambda h, s: all(x <= y for x, y in zip([0]+[D[(h, e, s)] for e in LADDER], [D[(h, e, s)] for e in LADDER]))
    it = dict(E1=all(D[(h, 1e-6, s)] == 0 for h in HIST for s in (1, -1)), E2=all(all(ok[h]) for h in HIST),
              E3=sum(B[(h, .1, 1)]-B[(h, .1, -1)] >= 1. for h in HIST) >= 2, E4=all(B[(h, .1, 1)] > 0 and B[(h, .1, -1)] < 0 for h in HIST),
              E5=all(star[h] is None or star[h] >= 1e-3 for h in HIST), E6=sum(mono(h, 1) and mono(h, -1) for h in HIST) >= 2,
              E7=all(13 <= v <= 19 for (h, e, s), v in N.items() if e <= 1e-2),
              E8=sum(max(abs(N[(h, .3, s)]-N[(h, 0., 1)]) for s in (1, -1)) >= 4 for h in HIST) >= 2)
    return {k: bool(v) for k, v in it.items()}, dict(delta={str(k): v for k, v in D.items()}, bias={str(k): v for k, v in B.items()},
                                                    n={str(k): v for k, v in N.items()}, eps_star=star)


def brier(it):
    e = [(FORECAST[k]-float(v))**2 for k, v in it.items() if v is not None]; return float(np.mean(e)) if e else None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=2); a = ap.parse_args()
    reg = json.loads(REG.read_text()); res = json.loads((OUT/'result.json').read_text()); results = json.loads((OUT/'results.json').read_text())
    by = {name(r['job']['history'], r['job']['clock'], r['job']['eps'], r['job']['side'], r['job']['method']): r for r in results}
    prov = dict(registration_copy_equal=sha(OUT/REG.name) == sha(REG), registration_sha256=sha(REG), result_registration_sha256=res.get('registration_sha256'),
                code_changed=[k for k, v in reg['code_sha256'].items() if sha(REPO/k) != v], input_changed=[k for k, v in reg['input_sha256'].items() if sha(REPO/k) != v],
                jobs=len(results), manifest_equal=sorted(json.dumps(j, sort_keys=True) for j in reg['jobs']) == sorted(json.dumps(r['job'], sort_keys=True) for r in results),
                samples_sha_ok=all(sha(OUT/'jobs'/k/'samples.json') == r['samples_sha256'] for k, r in by.items()), failures=res.get('failures'),
                runner_qualified=res.get('qualified'), runner_failed_gates=[k for k, v in res.get('gates', {}).items() if not v],
                both_anchor_check=res.get('both_anchor_check'))
    xm, gs = levels(); F = {}
    for k, r in by.items():
        j = r['job']
        if j['method'] != 'BDF':
            continue
        s = json.loads((OUT/'jobs'/k/'samples.json').read_text())
        for anchor, conc in (('t24', s[-1]['concentrations']), ('last_cleavage', r['last_cleavage']['concentrations'])):
            F[(anchor, j['clock'], j['history'], j['eps'], j['side'])] = (label(conc, xm, gs), r['addresses'])
    anchors = {}
    for anchor in ('last_cleavage', 't24'):
        per = {c: items_for({k[2:]: v for k, v in F.items() if k[0] == anchor and k[1] == c}) for c in CLOCKS}
        fi, re_ = per['fine'][0], per['refined'][0]
        registered = {k: (fi[k] if fi[k] == re_[k] else None) for k in fi}
        draft = {k: bool(fi[k] and re_[k]) for k in fi}
        anchors[anchor] = dict(fine=fi, refined=re_, registered_rule=registered, draft_rule=draft, brier_registered=brier(registered), brier_draft=brier(draft),
                               tables=dict(fine=per['fine'][1], refined=per['refined'][1]))
    with ProcessPoolExecutor(a.workers, mp_context=get_context('fork')) as ex:
        reps = list(ex.map(replay, REPLAYS))
    rep = []
    for arm, records, last in reps:
        k = name(*arm); s = json.loads((OUT/'jobs'/k/'samples.json').read_text()); r = by[k]
        worst = max(float(np.max(abs(np.log(np.asarray(records[i])/np.asarray(x['concentrations']))))) for i, x in enumerate(s))
        lc = float(np.max(abs(np.log(np.asarray(last)/np.asarray(r['last_cleavage']['concentrations'])))))
        rep.append(dict(arm=list(arm), records_max_log=worst, last_cleavage_max_log=lc,
                        t24_labels_equal=bool((label(records[160], xm, gs) == label(s[-1]['concentrations'], xm, gs)).all()),
                        last_labels_equal=bool((label(last, xm, gs) == label(r['last_cleavage']['concentrations'], xm, gs)).all())))
    audit = dict(provenance=prov, anchors=anchors, runner_items=res.get('items'), runner_unresolved=res.get('unresolved'), replays=rep,
                 replay_max_log=max(x['records_max_log'] for x in rep), replay_labels_equal=all(x['t24_labels_equal'] and x['last_labels_equal'] for x in rep))
    (HERE/'audit.json').write_text(json.dumps(audit, indent=1, default=str)); print(json.dumps(dict(provenance=prov, replay_max_log=audit['replay_max_log'],
          replay_labels_equal=audit['replay_labels_equal'], anchors={k: dict(registered=v['registered_rule'], draft=v['draft_rule']) for k, v in anchors.items()}), indent=1, default=str))


if __name__ == '__main__':
    main()
