"""Independent scorer for entry-cue-v1 Part A, written before any registered outcome.

Reads results.json and every job's samples.json, classifies the final (t = 24) cells with its own code
(N-high: N > 0.8 xm and G < g*; G-high: N < 0.2 xm and G > g*; xm = alpha/(1+(2K)^-4), g* the uniform G level),
recomputes changed cells, lineage bias, sign effect, eps*, N counts, the items with the two-clock rule, and Brier.
Ladder, lines and forecasts are typed from docs/entry_cue_protocol_DRAFT.md, not imported from the runner.

Usage: PYTHONPATH=. python archive/study-launches/2026-11-26-entry-cue/design/score_entry_cue.py <output>
"""
import json
import sys
from pathlib import Path

import numpy as np

FORECAST = dict(E1=.80, E2=.85, E3=.50, E4=.60, E5=.65, E6=.55, E7=.75, E8=.40)
HIST = (1201, 1202, 1203)
LADDER = (1e-6, 1e-4, 1e-3, 1e-2, 3e-2, .1, .3)
CHEM = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-pilot/protocol.json')


def levels(n=32):
    """xm from the circuit constants; g* = the uniform G level of the n-cell circuit (the only import from the model)."""
    from embryo.regulation import RegulatoryNetwork
    c = json.loads(CHEM.read_text())['config']['chemistry']
    m = RegulatoryNetwork(np.eye(n), **{k: c[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    return c['alpha']/(1+(2*c['K'])**-4), float(m.uniform()[n])


def classify(conc, xm, gs, lo=.2, hi=.8):
    N, G = np.asarray(conc, float)[0], np.asarray(conc, float)[1]
    out = np.zeros(len(N), int)
    out[(N > hi*xm) & (G < gs)] = 1
    out[(N < lo*xm) & (G > gs)] = -1
    return out


def per_clock(F, clock):
    """F[(h, clock, eps, side)] = (profiles, addresses) for BDF. Returns item outcomes for one clock."""
    nN = lambda p: int(np.sum(p == 1))
    def bias(p, a):
        first = np.array([x[0] for x in a]); return float(np.mean(p[first == '0'] == 1)-np.mean(p[first == '1'] == 1))
    D, B, Nc, both, star = {}, {}, {}, {}, {}
    for h in HIST:
        base, _ = F[(h, clock, 0., 1)]
        Nc[(h, 0., 1)] = nN(base); both[h] = [nN(base) >= 2 and int(np.sum(base == -1)) >= 2]
        for e in LADDER:
            for s in (1, -1):
                p, a = F[(h, clock, e, s)]
                D[(h, e, s)] = int(np.sum(p != base)); B[(h, e, s)] = bias(p, a); Nc[(h, e, s)] = nN(p)
                both[h].append(nN(p) >= 2 and int(np.sum(p == -1)) >= 2)
        hits = [e for e in LADDER if D[(h, e, 1)] >= 4 or D[(h, e, -1)] >= 4]; star[h] = hits[0] if hits else None
    def mono(h, s):
        seq = [0]+[D[(h, e, s)] for e in LADDER]; return all(seq[i] <= seq[i+1] for i in range(len(seq)-1))
    return dict(
        E1=all(D[(h, 1e-6, s)] == 0 for h in HIST for s in (1, -1)),
        E2=all(all(both[h]) for h in HIST),
        E3=sum(B[(h, .1, 1)]-B[(h, .1, -1)] >= 1. for h in HIST) >= 2,
        E4=all(B[(h, .1, 1)] > 0 and B[(h, .1, -1)] < 0 for h in HIST),
        E5=all(star[h] is None or star[h] >= 1e-3 for h in HIST),
        E6=sum(mono(h, 1) and mono(h, -1) for h in HIST) >= 2,
        E7=all(13 <= Nc[(h, e, s)] <= 19 for h in HIST for e in (0.,)+LADDER for s in (1, -1) if (h, e, s) in Nc and e <= 1e-2),
        E8=sum(max(abs(Nc[(h, .3, s)]-Nc[(h, 0., 1)]) for s in (1, -1)) >= 4 for h in HIST) >= 2), dict(delta=D, bias=B, n=Nc, eps_star=star)


def score(out):
    out = Path(out); res = json.loads((out/'result.json').read_text())
    if not res.get('qualified'):
        return dict(qualified=False, items=None, runner_items=res.get('items'), agree=None, brier=None)
    results = json.loads((out/'results.json').read_text()); xm, gs = levels(); F = {}
    for r in results:
        j = r['job']
        if j['method'] != 'BDF':
            continue
        name = f"h{j['history']}_{j['clock']}_eps{j['eps']:g}_{'plus' if j['side'] > 0 else 'minus'}_{j['method']}"
        samples = json.loads((out/'jobs'/name/'samples.json').read_text()); last = samples[-1]
        assert abs(last['time']-24.) < 1e-9 and last['ids'] == r['final_ids']
        F[(j['history'], j['clock'], j['eps'], j['side'])] = (classify(last['concentrations'], xm, gs), r['addresses'])
    a, ta = per_clock(F, 'fine'); b, tb = per_clock(F, 'refined')
    it = {k: bool(a[k]) if a[k] == b[k] else None for k in a}
    errors = [(FORECAST[k] - value)**2 for k, value in it.items() if value is not None]
    br = float(np.mean(errors)) if errors else None
    return dict(qualified=True, items=it, runner_items=res['items'], agree=it == res['items'], fine=a, refined=b, brier=br, runner_brier=res.get('brier'),
                eps_star=dict(fine=ta['eps_star'], refined=tb['eps_star']))


if __name__ == '__main__':
    print(json.dumps(score(sys.argv[1]), indent=1, default=str))
