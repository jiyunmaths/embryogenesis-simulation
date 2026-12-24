"""Independent scorer for lasting-fates-v1, written before any registered outcome exists.

Reads the saved cases and result.json, recomputes the fine-level quantities without the runner's readout code, scores L1-L10 and Brier, and compares
with the runner's items. Lines and forecasts are typed here from the draft, not imported.
Usage: PYTHONPATH=. python archive/study-launches/2026-11-25-lasting-fates/design/score_lasting_fates.py OUTPUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np

KIN = ('none', 'kin2x0.5', 'vsn1x2')
FORECAST = dict(L1=.93, L2=.80, L3=.75, L4=.85, L5=.85, L6=.70, L7=.60, L8=.55, L9=.85, L10=.65)
EPS = 1e-12


def name(k, o, c, noise):
    return f'{k}-O{o}-CV{c:.2f}-{noise}'


def carry(cls):
    """Forward-filled N/G label via cumulative index of the last N or G sample."""
    c = np.asarray(cls); good = (c == 0) | (c == 1); S = c.shape[0]
    idx = np.where(good, np.arange(S).reshape((S,)+(1,)*(c.ndim-1)), -1); last = np.maximum.accumulate(idx, axis=0)
    lab = np.take_along_axis(c, np.maximum(last, 0), axis=0).astype(int); lab[last < 0] = -1
    return lab


def quantities(cls, T):
    i0 = int(round(200/.125)); i1 = int(round(600/.125)); assert abs(T[i0]-200) < EPS and abs(T[i1]-600) < EPS
    W = carry(cls)[i0:i1+1]; start = W[0] >= 0
    changes = ((np.diff(W, axis=0) != 0) & (W[:-1] >= 0)).sum()
    r = 100.*changes/(start.sum()*400) if start.sum() else None
    lagged = W[58:]; base = W[:-58]; m = base >= 0
    P24 = float((lagged[m] == base[m]).mean()) if m.any() else None
    K400 = float((W[-1] == W[0])[start].mean()) if start.any() else None
    dN = float(np.mean(np.abs((cls[i1] == 0).mean(1)-(cls[i0] == 0).mean(1))))
    return dict(r=r, P24=P24, K400=K400, dN=dN, switches=int(changes))


def main(out):
    out = Path(out); res = json.loads((out/'result.json').read_text()); Q = {}
    for k in KIN:
        for o in (25, 50, 100):
            for c in (0., .15, .30):
                for noise in (('white', 'coloured') if (o, c) == (25, .15) else ('white',)):
                    with np.load(out/'cases'/f'{name(k, o, c, noise)}.npz') as f:
                        Q[(k, o, c, noise)] = quantities(f['cls'][0], f['times'])
    w = lambda k, o, c: Q[(k, o, c, 'white')]
    ok = lambda x: x is not None
    def colour(k):
        a, b = w(k, 25, .15), Q[(k, 25, .15, 'coloured')]
        if not (ok(a['r']) and ok(b['r'])):
            return False
        return b['switches'] >= 3 if a['switches'] == 0 else b['r'] >= 2*a['r']-EPS
    L = dict(L1=ok(w('none', 25, .15)['P24']) and w('none', 25, .15)['P24'] >= .99-EPS,
             L2=ok(w('none', 25, 0.)['P24']) and w('none', 25, 0.)['P24'] >= .99-EPS,
             L3=ok(w('kin2x0.5', 25, .15)['P24']) and w('kin2x0.5', 25, .15)['P24'] >= .99-EPS,
             L4=ok(w('vsn1x2', 25, .15)['P24']) and w('vsn1x2', 25, .15)['P24'] >= .99-EPS,
             L5=ok(w('none', 25, .15)['K400']) and w('none', 25, .15)['K400'] >= .90-EPS,
             L6=all(ok(w(k, 25, .15)['r']) and ok(w(k, 100, .15)['r']) and w(k, 25, .15)['r'] > w(k, 100, .15)['r'] for k in KIN),
             L7=sum(colour(k) for k in KIN) >= 2,
             L8=all(ok(w(k, 25, .30)['r']) and ok(w(k, 25, 0.)['r']) and w(k, 25, .30)['r'] <= w(k, 25, 0.)['r']+EPS for k in KIN),
             L9=w('none', 25, .15)['dN'] <= .05+EPS,
             L10=all(ok(v['P24']) and v['P24'] >= .98-EPS for t, v in Q.items() if t[3] == 'white'))
    L = {k: bool(v) for k, v in L.items()}
    b = float(np.mean([(FORECAST[k]-L[k])**2 for k in FORECAST]))
    agree = res.get('items') == L
    print(json.dumps(dict(qualified=res.get('qualified'), gates=res.get('gates'), items=L, runner_items=res.get('items'), agree=agree, brier=b,
                          runner_brier=res.get('brier'), quantities={name(*t): v for t, v in Q.items()}), indent=1))
    return L, b, agree


if __name__ == '__main__':
    main(sys.argv[1])
