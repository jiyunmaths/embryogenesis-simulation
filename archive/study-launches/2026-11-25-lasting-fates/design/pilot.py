"""Design pilot (pilot seed 20261206 only; disclosed in the draft): published kinetics, gain CV 0.15, Omega 25 and 100,
8 histories, noise on for 300 units. Reports formation time and the scale of N<->G switching, fine level, to set the window."""
import json, sys, numpy as np
from benchmarks.stage_response import noise_gain_map as G
PILOT, U = 20261206, 300
out = {}
for om in (25, 100):
    gains = G.gain_matrix(.15, PILOT, range(8))
    lev, cls, GN, T, st = G.integrate('none', om, gains, range(8), PILOT, U, U)
    c = cls[0]                                   # fine: samples x histories x cells; 0 N, 1 G
    both = ((c == 0).sum(-1) >= 2) & ((c == 1).sum(-1) >= 2)
    form = [float(T[np.flatnonzero(both[:, h])[0]]) if both[:, h].any() else None for h in range(c.shape[1])]
    # last committed class (N or G) carried forward; a switch = change of that label
    lab = np.where((c == 0) | (c == 1), c, -1).astype(int)
    for s in range(1, len(lab)):
        lab[s] = np.where(lab[s] < 0, lab[s-1], lab[s])
    win = (T >= 150) & (T <= U)
    L = lab[win]; sw = ((L[1:] != L[:-1]) & (L[1:] >= 0) & (L[:-1] >= 0)).sum()
    cells = (L[0] >= 0).sum()
    lag = int(round(7.2/0.125)); idx = np.flatnonzero(win)
    same = [(lab[i+lag] == lab[i])[lab[i] >= 0].mean() for i in idx[::40] if i+lag < len(lab)]
    frac = {k: float((c[-1] == v).mean()) for k, v in (('N', 0), ('G', 1), ('other', 2))}
    out[om] = dict(formation=form, switches_150_300=int(sw), labelled_cells=int(cells), switches_per_cell_per_100u=float(sw/cells/1.5),
                   same_label_after_24h=float(np.mean(same)), end_fractions=frac,
                   hits=max(float((b.hits/np.maximum(b.cell_steps,1)).max()) for b in lev),
                   fine_coarse_end=float((cls[0, -1] != cls[1, -1]).mean()))
    print(om, json.dumps(out[om]), flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
