"""Design-stage pilot: abrupt release at lower Omega (pilot histories 990-995, never for a registered run)."""
import numpy as np, sys, time
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import overlap_timescale_check as T
for om in (100., 30., 10., 3.):
    H.OMEGA = om; t = time.time()
    H.ABRUPT_NOISE = 150
    import tempfile, pathlib
    d = pathlib.Path(tempfile.mkdtemp()); (d/'cases').mkdir()
    rows = H.run_batch('abrupt', 0., 'sham', range(990, 996), d, horizon=200)
    c = np.load(d/rows[0]['file'])['cls'][0]
    s = T.fraction_series(c)
    e = c[-1]; both = sum((e[h] == 0).any() and (e[h] == 1).any() for h in range(6))
    print(f'Omega {om:5.0f}: D {T.duration(s)} first<=.77 {np.flatnonzero(s<=.77)[:1]+1} end coexpr {s[-1]:.2f} both lineages {both}/6 N,G,C,O,HB {[int((e==k).sum()) for k in range(5)]} hits {max(v["hit_fraction"] for r in rows for v in r["levels"]):.4f} {time.time()-t:.0f}s', flush=True)
