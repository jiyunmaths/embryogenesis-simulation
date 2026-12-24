"""Numerical pilot: pilot seed 20261129, histories 950-953; prints gate values only, no fates, for Omega 25, 100, 400 (high_both_progenitor.OMEGA set per process)."""
import sys, time
import numpy as np
from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
Om, kin = float(sys.argv[1]), sys.argv[2]; H.OMEGA = Om; t0 = time.time()
row = M.run_batch((kin, 'b', 'main'), range(950, 954), seed=M.PILOT_SEED); lv = row['levels']
f = lambda v: np.array([(np.array(v['end_cls']) == k).mean() for k in range(4)])
print(f'Omega {Om:.0f} {kin}: hit {max(v["hit_fraction"] for v in lv):.4f} (0.05) rate {max(v["projection_rate"] for v in lv):.5f} (0.005) budget {max(v["budget"] for v in lv):.1e} fine-coarse end {np.abs(f(lv[0])-f(lv[1])).max():.3f} (0.03) per-cell end agreement {(np.array(lv[0]["end_cls"]) == np.array(lv[1]["end_cls"])).mean():.3f} tail {[v["constant_tail"] for v in lv]} {time.time()-t0:.0f} s', flush=True)
