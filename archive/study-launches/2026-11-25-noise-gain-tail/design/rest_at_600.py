"""Design check, PILOT seed only: how still the state is at t = 450, 600 (BDF continuation from t = 60), slowest pilot batches. Rates and class agreement with t = 3000 only."""
import json, numpy as np
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from scipy.integrate import solve_ivp
from benchmarks.stage_response import commitment_speed as M, high_both_progenitor as H, noise_gain_map as Q
from long_tail_pilot import jac_fd
T = [('none', 100, .2), ('none', 400, .05), ('none', 100, .1), ('kin2x0.5', 25, .05), ('kin2x0.5', 400, .1), ('vsn1x2', 25, .0), ('vsn1x2', 25, .05)]
def job(task):
    k, o, c = task; hist = list(range(48)); gains = Q.gain_matrix(c, Q.PILOT_SEED, hist); fac = M.factors(k); p, l = M.modify(fac); pub = H.params()
    lev = Q.integrate(k, o, gains, hist, Q.PILOT_SEED, 60, 60)[0]; sc = np.r_[np.tile(M.scale_bounds(fac), 16), M.start_point()['F']]; out = {450: [], 600: []}; same = {450: True, 600: True}; eig = []
    for b in lev:
        for h in hist:
            def rhs(t, s):
                dx, dF, _ = H.drift(p, l, s[:64].reshape(16, 4), s[64], np.zeros(16), gains[h]); return np.r_[dx.ravel(), dF]
            r = solve_ivp(rhs, (60., 3000.), np.r_[b.x[h].ravel(), b.F[h]], method='BDF', rtol=1e-12, atol=1e-14, t_eval=[450., 600., 3000.], max_step=5.); Y = r.y.T
            cl = M.classes(pub, Y[:, :64].reshape(3, 16, 4))
            for i, t in enumerate((450, 600)): out[t].append(float(np.abs(rhs(0, Y[i])/sc).max())); same[t] &= bool((cl[i] == cl[-1]).all())
            eig.append(float(np.linalg.eigvals(jac_fd(rhs, Y[1])).real.max()))
    return dict(task=task, rate450=max(out[450]), rate600=max(out[600]), same450=same[450], same600=same[600], eig600=max(eig))
if __name__ == '__main__':
    with ProcessPoolExecutor(7, mp_context=get_context('fork')) as ex:
        for r in ex.map(job, T): print(json.dumps(r), flush=True)
    R = [json.loads(x) for x in open('archive/study-launches/2026-11-25-noise-gain-tail/design/long_tail_pilot.txt')]
    print('pilot totals, fine', {e: sum(r['levels'][0]['late'][e] for r in R) for e in ('100', '150', '200', '250', '300')}, 'coarse', {e: sum(r['levels'][1]['late'][e] for r in R) for e in ('100', '150', '200', '250', '300')})
    print('batches with a change after t = 200 at either level', [Q.name_of(tuple(r['task'])) for r in R if any(v['late']['200'] for v in r['levels'])], 'latest', max(v['latest'][-1] for r in R for v in r['levels']), 'worst eig', max(v['eig_max'] for r in R for v in r['levels']), 'worst end rate', max(v['rate_end'] for r in R for v in r['levels']), 'worst rate at 300', max(v['rate_300_max'] for r in R for v in r['levels']))
