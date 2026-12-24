"""Design check for the noise-gain repeat, PILOT seed 20261206 only (no registered seed). Euler noise phase to t = 60 (as registered in v1), then BDF to t = 3000.
Prints only: when cells last change class, whether end states are at rest and stable, and solver checks. No S, V, both-lineage or N-share value is computed or printed."""
import sys, json, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from scipy.integrate import solve_ivp
from benchmarks.stage_response import commitment_speed as M, high_both_progenitor as H, noise_gain_map as Q
END = 3000

def jac_fd(f, y, eps=1e-7):
    f0 = f(0., y); J = np.empty((y.size, y.size))
    for j in range(y.size):
        d = eps*max(1., abs(y[j])); e = y.copy(); e[j] += d; J[:, j] = (f(0., e)-f0)/d
    return J

def job(task):
    k, o, c = task; t0 = time.time(); hist = list(range(Q.HISTORIES)); gains = Q.gain_matrix(c, Q.PILOT_SEED, hist); fac = M.factors(k); p, l = M.modify(fac)
    lev, _, _, _, _ = Q.integrate(k, o, gains, hist, Q.PILOT_SEED, 60, 60); pub = H.params(); sc = np.r_[np.tile(M.scale_bounds(fac), H.N0), M.start_point()['F']]
    out = dict(task=list(task), levels=[])
    for li, b in enumerate(lev):
        last, rates, eig, prev, ok, changes = [], [], [], [], True, []
        for h in hist:
            g = gains[h]
            def rhs(t, s):
                dx, dF, _ = H.drift(p, l, s[:64].reshape(16, 4), s[64], np.zeros(16), g); return np.r_[dx.ravel(), dF]
            y0 = np.r_[b.x[h].ravel(), b.F[h]]; te = np.arange(60., END+1)
            r = solve_ivp(rhs, (60., END), y0, method='BDF', rtol=1e-9, atol=1e-11, t_eval=te); ok &= r.success; Y = r.y.T
            cl = M.classes(pub, Y[:, :64].reshape(len(Y), 16, 4)); d = cl[1:] != cl[:-1]
            la = np.where(d.any(0), te[1:][d.shape[0]-1-np.argmax(d[::-1], axis=0)], 0.); last.append(la)
            for cell in np.flatnonzero(la > 200): changes.append([int(h), int(cell), float(la[cell]), [int(v) for v in cl[[0, 140, 240, -1], cell]], float(g[cell])])
            rates.append(float(np.abs(rhs(0., Y[-1])/sc).max())); eig.append(float(np.linalg.eigvals(jac_fd(rhs, Y[-1])).real.max()))
            i300 = np.flatnonzero(te == 300)[0]; prev.append(float(np.abs(rhs(0., Y[i300])/sc).max()))
        L = np.concatenate(last)
        out['levels'].append(dict(late={str(e): int((L > e).sum()) for e in (100, 150, 200, 250, 300, 400, 600, 1000, 2000)}, latest=np.sort(L)[-3:].tolist(), rate_end=max(rates), rate_300_max=max(prev), rate_300_med=float(np.median(prev)),
                                  eig_max=max(eig), n_unstable=int((np.array(eig) > -1e-6).sum()), success=bool(ok), changes=changes))
    out['seconds'] = time.time()-t0
    return out

if __name__ == '__main__':
    with ProcessPoolExecutor(6, mp_context=get_context('fork')) as ex:
        for r in ex.map(job, Q.tasks()):
            print(json.dumps(r), flush=True)
