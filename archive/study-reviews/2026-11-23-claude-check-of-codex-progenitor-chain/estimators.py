"""Post hoc: same noisy readings, kinetics, integrator and 16-unit rule as Codex's noise study; only the gain estimate changes.
Arms: one (gain=1), clip (inversion clipped to 0.78-1.28, about +-2.5 SD of the CV-0.1 lognormal), post (posterior mean under
the CV-0.1 gain prior, steady branches as likelihood). Known prior spread is an assumption, as the kinetics already are."""
import sys, json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import fsolve
from benchmarks.stage_response import progenitor_snapshot_noise as NZ
sys.path.insert(0, 'archive/study-reviews/2026-11-23-claude-check-of-codex-progenitor-chain')
import branches as b
GG = np.exp(np.linspace(np.log(.6), np.log(1.65), 301)); SIG = np.sqrt(np.log1p(.01))
def tracks():
    SS = np.linspace(.012, .075, 1261); out = {}
    for c in 'CGN':
        y0 = [y for y in b.stable(.030, 7) if b.cls(y) == c][0]; arr = np.full((len(SS), 2), np.nan); k0 = int(np.argmin(abs(SS-.030)))
        for rng in (range(k0, len(SS)), range(k0, -1, -1)):
            y = y0
            for k in rng:
                z, _, ok, _ = fsolve(b.f, y, args=(SS[k],), full_output=True, xtol=1e-12)
                if ok != 1 or abs(b.f(z, SS[k])).max() > 1e-9 or abs(z[:2]-y[:2]).max() > .12: break
                J = b.H.numjac(lambda q: b.f(q, SS[k]), z)
                if np.linalg.eigvals(J).real.max() >= 0: break
                arr[k] = z[:2]; y = z
        out[c] = arr
    return SS, out
SS, TR = tracks()
def posterior(m, F, cv):
    s = np.sqrt(np.log1p(cv**2)); S = GG*F/(2+F); lp = -.5*((np.log(GG)+.5*SIG**2)/SIG)**2; L = np.full((len(m), 3, len(GG)), -np.inf)
    for a, c in enumerate('CGN'):
        for q in (0, 1):
            pass
        P = np.column_stack([np.interp(S, SS, TR[c][:, q], left=np.nan, right=np.nan) for q in (0, 1)]); ok = np.isfinite(P).all(1)
        d = (np.log(m)[:, None, :]+.5*s*s-np.log(P[ok])[None])/s; L[:, a, ok] = lp[ok]-.5*(d**2).sum(2)
    w = np.exp(L-L.max((1, 2), keepdims=True)).sum(1); return np.exp((w*np.log(GG)).sum(1)/w.sum(1))
def one(h):
    f, rf, ts = NZ.source_files(h); z, ref, t = np.load(f), np.load(rf), np.load(ts)
    M, F0, keep, ros, gt = z['markers'], float(z['f0']), z['N_keep'], z['roster'], t['gain']
    tags = np.flatnonzero(ros == 'C'); ix = np.flatnonzero(ros[keep] == 'C')
    e = ref['radau'][-1, :-3].reshape(-1, 4)[ix]; truth = NZ.parent.parent.model.bands(e[:, 0], e[:, 1]) if len(ix) else np.array([], str)
    Fr = ref['radau'][:, -3]; use = NZ.T <= 100
    p, l = NZ.parent.parent.model.params(), NZ.parent.parent.model.ligand()
    pp, ll = np.array([p[k] for k in NZ.P_NAMES]), np.array([l[k] for k in NZ.L_NAMES]); out = []
    for cv in NZ.LEVELS[1:]:
        for j in range(16):
            m, F = NZ.observe(M, F0, cv, 'joint', h, j); inf, bd = NZ.parent.infer_gains(m, F, p)
            for nm, g in (('inferred', inf), ('one', np.ones(16)), ('clip', np.clip(inf, .78, 1.28)), ('post', posterior(m, F, cv))):
                path = NZ.integrate(m[keep], F, g[keep], pp, ll); c, d = NZ.calls(path, g[keep], ix)
                r = dict(h=h, cv=cv, j=j, arm=nm, early=float(np.trapezoid(abs(path[use, -1]-Fr[use])/F0, NZ.T[use])/100),
                         ge=float(np.median(abs(g/gt-1))), bd=int(bd.sum()))
                for k, v in (('dur', c), ('dir', d)):
                    v = NZ.BANDS[v] if len(ix) else np.array([], str); P = truth == 'N'; Q = v == 'N'
                    r[k] = [int((P & Q).sum()), int((~P & Q).sum()), int((~P & ~Q).sum()), int((P & ~Q).sum())]
                out.append(r)
    return out
if __name__ == '__main__':
    for c in 'CGN': k = np.isfinite(TR[c][:, 0]); print(c, SS[k].min(), SS[k].max())
    with ProcessPoolExecutor(8) as ex: rows = [r for q in ex.map(one, NZ.IDS) for r in q]
    json.dump(rows, open(Path(sys.argv[1])/'estimators.json', 'w'))
    print('cv arm | dur sens FPR early% gainerr% pass | direct sens FPR')
    for cv in NZ.LEVELS[1:]:
        for nm in ('inferred', 'one', 'clip', 'post'):
            g = [r for r in rows if r['cv'] == cv and r['arm'] == nm]; q = np.sum([r['dur'] for r in g], 0); d = np.sum([r['dir'] for r in g], 0)
            s, f, er = q[0]/(q[0]+q[3]), q[1]/(q[1]+q[2]), np.mean([r['early'] for r in g])
            print(cv, nm, '| %.3f %.4f %.2f %.2f %s | %.3f %.4f' % (s, f, 100*er, 100*np.median([r['ge'] for r in g]), s >= .8 and f <= .15 and er <= .025, d[0]/(d[0]+d[3]), d[1]/(d[1]+d[2])))
