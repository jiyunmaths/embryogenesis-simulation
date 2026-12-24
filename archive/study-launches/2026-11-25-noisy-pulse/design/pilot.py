"""Numerical pilot, seed 20261211 (not the study's seed). Prints gate values only: kernel identity with the parent, budget, projection, timestep agreement of class fractions, settling. No fate counts, no origin statistics."""
import sys, time, json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from numba import njit
from benchmarks.stage_response import fresh_feedback_pulse as P
from benchmarks.stage_response import fresh_reverse_pulse as R
from benchmarks.stage_response.candidate1_subsets import hill4
from embryo.noise_formation import activity_bands
SEED, FINE, NOISE, TOTAL = 20261211, P.FINE, 200, 700
LIVE = -1.


@njit(nogil=True)
def advance(x, ligand, z, scale, cue, dt, pars, steps):
    """Parent's intact-feedback update with per-cell perceived ligand (cue < 0: live pool) and noise scale 1/Omega (0: off)."""
    (vg1, vg2, vn1, vn2, vr1, vr2, va, vin, kg, kn, kr, ke, kgg, kng, ken, knn, kgn, kgr, knr, kd, ka, ki, vf, kf, kdf, basal) = pars
    ke3, ken3 = ke**3, ken**3; kgg4, kng4, knn4, kgn4, kf4 = kgg**4, kng**4, knn**4, kgn**4, kf**4
    produced = lost = 0.; clips = 0
    for step in range(steps):
        source = 0.
        for c in range(len(x)):
            g, n, r, e = x[c]; e3 = e**3; lig = ligand if cue[c] < 0 else cue[c]
            pg = (vg1*e3/(ke3+e3)+vg2*hill4(g, kgg4))*(1-hill4(n, kng4)); pn = (vn1*(1-e3/(ken3+e3))+vn2*hill4(n, knn4))*(1-hill4(g, kgn4))
            pr = vr2*g/(kgr+g)+vr1*(1-n/(knr+n)); dg, dn, dr = kg*g, kn*n, kr*r
            de = va*r*lig/(lig+kd)*(1-e)/(ka+1-e)-vin*e/(ki+e); source += basal+vf*hill4(n, kf4)
            g, n, r, e = g+dt*(pg-dg), n+dt*(pn-dn), r+dt*(pr-dr), e+dt*de
            if scale > 0:
                g += np.sqrt(dt*(pg+dg)*scale)*z[step, c, 0]; n += np.sqrt(dt*(pn+dn)*scale)*z[step, c, 1]; r += np.sqrt(dt*(pr+dr)*scale)*z[step, c, 2]
            clips += int(g < 0)+int(n < 0)+int(r < 0)+int(e < 0)+int(e > 1)
            x[c, 0], x[c, 1], x[c, 2], x[c, 3] = max(0., g), max(0., n), max(0., r), min(1., max(0., e))
        added, removed = dt*source/len(x), dt*kdf*ligand; ligand += added-removed; produced += added; lost += removed
    return ligand, produced, lost, clips


def tissue(prep, rep, arm, omega, x0, pool0, cue_val, pulse_units, target=None):
    rng = np.random.default_rng([SEED, prep, rep]); stride = round(1/FINE); out = []
    states = [np.array(x0), np.array(x0)]; pools = [pool0, pool0]; tot = np.zeros((2, 3)); C = [[], []]; cue = np.full(16, LIVE)
    # pulse of 24 h or 48 h is not a whole number of units: use whole fine steps
    on = np.full(16, LIVE)
    if cue_val is not None: on[slice(None) if target is None else target] = cue_val
    steps_total = round(pulse_units/FINE); steps_total -= steps_total % 2
    pos, n_noise = 0, round((NOISE)/FINE); empty = np.empty((0, 16, 3))
    def go(n, c, noisy):
        z = rng.standard_normal((n, 16, 3)) if noisy else empty; zc = (z[::2]+z[1::2])/np.sqrt(2) if noisy else empty; s = 1/omega if noisy and omega else 0.
        for lv, (zz, d) in enumerate(((z, 1), (zc, 2))):
            pools[lv], a, b, k = advance(states[lv], pools[lv], zz, s, c, FINE*d, P.VALUES, n//d); tot[lv] += [a, b, k]
    left = steps_total
    while left: n = min(left, 1600); go(n, on, True); left -= n
    for t in range(TOTAL):
        go(1600, cue, t < NOISE)
        for lv in (0, 1): C[lv].append(activity_bands(states[lv][:, 0], states[lv][:, 1], P.BOUNDS))
    res = []
    for lv in (0, 1):
        c = np.array(C[lv]); ch = np.flatnonzero((c[1:] != c[:-1]).any(1)); drift, _ = P.unpack(P.rhs(P.pack(states[lv][None], [pools[lv]]), (1., 1.), None))
        res.append(dict(last_change=int(ch[-1]+1) if ch.size else 0, rate=float(np.abs(drift/P.BOUNDS).max()), budget=float(abs(pools[lv]-pool0-tot[lv, 0]+tot[lv, 1])), clips=float(tot[lv, 2]), end=np.bincount(c[-1], minlength=4).tolist(), tail=bool((c[-101:] == c[-1]).all())))
    return dict(arm=arm, omega=omega, prep=prep, levels=res)


ARMS = {'sham': (None, 0.), 'high48': (.2, 48/P.CLOCK), 'low24': (0., 24/P.CLOCK), 'one_high48': (.2, 48/P.CLOCK), 'one_low24': (0., 24/P.CLOCK), 'fresh': (None, 48/P.CLOCK)}


def job(a):
    arm, k, om, rep = a; ids, start, origins = R.source('fine'); x0 = start[k, :-1].reshape(16, 4); pool = float(start[k, -1]); v, dur = ARMS[arm]
    if arm == 'fresh': x0, pool = np.broadcast_to(P.X0, (16, 4)).copy(), P.F0
    tgt = None
    if arm.startswith('one'): tgt = int(np.flatnonzero(origins[k] == (0 if 'high' in arm else 1))[0])
    return tissue(int(ids[k]), rep, arm, om, x0, pool, v, dur, tgt)


if __name__ == '__main__':
    rng = np.random.default_rng(1); x = P.X0*rng.uniform(.4, 1.4, (16, 4)); z = rng.standard_normal((64, 16, 3)); a, b = x.copy(), x.copy()
    r1 = P.advance(a, .06, z, True, FINE, P.VALUES, P.ANCHOR, (1., 1.), 64); r2 = advance(b, .06, z, .01, np.full(16, LIVE), FINE, P.VALUES, 64); print('kernel equals parent (max diff)', float(np.abs(a-b).max()), abs(r1[0]-r2[0]))
    t0 = time.time(); jobs = [(arm, k, om, 0) for arm in ARMS for om in (100., 400.) for k in range(0, 40, 4)]
    with ProcessPoolExecutor(3) as ex: res = list(ex.map(job, jobs, chunksize=2))
    for arm in ARMS:
        for om in (100., 400.):
            r = [q for q in res if q['arm'] == arm and q['omega'] == om]; e = [np.sum([q['levels'][lv]['end'] for q in r], 0)/(16*len(r)) for lv in (0, 1)]
            hits = max(q['levels'][0]['clips']/(16*5*(round(ARMS[arm][1]/FINE)+TOTAL*1600)) for q in r)
            print(arm, om, 'fine/coarse class-fraction diff %.3f' % np.abs(e[0]-e[1]).max(), 'last change', sorted((q['levels'][0]['last_change'] for q in r), reverse=True)[:4], 'tail const', sum(q['levels'][lv]['tail'] for q in r for lv in (0, 1)), '/', 2*len(r),
                  'max rate %.1e' % max(l['rate'] for q in r for l in q['levels']), 'budget %.0e' % max(l['budget'] for q in r for l in q['levels']), 'clip frac %.1e' % hits)
    print('seconds', round(time.time()-t0), 'histories', len(jobs))
