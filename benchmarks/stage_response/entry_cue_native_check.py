"""Independent native-knot RK4 cross-check of the two signed-cue lineage maps."""
import numpy as np
from numba import njit
from benchmarks.stage_response import entry_cue as E
from benchmarks.stage_response import entry_cue_maps as M


@njit
def rhs(y, v, g, q, u, params):
    eta, theta, alpha, K, tg, tf, length2 = params
    n, arms = y.shape[1:]
    N = y[0] / v.reshape((n, 1))
    F = y[2] / (eta * v.reshape((n, 1)))
    dy = np.empty_like(y)
    for i in range(n):
        for a in range(arms):
            G = y[1, i, a] / v[i]
            z = F[i, a] * G / (K*K)
            dy[0, i, a] = v[i] * alpha / (1 + z*z) - y[0, i, a]
            dy[1, i, a] = (v[i] * F[i, a] / (1 + N[i, a]**2) - y[1, i, a]) / tg
            dy[2, i, a] = (q[i]*N[i, a] - theta*y[2, i, a] - u[i]*F[i, a]) / tf
    for i in range(n):
        for j in range(i):
            weight = g[i, j] * length2 / tf
            if weight:
                for a in range(arms):
                    flux = weight * (F[j, a] - F[i, a])
                    dy[2, i, a] += flux
                    dy[2, j, a] -= flux
    return dy


@njit
def epoch(y, times, volumes, graphs, q, u, params, record_indices):
    records = np.empty((len(record_indices), *y.shape))
    cursor = 0
    for k in range(len(times)):
        if cursor < len(record_indices) and record_indices[cursor] == k:
            records[cursor] = y
            cursor += 1
        if k + 1 == len(times):
            break
        dt = times[k+1] - times[k]
        v0, v1, g0, g1 = volumes[k], volumes[k+1], graphs[k], graphs[k+1]
        vm, gm = .5 * (v0+v1), .5 * (g0+g1)
        a = rhs(y, v0, g0, q, u, params)
        b = rhs(y + .5*dt*a, vm, gm, q, u, params)
        c = rhs(y + .5*dt*b, vm, gm, q, u, params)
        d = rhs(y + dt*c, v1, g1, q, u, params)
        y = y + (dt/6.) * (a + 2*b + 2*c + d)
        if not np.isfinite(y).all() or np.min(y) <= 0:
            raise ValueError('Invalid cross-check state')
    if cursor != len(records):
        raise ValueError('Missing native sample')
    return y, records


def check(out):
    all_arms = {}
    for h in E.HISTORIES:
        for clock in E.CLOCKS:
            src = E.source(h, clock)
            history, _, mechanics, geos, maps = E.load(src)
            lineage = M.address_map(mechanics, history[-1])
            initial = history[0]
            q, u = np.array(initial['q']), np.array(initial['u'])
            cfg = E.chemistry()
            p = np.array([cfg[k] for k in ('eta', 'theta', 'alpha', 'K', 'tau_g', 'tau_f', 'length_squared')])
            arms = E.arms()
            y = np.repeat(np.asarray(initial['paths']['2']['amounts'])[0, :, :, None], len(arms), axis=2)
            anchors = {}
            online = 0.
            nrecords = 0
            for i, geo in enumerate(geos):
                def pack(v, amounts, t):
                    scale = E.R.REF.scales(v, p[0]).reshape(3, -1, 1)
                    return [dict(ids=geo.ids, time=float(t), concentrations=data.tolist())
                            for data in (amounts / scale).transpose(2, 0, 1)]
                if i == E.N_EVENTS:
                    anchors['last_cleavage'] = pack(geo.v[0], y, geo.t[0])
                recs = [r for r in history if r['ids'] == geo.ids]
                indices = np.array([np.argmin(abs(geo.t-r['time'])) for r in recs], dtype=np.int64)
                if any(abs(geo.t[k]-r['time']) > 1e-9 for r,k in zip(recs, indices)):
                    raise ValueError('Unmatched native time')
                y, saved = epoch(np.ascontiguousarray(y), geo.t, geo.v, geo.g, q, u, p, indices)
                for k, row, state in zip(indices, recs, saved):
                    conc = state[:, :, 0] / E.R.REF.scales(geo.v[k], p[0]).reshape(3, -1)
                    online = max(online, E.R.logerr(conc, row['paths']['2']['concentrations'][0]))
                nrecords += len(recs)
                if i == E.N_EVENTS:
                    anchors['t24'] = pack(geo.v[-1], y, geo.t[-1])
                    break
                T = maps[i]
                y = (y.transpose(0, 2, 1) @ T.T).transpose(0, 2, 1).copy()
                q, u = T @ q, T @ u
                if i == 0:
                    for a, (eps, side) in enumerate(arms):
                        aug = np.r_[y[:, :, a].ravel(), np.zeros(3)]
                        aug, _ = E.apply_cue(aug, geos[1].ids, mechanics[0]['children'], eps, side)
                        y[:, :, a] = aug[:-3].reshape(3, 2)
            if nrecords != E.N_RECORDS or online >= E.LIMITS['online']:
                raise ValueError(f'Cross-check control failed at {h}/{clock}: {nrecords}, {online}')
            E.write_json(out / f'native-{h}-{clock}.json', dict(history=h, clock=clock, arms=arms,
                         controls_max_log=online, record_count=nrecords, ids=history[-1]['ids'],
                         addresses=history[-1]['addresses'], **anchors))
            for a, (eps, side) in enumerate(arms):
                all_arms[h, clock, eps, side] = dict(lineage=lineage, **{k: x[a] for k,x in anchors.items()})
            del geos, geo
    M.save(out, 'native', all_arms)
