"""Solve the matched-size experiment and independently verify the threshold brackets."""
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from functools import lru_cache
import fcntl
import sys

import numpy as np
from scipy.integrate import solve_ivp

from prepare import HERE, OUT, OLD, PRIOR, rc, read, save

GRID = tuple(range(100, 1001, 25))
HORIZONS = (36, 360)
DT = rc.DT_SAMPLE


@lru_cache(maxsize=7)
def inputs(tag):
    with np.load(OUT/f'{tag}_network.npz') as network:
        return (network['matrix'], network['native'], np.load(OUT/f'{tag}_matched.npy'),
                network['contact_ids'])


def paired(a, b):
    return ((a['onset'] is None) == (b['onset'] is None) and abs(a['share']-b['share']) < 0.005
            and max(a['budget'], b['budget']) < 1e-7 and min(a['min_volume'], b['min_volume']) > 0)


def simulate(k, gamma, start, limit, clock):
    method, rtol, atol = rc.CLOCKS[clock]
    pump_rate = rc.pn.J_PUMP

    def rhs(t, y):
        pressure, _, pumping, _ = rc.pn.pv_laws(y[:-1], gamma)
        pump = pump_rate*pumping
        return np.r_[pump - k @ (pressure-pressure[0]), pump.sum()]

    def jac(t, y):
        _, dp, _, dq = rc.pn.pv_laws(y[:-1], gamma)
        j = np.zeros((len(y), len(y)))
        j[:-1, :-1] = -k*dp
        j[:-1, :-1][np.diag_indices(len(start))] += pump_rate*dq
        j[-1, :-1] = pump_rate*dq
        return j

    times = np.round(np.arange(round(limit/DT)+1)*DT, 10)
    sol = solve_ivp(rhs, (0, limit), np.r_[start, 0.], method=method, jac=jac, rtol=rtol,
                    atol=atol, t_eval=times)
    if not sol.success:
        raise RuntimeError(sol.message)
    v = sol.y[:-1].T
    water = v.sum(axis=1)
    shares = v / water[:, None]
    assert np.all(np.isfinite(sol.y)) and np.min(v)>0
    error = np.abs(water-water[0]-sol.y[-1])/water[0]
    owners = shares.argmax(axis=1)
    rows = {}
    for h in HORIZONS:
        if h > limit:
            continue
        n = round(h/DT)+1
        rows[str(h)] = dict(onset=rc.dominance_time(times[:n], shares[:n], water[:n]),
                            share=shares[n-1].max(), winner=owners[n-1],
                            budget=error[:n].max(), min_volume=v[:n].min()/rc.VSTAR)
    return rows, dict(time=times, water=water, share=shares.max(axis=1), winner=owners, end_volume=v[-1])


def control(tag):
    k, native, _, _ = inputs(tag)
    path = OUT/f'{tag}_control.json'
    rows, _ = simulate(k, np.full(len(native), 2.), native, 360, 'fine')
    old = read(OLD/tag/'1000.json')['clocks']['fine']
    for h, new in rows.items():
        assert new['onset']==old[h]['onset'] and abs(new['share']-old[h]['share']) < .005
        assert new['budget'] < 1e-7
    save(path, rows)


def independent(tag, i, h, clock):
    k, _, v, _ = inputs(tag)
    r = rc.solve(k, i/1000, v, np.full(len(v), 2.), int(h), clock)
    return dict(onset=r['dominance_from'], share=r['largest_share'], winner=r['winner'],
                budget=r['water_budget_error'], min_volume=r['min_volume_over_vstar'])


def solve_setting(job):
    tag, i, limit = job
    directory = OUT/tag
    directory.mkdir(exist_ok=True)
    path = directory/f'{i:04d}_{limit}.json'
    if path.exists():
        return read(path)
    k, _, v, _ = inputs(tag)
    records = {}
    tracks = {}
    for clock in rc.PAIR_DEFAULT:
        rows, traces = simulate(k*(i/1000), np.full(len(v), 2.), v, limit, clock)
        for h, r in rows.items():
            records.setdefault(h, {})[clock] = r
        tracks.update({f'{clock}_{key}': val for key, val in traces.items() if key!='time'})
        tracks['time'] = traces['time']
    for h, r in records.items():
        if paired(r['coarse'], r['fine']):
            r['selected'] = r['fine']
        else:
            for clock in ('xfine','lsoda'):
                r[clock] = independent(tag, i, h, clock)
            r['selected'] = r['xfine'] if paired(r['xfine'],r['lsoda']) else None
    np.savez_compressed(path.with_suffix('.npz'), **tracks)
    save(path, records)
    return records


def next_jobs(panels, active):
    # Give all histories a turn at low settings, allowing idle workers to take the
    # next setting while the first one is still being solved.
    waiting = []
    for tag, panel in panels.items():
        for i in GRID[:-1]:
            horizons = []
            for h in HORIZONS:
                known = panel[str(h)]
                if i not in known and not any(x < i and v is not None and v['onset'] is not None
                                              for x, v in known.items()):
                    horizons.append(h)
            if horizons and (tag, i) not in active:
                waiting.append((tag, i, max(horizons)))
    return sorted(waiting, key=lambda item: item[1])


def boundaries(tag, panel):
    result = {}
    for h, known in panel.items():
        passing = sorted(i for i,v in known.items() if v and v['onset'] is not None)
        first = min(passing) if passing else None
        lower = GRID[GRID.index(first)-1] if first and first!=GRID[0] else None
        required = [i for i in GRID if first is None or i<=first]
        assert all(i in known for i in required)
        inconclusive = [i for i in required if known[i] is None]
        if first is None:
            points = [max((i for i in known if known[i]),key=lambda i: known[i]['share'])]
        else:
            points = [v for v in (first,lower) if v is not None]
        check = {}
        for i in points:
            ls = independent(tag, i, h, 'lsoda')
            check[i] = dict(lsoda=ls)
            if known[i] is None or not paired(known[i],ls):
                xf = independent(tag,i,h,'xfine')
                check[i]['xfine'] = xf
                if not paired(xf,ls) or known[i] is None or (xf['onset'] is None)!=(known[i]['onset'] is None):
                    inconclusive.append(i)
                else:
                    known[i] = xf
        result[h] = dict(first=first, lower=lower, unresolved=sorted(set(inconclusive)),
                         independently_checked=check, grid=dict(sorted(known.items())))
    save(OUT/tag/'boundary.json', result)
    return result


def main():
    source = read(OUT/'inputs.json')
    for key, path in [('preparation',HERE/'prepare.py'),('protocol',HERE/'protocol.md'),
                      ('parent_thresholds',PRIOR/'thresholds.json')]:
        assert source[key] == rc.sha256_file(path)
    for tag, info in source['histories'].items():
        for key, name in [('matched_file',f'{tag}_matched.npy'),('network_file', f'{tag}_network.npz')]:
            assert info[key] == rc.sha256_file(OUT/name)
    record = dict(runner=rc.sha256_file(HERE/'run.py'), inputs=rc.sha256_file(OUT/'inputs.json'),
                  grid=GRID, horizons=HORIZONS)
    lock = (OUT/'run.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
    registration = OUT/'registration.json'
    if registration.exists():
        assert dict(read(registration),grid=GRID,horizons=HORIZONS)==record
        assert list(GRID)==read(registration)['grid'] and list(HORIZONS)==read(registration)['horizons']
    else:
        save(registration, record)
    panels = {tag:{str(h):{} for h in HORIZONS} for tag in rc.HISTORIES}

    def add(job, records):
        tag, i, _ = job
        for h, r in records.items():
            panels[tag][h][i] = r['selected']

    with ProcessPoolExecutor(9) as pool:
        list(pool.map(control, rc.HISTORIES))
        print('All seven native controls reproduced', flush=True)
        anchors = [(tag, 1000, 360) for tag in rc.HISTORIES]
        for job, result in zip(anchors, pool.map(solve_setting, anchors)):
            add(job, result)
        print('Matched 1x anchors complete', flush=True)
        futures = {}
        done = 0
        while True:
            pending = next_jobs(panels, {(t,i) for t,i,h in futures.values()})
            for job in pending[:9-len(futures)]:
                futures[pool.submit(solve_setting, job)] = job
            if not futures:
                break
            completed, _ = wait(futures, return_when=FIRST_COMPLETED)
            for f in completed:
                add(futures.pop(f), f.result())
                done += 1
            if done%20 == 0:
                print(f'{done} intermediate settings scored', flush=True)
        print('Grid complete; checking boundaries with LSODA', flush=True)
        list(pool.map(boundaries, panels, panels.values()))
    print('Seven histories complete',flush=True)


if __name__ == '__main__':
    main()
