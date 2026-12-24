"""Run the common intermediate grid and audit the boundary of each history."""
import fcntl
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from benchmarks import blastocyst_power_network as pn
from benchmarks import blastocyst_resolved_conductance_noise as rc

ORIGINAL = rc.BENCH_ROOT / rc.STUDY
OUT = rc.BENCH_ROOT / 'blastocyst-intermediate-conductance-v1'
GRID = tuple(range(100, 1001, 25))  # in thousandths
TIMES = np.round(np.arange(1801) * rc.DT_SAMPLE, 10)
HORIZONS = (36, 360)
SHARE_TOL = .005

def read(path):
    return json.loads(path.read_text())

def save(path, record):
    tmp = path.with_suffix('.tmp')
    rc.write_json(tmp, record)
    tmp.replace(path)

def valid(r):
    return r['water_budget_error'] < 1e-7 and r['min_volume_over_vstar'] > 0

def agree(a, b):
    return (valid(a) and valid(b) and
            (a['onset'] is None) == (b['onset'] is None) and
            abs(a['share'] - b['share']) < SHARE_TOL)

def run_scale(emb, port, tag, milli, directory):
    s = milli/1000
    scaled = dict(emb, L_pj=s*emb['L_pj'])
    pn.G_PORT = s*port
    data = {}
    tracks = {}
    try:
        for clock in rc.PAIR_DEFAULT:
            tr, st = pn.solve_whole_embryo(scaled, 'backbone', False, 1, False, False, clock)
            np.testing.assert_array_equal(tr['time'], TIMES)
            t0 = st['dominance_from']
            row = {}
            for horizon in HORIZONS:
                index = round(horizon/rc.DT_SAMPLE)
                # Three complete samples must fall inside the requested window.
                onset = t0 if t0 is not None and round(t0/rc.DT_SAMPLE)+2 <= index else None
                row[str(horizon)] = dict(onset=onset, share=float(tr['largest_share'][index]),
                    water_budget_error=st['water_budget_error'], min_volume_over_vstar=st['min_volume_over_Vstar'])
            data[clock] = row
            for name in ('largest_share','total_water','end_volume'):
                tracks[f'{clock}_{name}'] = tr[name]
        np.savez_compressed(directory/f'{milli:04d}_trajectory.npz', time=TIMES, **tracks)
        result = dict(history=tag, milli=milli, scale=s, clocks=data)
        save(directory/f'{milli:04d}.json', result)
        return result
    finally:
        pn.G_PORT = port

def audit_history(emb, k1, rows, directory):
    initial = rc.area_seed_volumes(emb, 1)
    gamma = rc.tension(emb, 'uniform')
    audits = {}
    for horizon in HORIZONS:
        h = str(horizon)
        def cross(i, method):
            a = audits.setdefault(f'{i:04d}|{h}', {})
            if method not in a:
                sol = rc.solve(k1, i/1000, initial, gamma, horizon, method)
                a[method] = dict(onset=sol['dominance_from'],share=sol['largest_share'],
                    water_budget_error=sol['water_budget_error'],min_volume_over_vstar=sol['min_volume_over_vstar'],
                    winner_cell_ids=[int(emb['ids'][j]) for j in emb['pairs'][sol['winner']]])
            return a[method]
        selected = {}; unresolved = []
        for i in GRID:
            coarse, fine = [rows[i]['clocks'][clock][h] for clock in rc.PAIR_DEFAULT]
            selected[i] = fine
            if not agree(coarse,fine):
                tight, lsoda = cross(i,'xfine'), cross(i,'lsoda')
                if agree(tight,lsoda):
                    selected[i] = tight
                else:
                    unresolved.append(i)
        passing = [i for i in GRID if i not in unresolved and selected[i]['onset'] is not None]
        if passing:
            first = passing[0]
            to_check = [first] + ([GRID[GRID.index(first)-1]] if first!=GRID[0] else [])
        else:
            to_check = [max(GRID,key=lambda i:selected[i]['share'])]
        for i in to_check:
            lsoda = cross(i,'lsoda')
            if not agree(selected[i], lsoda):
                tight = cross(i,'xfine')
                if agree(tight,lsoda):
                    selected[i]=tight
                else:
                    unresolved.append(i)
        checks = dict(decisions={str(i): {'onset':selected[i]['onset'],'share':selected[i]['share']} for i in GRID},
            boundary_checked=to_check, unresolved=sorted(set(unresolved)))
        save(directory/f'decision_{h}.json',checks)
    save(directory/'independent.json',audits)

def work(tag):
    directory=OUT/tag
    directory.mkdir(exist_ok=True)
    emb=pn.reconstruct_power_embryo(rc.checkpoint_paths()[tag])
    k1=rc.sealed_keff(emb)
    port=pn.G_PORT
    pn.HORIZON=HORIZONS[-1]
    pn.SAMPLE_TIMES=TIMES
    old=read(ORIGINAL/'arms_ab.json')[tag]['arm_a']
    rows={}
    for i in (GRID[0],GRID[-1],*GRID[1:-1]):
        path=directory/f'{i:04d}.json'
        rows[i]=read(path) if path.exists() else run_scale(emb,port,tag,i,directory)
        if i in (GRID[0],GRID[-1]):
            for horizon in HORIZONS:
                baseline=old[f's={i/1000:.3e}|T={horizon}']['primary']
                new=rows[i]['clocks']['fine'][str(horizon)]
                assert new['onset']==baseline['dominance_from'] and abs(new['share']-baseline['largest_share'])<SHARE_TOL
        if len(rows)%10==0:
            print(f'{tag} {len(rows)}/{len(GRID)}',flush=True)
    audit_history(emb,k1,rows,directory)
    return tag

def main():
    reg=read(ORIGINAL/'registration.json')
    assert rc.pins()==reg['pins']
    OUT.mkdir(exist_ok=True)
    with (OUT/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        record=dict(protocol=rc.sha256_file(HERE/'protocol.md'),producer=rc.sha256_file(Path(__file__)),
                    grid_milli=GRID,horizons=HORIZONS,registration=rc.sha256_file(ORIGINAL/'registration.json'),
                    parent_rows=rc.sha256_file(ORIGINAL/'arms_ab.json'),inputs=reg['pins'])
        pin=OUT/'inputs.json'
        if pin.exists():
            assert read(pin)==json.loads(json.dumps(record))
        else:
            save(pin,record)
            (OUT/'protocol.md').write_bytes((HERE/'protocol.md').read_bytes())
        start=time.monotonic()
        print('Input hashes verified; starting seven histories',flush=True)
        with ProcessPoolExecutor(7) as pool:
            for f in as_completed([pool.submit(work,tag) for tag in rc.HISTORIES]):
                print(f.result(), 'grid and boundary checks complete',flush=True)
        print(f'Finished in {time.monotonic()-start:.1f} seconds',flush=True)

if __name__=='__main__':
    main()
