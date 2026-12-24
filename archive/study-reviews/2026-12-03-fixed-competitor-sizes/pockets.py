"""Conditional pocket-size assignments on the unchanged 1303 network."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / '2026-12-02-shuffled-pocket-sizes'
sys.path.insert(0, str(PREVIOUS))
import shuffle as sh
from shuffle import parent, rc, read, save

TAG = 'h1303'
OUT = rc.BENCH_ROOT / 'blastocyst-1303-fixed-competitor-sizes-v1'
PAIRS = ((73, 98), (77, 97))
ARMS = {'first': (0,), 'fourth': (1,), 'both': (0, 1)}


def targets(ids):
    edges = np.sort(ids, axis=1)
    indices = []
    for pair in PAIRS:
        hits = np.flatnonzero(np.all(edges == pair, axis=1))
        assert len(hits) == 1
        indices.append(int(hits[0]))
    return indices


def assign(permutation, fixed):
    order = permutation.copy()
    for index in fixed:
        source = int(np.flatnonzero(order == index)[0])
        order[index], order[source] = order[source], order[index]
    np.testing.assert_array_equal(np.sort(order), np.arange(len(order)))
    assert all(order[i] == i for i in fixed)
    assert np.count_nonzero(order != permutation) <= 2*len(fixed)
    return order


def pocket_sample(k, sizes, ids, reference):
    indices = targets(ids)
    versions = {}
    for clock in ('lsoda', 'fine'):
        panel, trace = parent.simulate(k, np.full(len(sizes), 2.), sizes, 36, clock)
        end = trace['end_volume']
        share = end/end.sum()
        top = np.argsort(-share)[:2]
        versions[clock] = dict(score=panel['36'], shares=share[indices], leaders=top,
                               leader_ids=ids[top], leader_shares=share[top])
    a,b = versions.values()
    ok = (parent.paired(a['score'], reference) and parent.paired(b['score'], reference)
          and np.max(abs(a['shares']-b['shares'])) < .005
          and set(a['leaders']) == set(b['leaders']))
    return dict(versions=versions, qualified=bool(ok), pair_leads=set(a['leaders'])==set(indices))


def threshold(k, v, rows, rep, h):
    passing = [i for i,r in rows.items() if r and r['onset'] is not None]
    first = min(passing, default=None)
    required = [i for i in sh.GRID if first is None or i<=first]
    assert set(required)<=rows.keys()
    bad = {i for i,r in rows.items() if r is None}
    checks = {}
    if rep==1:
        points = required[-2:] if first is not None else [max(rows,key=lambda i:rows[i]['share'] if rows[i] else -1)]
        for i in points:
            fine=sh.independent(k,i,v,h,'fine')
            checks[i] = dict(fine=fine)
            if rows[i] is None or not parent.paired(rows[i],fine):
                x=sh.independent(k,i,v,h,'xfine')
                l=sh.independent(k,i,v,h,'lsoda')
                checks[i].update(xfine=x,lsoda_ref=l)
                if rows[i] is None or not parent.paired(x,l) or (rows[i]['onset'] is None)!=(x['onset'] is None):
                    bad.add(i)
    return dict(first=first, qualified=not bad.intersection(required), unresolved=sorted(bad),
                original=rows[1000], common=rows[sh.COMMON[h]], checks=checks)


def work(rep, arm):
    directory = OUT / f'shuffle_{rep:02}' / arm
    directory.mkdir(parents=True,exist_ok=True)
    k, _, base, ids = parent.inputs(TAG)
    indices = targets(ids)
    assert [1+np.count_nonzero(base>base[j]) for j in indices]==[1,4]
    previous = sh.OUT/TAG/f'shuffle_{rep:02}'
    _, _, original = sh.starting_assignment(TAG,rep)
    np.testing.assert_array_equal(original,np.load(previous/'permutation.npy'))
    fixed = [indices[i] for i in ARMS.get(arm,())]
    order = assign(original, fixed)
    np.save(directory/'permutation.npy',order)
    sizes = base[order]
    if arm=='free':
        result=read(previous/'thresholds.json')
    else:
        scores={h:{} for h in sh.HORIZONS}
        for i in sh.GRID:
            needed=[h for h in sh.HORIZONS if i in (1000,sh.COMMON[h]) or
                    not any(r and r['onset'] is not None for r in scores[h].values())]
            if needed:
                panel=sh.solve_level(directory,k,sizes,i,max(needed))
                for h,r in panel.items():
                    scores[int(h)][i]=r['selected']
        result={str(h):threshold(k,sizes,rows,rep,h) for h,rows in scores.items()}
    pair_data=pocket_sample(k,sizes,ids,result['36']['original'])
    save(directory/'result.json',dict(rep=rep,arm=arm,horizons=result,pockets_at_36=pair_data))
    return rep,arm


def positive_control():
    k, _, base, ids = parent.inputs(TAG)
    old=read(parent.OUT/TAG/'boundary.json')
    check={}
    for i in (525,550,1000):
        panel,_=parent.simulate(k*(i/1000.),np.full(len(base),2.),base,360,'lsoda')
        for h,row in panel.items():
            assert parent.paired(row, old[h]['grid'][str(i)])
        check[i]=panel
    assert check[525]['360']['onset'] is None and check[550]['360']['onset']==335.6
    assert check[1000]['360']['onset']==71.6
    p=pocket_sample(k,base,ids,check[1000]['36'])
    assert p['qualified'] and p['pair_leads']
    save(OUT/'ranked_reference.json',dict(scales=check,pockets_at_36=p))


def main():
    OUT.mkdir(exist_ok=True)
    lock=(OUT/'run.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    old=read(sh.OUT/'registration.json')
    assert old['producer']==rc.sha256_file(PREVIOUS/'shuffle.py')
    assert old['matched_runner']==rc.sha256_file(sh.PARENT/'run.py')
    assert old['hydraulics']==rc.sha256_file(Path(rc.pn.__file__))
    assert old['independent']==rc.sha256_file(Path(rc.__file__))
    seed=read(parent.OUT/'inputs.json')['histories'][TAG]
    for key,name in [('matched_file',f'{TAG}_matched.npy'),('network_file',f'{TAG}_network.npz')]:
        assert seed[key]==rc.sha256_file(parent.OUT/name)
    reg=dict(protocol=rc.sha256_file(HERE/'protocol.md'),runner=rc.sha256_file(HERE/'pockets.py'),
             parent_registration=rc.sha256_file(sh.OUT/'registration.json'),
             reference=rc.sha256_file(parent.OUT/TAG/'boundary.json'),free_controls={})
    for rep in range(1,sh.N+1):
        d=sh.OUT/TAG/f'shuffle_{rep:02}'
        reg['free_controls'][str(rep)]={n:rc.sha256_file(d/n) for n in ('permutation.npy','thresholds.json')}
    if (OUT/'registration.json').exists():
        assert read(OUT/'registration.json')==reg
    else:
        save(OUT/'registration.json',reg)
        (OUT/'protocol.md').write_bytes((HERE/'protocol.md').read_bytes())
    with ProcessPoolExecutor(9) as pool:
        reference=pool.submit(positive_control)
        futures=[pool.submit(work,rep,arm) for rep in range(1,sh.N+1) for arm in ('free',*ARMS)]
        reference.result()
        print('Ranked reference and competitor identities reproduced',flush=True)
        for n,f in enumerate(as_completed(futures),1):
            print(n,'/',len(futures),f.result(),flush=True)


if __name__=='__main__':
    main()
