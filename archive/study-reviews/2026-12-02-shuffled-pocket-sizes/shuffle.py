"""Prespecified network-conditional permutation experiment for hydraulic dominance."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import fcntl
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent/'2026-12-02-matched-pocket-sizes'
sys.path.insert(0,str(PARENT))
import run as parent
from prepare import rc, read, save

OUT = rc.BENCH_ROOT/'blastocyst-shuffled-pocket-size-v1'
GRID = (100,150,175,200,275,350,425,525,550,700,1000)
HORIZONS = (36,360)
COMMON = {36:525,360:200}
N = 16


def starting_assignment(tag, rep):
    k, _, base, _ = parent.inputs(tag)
    entropy=[20261202,int(tag[1:5]),rep]
    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence(entropy)))
    permutation=rng.permutation(len(base))
    v=base[permutation]
    assert np.array_equal(np.sort(v),np.sort(base)) and not np.array_equal(v,base)
    return k,v,permutation


def independent(k,scale,v,h,clock):
    r=rc.solve(k,scale/1000.,v,np.full(len(v),2.),h,clock)
    return dict(onset=r['dominance_from'],share=r['largest_share'],winner=r['winner'],
                budget=r['water_budget_error'],min_volume=r['min_volume_over_vstar'])


def controls(tag):
    k,_,v,_=parent.inputs(tag)
    result,_=parent.simulate(k,np.full(len(v),2.),v,360,'lsoda')
    old=read(parent.OUT/tag/'1000_360.json')
    for h,r in result.items():
        assert parent.paired(r,old[h]['selected'])
    save(OUT/f'{tag}_ranked_control.json',result)


def solve_level(directory,k,v,level,limit):
    file=directory/f'{level:04d}.json'
    if file.exists():
        record=read(file)
        assert record['limit']==limit
        return record['horizons']
    panel={}
    tracks={}
    for clock in ('lsoda','coarse'):
        score,trace=parent.simulate(k*(level/1000.),np.full(len(v),2.),v,limit,clock)
        tracks['time']=trace['time']
        for key in ('winner','water','share','end_volume'):
            tracks[f'{clock}_{key}']=trace[key]
        for h,r in score.items():
            panel.setdefault(h,{})[clock]=r
    for h,r in panel.items():
        if parent.paired(r['lsoda'],r['coarse']):
            r['selected']=r['lsoda']
        else:
            r['xfine']=independent(k,level,v,int(h),'xfine')
            r['lsoda_ref']=independent(k,level,v,int(h),'lsoda')
            r['selected']=r['xfine'] if parent.paired(r['xfine'],r['lsoda_ref']) else None
    np.savez_compressed(file.with_suffix('.npz'),**tracks)
    save(file,dict(limit=limit,horizons=panel))
    return panel


def work(tag,rep):
    directory=OUT/tag/f'shuffle_{rep:02d}'
    directory.mkdir(exist_ok=True,parents=True)
    k,v,perm=starting_assignment(tag,rep)
    order_file=directory/'permutation.npy'
    if order_file.exists():
        np.testing.assert_array_equal(perm,np.load(order_file))
    else:
        np.save(order_file,perm)
    scores={h:{} for h in HORIZONS}
    for level in GRID:
        needed=[h for h in HORIZONS if level in (1000,COMMON[h]) or
                not any(r is not None and r['onset'] is not None for r in scores[h].values())]
        if needed:
            panel=solve_level(directory,k,v,level,max(needed))
            for h,r in panel.items():
                scores[int(h)][level]=r['selected']
    result={}
    for h,rows in scores.items():
        passes=[i for i,r in rows.items() if r and r['onset'] is not None]
        first=min(passes,default=None)
        required=[i for i in GRID if first is None or i<=first]
        assert set(required)<=rows.keys()
        unresolved={i for i in rows if rows[i] is None}
        checks={}
        if rep==1:
            if first is None:
                check=[max((i for i,r in rows.items() if r),key=lambda i:rows[i]['share'])]
            else:
                check=[first] + ([required[-2]] if len(required)>1 else [])
            for i in check:
                fine=independent(k,i,v,h,'fine')
                checks[i]=dict(fine=fine)
                if rows[i] is None or not parent.paired(rows[i],fine):
                    xf=independent(k,i,v,h,'xfine')
                    ls=independent(k,i,v,h,'lsoda')
                    checks[i].update(xfine=xf,lsoda_ref=ls)
                    if (not parent.paired(xf,ls) or rows[i] is None or
                        (xf['onset'] is None)!=(rows[i]['onset'] is None)):
                        unresolved.add(i)
        result[h]=dict(first=first,unresolved=sorted(unresolved),
                       qualified=not set(required).intersection(unresolved),
                       common=rows[COMMON[h]],original=rows[1000],checks=checks)
    save(directory/'thresholds.json',result)
    return tag,rep


def main():
    OUT.mkdir(exist_ok=True)
    lock=(OUT/'run.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    source=read(parent.OUT/'inputs.json')
    for tag,s in source['histories'].items():
        for key,name in [('matched_file',f'{tag}_matched.npy'),('network_file',f'{tag}_network.npz')]:
            assert s[key]==rc.sha256_file(parent.OUT/name)
    reg=dict(protocol=rc.sha256_file(HERE/'protocol.md'),producer=rc.sha256_file(HERE/'shuffle.py'),
             matched_runner=rc.sha256_file(PARENT/'run.py'),inputs=rc.sha256_file(parent.OUT/'inputs.json'),
             hydraulics=rc.sha256_file(Path(rc.pn.__file__)),independent=rc.sha256_file(Path(rc.__file__)),
             grid=list(GRID),permutations=N,histories=rc.HISTORIES)
    assert source['pins']==rc.pins()
    assert reg['matched_runner']==read(parent.OUT/'registration.json')['runner']
    if (OUT/'registration.json').exists():
        assert reg==read(OUT/'registration.json')
    else:
        save(OUT/'registration.json',reg)
        (OUT/'protocol.md').write_bytes((HERE/'protocol.md').read_bytes())
    with ProcessPoolExecutor(9) as pool:
        list(pool.map(controls,rc.HISTORIES))
        print('Seven area-ranked controls passed',flush=True)
        pending=[pool.submit(work,tag,rep) for rep in range(1,N+1) for tag in rc.HISTORIES]
        for n,f in enumerate(as_completed(pending),1):
            tag,rep=f.result()
            print(f'{n}/{len(pending)} placements complete: {tag} shuffle {rep}',flush=True)


if __name__=='__main__':
    main()
