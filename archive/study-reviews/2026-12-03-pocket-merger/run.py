import json,sys,time,os
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
from prepare import HERE,IN,SH,SEPT,AREA,rc,m,calibrate
from model import simulate,conversion
def dump(p,v):
    tmp=p.with_suffix('.part');rc.write_json(tmp,v);os.replace(tmp,p)
def read(raw):
    shares=[];counts=[];maxes=[];first=None;last=[];w0=raw['initial'].sum();fraction=[]
    for t,v,g in zip(raw['T'],raw['V'],raw['G']):
        c=np.bincount(g,v);lead=np.argmax(c);sh=c[lead]/v.sum();hits=(c[g]/v.sum()>=.8)&(v.sum()>=.5*w0)
        last=(last+[hits])[-3:]
        if first is None and len(last)==3 and np.logical_and.reduce(last).any():first=float(t)
        counts.append(int(np.count_nonzero(c)));shares.append(float(sh));maxes.append(int(lead));fraction.append(float(v.sum()*raw['alpha']/raw['env']))
    def endpoint(i):return dict(components=counts[i],share=shares[i],largest_tag=maxes[i],water_frac=fraction[i],
                                inventory_ratio=float(raw['V'][i].sum()/w0))
    d={str(t):endpoint(5*t) if 5*t<len(counts) else None for t in [0,36,90]}
    return dict(reads=d,last=endpoint(-1),last_t=float(raw['T'][-1]),onset=first,
                min_lobe=float(raw['V'].min()),budget=raw['budget'],merge_error=raw['merge_error'],
                censor=raw['censor'],first_new=next((a['t'] for a in raw['events'] if a['t']>0),None),
                initial_joins=sum(a['joined'] for a in raw['events'] if a['t']==0),total_joins=sum(a['joined'] for a in raw['events']),
                events=raw['events'])
def agree(a,b):
    def near(x,y,tol):return x is y if x is None or y is None else abs(x-y)<=tol
    return dict(water=max(a['budget'],b['budget'])<1e-7,merger=max(a['merge_error'],b['merge_error'])<1e-10,
        positive=min(a['min_lobe'],b['min_lobe'])>0,initial=a['initial_joins']==b['initial_joins'],
        censor=near(a['censor'],b['censor'],.2),first=near(a['first_new'],b['first_new'],.2),dominance=near(a['onset'],b['onset'],.2+1e-9),
        endpoints=all((u is None and v is None) or (u is not None and v is not None and u['components']==v['components'] and abs(u['share']-v['share'])<.005) for u,v in zip(a['reads'].values(),b['reads'].values())))
def inputs(S):
    paths=[HERE/x for x in ('protocol.md','prepare.py','model.py','run.py')]+[SEPT,AREA,IN/'registration.json',SH/'registration.json']
    paths+=[Path(m.__file__),Path(m.pn.__file__)]
    for h in rc.HISTORIES:
        paths.extend([S/(h+'.npz'),IN/(h+'.npz')])
        paths.extend([IN/'cases'/f'A_{h}_{r}_s0.003_x13_d00.json' for r in ('I1','I2')])
    return {str(p):rc.sha256_file(p) for p in paths}
def jobs(S):
    return [(S,h,r,k,a) for k,a in [('primary',60),('small_area',60),('large_area',60),('primary',45),('primary',90)]
            for r in ('I1','I2') if a==60 or r=='I2' for h in rc.HISTORIES]
def work(args):
    S,h,r,k,angle=args;z=dict(np.load(IN/(h+'.npz')));geom=dict(np.load(S/(h+'.npz')))
    strengths=m.pocket_strengths(m.cell_strengths(r,z['inner'],rc.HISTORIES.index(h),0),z['pairs'])
    alpha=conversion(z['initial'],float(geom['R']),k,angle)
    orig=json.loads((IN/'cases'/f'A_{h}_{r}_s0.003_x13_d00.json').read_text())['primary']['reads']
    key=f'{h}_{r}_{k}_{angle}';results={};start=time.monotonic()
    for on in (False,True):
        name='on' if on else 'off'; R={}
        for clock in ('coarse','fine'):
            raw=simulate(z,geom,strengths,alpha,angle,on,clock);R[clock]=read(raw)
            if clock=='fine':
                np.savez_compressed(S/'cases'/f'{key}_{name}.npz',**{k:raw[k] for k in ('T','V','G','P')})
        R['gates']=agree(R['coarse'],R['fine'])
        if not on:
            for t in (36,90):
                rr=R['fine']['reads'][str(t)]
                if rr:
                    ref=orig[f'T={t}'];R['gates'][f'prior_{t}']=bool(rr['largest_tag']==ref['leader'] and abs(rr['share']-ref['largest_share'])<.005 and abs(rr['inventory_ratio']-ref['total_water_ratio'])<.005)
        results[name]=R
    dump(S/'cases'/(key+'.json'),dict(history=h,rule=r,scale=k,angle=angle,alpha=alpha,**results,seconds=time.monotonic()-start))
    return key
def main(S):
    reg=S/'registration.json';cases=S/'cases';jj=jobs(S)
    if reg.exists() or cases.exists():raise FileExistsError(reg)
    dump(reg,dict(pins=inputs(S),calibration=calibrate(),count=len(jj),cases=[list(j[1:]) for j in jj],time=time.time()))
    cases.mkdir()
    with ProcessPoolExecutor(6) as ex:
        fs={ex.submit(work,j):j for j in jj}
        for i,f in enumerate(as_completed(fs),1):
            try: print(i,len(jj),f.result(),flush=True)
            except Exception as err:
                key='_'.join(str(q) for q in fs[f][1:]);dump(cases/(key+'.error'),dict(error=repr(err)))
                print('FAIL',key,repr(err),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
