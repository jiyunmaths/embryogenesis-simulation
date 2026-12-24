"""Run the registered inflow equations using their exact constant channel reduction."""
import argparse,json,os,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.integrate import BDF,solve_ivp
from scipy.linalg import lu_factor,lu_solve
from prepare import HERE,ROOT,mod,rc,pn
sha=rc.sha256_file
class BlockBDF(BDF):
    """At every step solve [[A,0],[C,I]] u=b via its two diagonal blocks."""
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        n=self.n//2
        def factor(a):
            self.nlu+=1
            return lu_factor(a[:n,:n],check_finite=False),a[n:,:n].copy()
        def solve(pair,b):
            f,c=pair
            x=lu_solve(f,b[:n],check_finite=False)
            return np.r_[x,b[n:]-c@x]
        self.lu,self.solve_lu=factor,solve

def run(z,a,s,scale,stall,clock,end):
    v0,g,k=z['initial'],z['gamma'],s*z['k'];n=len(v0);w0=v0.sum()
    def components(v):
        p,dp,af,daf=pn.pv_laws(v,g)
        q,dq,col=mod.pump(v,p,dp,af,daf,a,scale,stall,w0)
        return p,dp,q,dq,col
    def rhs(t,y):
        p,_,q,_,_=components(y[:n]);return np.r_[q-k@(p-p[0]),q]
    def jac(t,y):
        _,dp,_,dq,col=components(y[:n]);j=np.zeros((2*n,2*n));j[n:,:n]=col[:,None]
        j[n+np.arange(n),np.arange(n)]+=dq;j[:n,:n]=j[n:,:n]-k*dp;return j
    _,rtol,atol=mod.CLOCKS[clock]
    t=np.arange(5*end+1)/5
    start=time.monotonic()
    sol=solve_ivp(rhs,(0,end),np.r_[v0,np.zeros(n)],method=BlockBDF,jac=jac,t_eval=t,rtol=rtol,atol=atol)
    if not sol.success or len(sol.t)!=len(t) or not np.isfinite(sol.y).all(): raise RuntimeError(sol.message)
    v=sol.y[:n].T;p=sol.y[n:].T;w=v.sum(axis=1)
    return dict(times=t,vols=v,totals=w,pumped=p,water_budget_error=float(max(abs(w-w0-p.sum(axis=1)))/w0),
                nfev=sol.nfev,njev=sol.njev,seconds=time.monotonic()-start)
def summarize(tr,z,a):
    r=mod.measure(tr,z,z['initial'],a);n=len(a)
    for t in mod.READ_TIMES:
        if t>tr['times'][-1]:continue
        j=int(5*t);b=r['reads'][f'T={t:g}'];w=b['leader']
        hits=tr['vols'][:j+1,w]>=.8*tr['totals'][:j+1]
        hits &= tr['totals'][:j+1]>=.5*tr['totals'][0]
        b['joint']=bool(hits[-1] and (hits[:-2]&hits[1:-1]&hits[2:]).any() and b['total_water_ratio']>=2)
        b['leader_cells']=z['cell_ids'][z['pairs'][w]].tolist()
    return r
@lru_cache(None)
def load(root,tag):
    with np.load(root/(tag+'.npz')) as d:return dict(d)
def save(path,x):
    tmp=path.with_suffix('.partial')
    rc.write_json(tmp,x);os.replace(tmp,path)
def qualify_ref(job):
    root,tag=job;z=load(root,tag);a=np.ones(len(z['k']))
    v3=json.loads(rc.V3_SUMMARY.read_text())['whole_embryo'][f'{tag}_backbone_sealed_unif_+1']['fine']
    row=json.loads(mod.LADDER_ROWS.read_text())[tag]['arm_a']['s=1.000e-01|T=36']['primary']
    out={}
    for s,reference,leaderkey in [(1.,v3,'winner_index'),(.1,row,'winner')]:
        tr=run(z,a,s,1,False,'fine',36);v=tr['vols'][-1];share=float(v.max()/v.sum())
        diff=abs(share-reference['largest_share'])
        out[str(s)]=dict(passed=bool(v.argmax()==reference[leaderkey] and diff<1e-5 and tr['water_budget_error']<1e-7),
                         diff=diff,budget=tr['water_budget_error'])
    # Independent nodal pressure solve on nonuniform pressures.
    p=np.cos(np.arange(len(a))); direct=mod.cs.port_flux(z['b'],.003*z['lap'],np.full(len(a),.003*pn.G_PORT),p)[0]
    resid=float(np.max(abs(direct-.003*z['k']@(p-p[0]))));assert resid<1e-9
    out['flux_max_error']=resid;return tag,out
def do(job):
    root,arm,tag,rule,s,scale,draw=job;idx=rc.HISTORIES.index(tag);z=load(root,tag)
    strength=mod.cell_strengths(rule,z['inner'],idx,draw);a=mod.pocket_strengths(strength,z['pairs'])
    results=[];ends={}
    for clock in ('coarse','fine'):
        tr=run(z,a,s,scale,rule!='I0',clock,90);results.append(summarize(tr,z,a))
        if clock=='fine':
            for t in (36,90):
                j=5*t;ends[str(t)+'_V']=tr['vols'][j];ends[str(t)+'_local']=tr['pumped'][j]
    r=mod.qualify(*results)
    name=f'{arm}_{tag}_{rule}_s{s:g}_x{scale:g}_d{draw:02d}'
    if arm=='A' and tag==rc.HISTORIES[0] and rule=='I2' and s==mod.PRIMARY_S and scale==13:
        raw=mod.solve(z['b'],z['lap'],z['gamma'],a,s,scale,True,z['initial'],'fine')
        pair=mod.qualify(results[-1],summarize(raw,z,a)); ev=float(np.max(abs(raw['vols']-tr['vols']))/z['initial'].sum())
        ep=float(np.max(abs(raw['pumped']-tr['pumped']))/z['initial'].sum())
        assert pair['qualified'] and max(ep,ev)<1e-5
        r['full_vertex_audit']=dict(max_V_error_over_W0=ev,max_local_error_over_W0=ep,passed=True)
    p=root/'cases';np.savez_compressed(p/(name+'.npz'),**ends)
    save(p/(name+'.json'),dict(tag=tag,arm=arm,rule=rule,s=s,scale=scale,draw=draw,**r));return name
def register(root):
    orig=mod.pins(); extra=[Path(__file__),HERE/'prepare.py',mod.LADDER_ROWS,ROOT/'reviews/2026-12-03-claude-conductance-bound.json']
    return dict(protocol=sha(mod.PROTOCOL),pins=orig,extra={str(p):sha(p) for p in extra},
                prepared={tag:sha(root/(tag+'.npz')) for tag in mod.HISTORIES},forecasts=mod.FORECASTS,seed_base=mod.SEED_BASE)
def main(root,workers):
    c=register(root);p=root/'registration.json'
    if p.exists():raise FileExistsError(p)
    save(p,dict(**c,registered_unix=time.time()));(root/'cases').mkdir(exist_ok=False)
    start=time.monotonic()
    with ProcessPoolExecutor(workers) as pool:
        gate=dict(pool.map(qualify_ref,[(root,h) for h in rc.HISTORIES]))
        save(root/'reduction_gate.json',gate)
        assert all(d[s]['passed'] for d in gate.values() for s in ['1.0','0.1'])
        print('Passed 14 reference comparisons. Starting registered cases.',flush=True)
        jobs=[(root,'A',h,r,s,m,0) for r,s,m in mod.conditions() for h in rc.HISTORIES]
        jobs += [(root,'B',h,'I2',mod.PRIMARY_S,m,d) for d in range(1,17) for m in mod.PUMPS for h in rc.HISTORIES]
        futs=[pool.submit(do,j) for j in jobs]
        for i,f in enumerate(as_completed(futs),1):
            f.result()
            if i%25==0 or i==len(jobs):print(i,'/',len(jobs),round(time.monotonic()-start),'seconds',flush=True)
    print('Complete',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--workers',type=int,default=6);a=p.parse_args();main(a.root,a.workers)
