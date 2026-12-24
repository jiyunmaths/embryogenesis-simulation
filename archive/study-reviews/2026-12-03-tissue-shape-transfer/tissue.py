"""Apply conditional conductance bounds to seven reconstructed tissues, with matched tension maps."""
from prepare import HERE,pn,rc
from elasticity import Elastic
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse,json
import numpy as np
from scipy.integrate import solve_ivp
from benchmarks.blastocyst_power_network import VSTAR
BND=HERE.parents[2]/'reviews/2026-12-03-claude-conductance-bound.json'
SCALES={'low':4.135233052233266e-5,'e2fit':.001746731105026491,'primary':.003,'high':.03394940247389999,'reference':1.}
CASES=[(s,m) for s in ('low','e2fit','primary','high') for m in ('uniform','mean','native','shuffled')]+[('primary','no_pump'),('reference','uniform')]

def solve(k,v0,gamma,rate,end,method):
    n=len(v0)
    def rhs(t,y):
        p,_,area,_=pn.pv_laws(y[:n],gamma)
        q=rate*area
        return np.r_[q-k@(p-p[0]),q.sum()]
    def jac(t,y):
        _,dp,_,da=pn.pv_laws(y[:n],gamma)
        j=np.zeros((n+1,n+1));j[:n,:n]=-k*dp;j[np.arange(n),np.arange(n)]+=rate*da;j[-1,:n]=rate*da
        return j
    t=np.arange(5*end+1)/5
    tol=(1e-8,1e-10) if method=='BDF' else (1e-9,1e-11)
    s=solve_ivp(rhs,(0,end),np.r_[v0,0.],method=method,jac=jac,rtol=tol[0],atol=tol[1],t_eval=t)
    if not s.success:raise RuntimeError(s.message)
    v=s.y[:-1].T; tot=v.sum(axis=1)
    return t,v,float(max(abs(tot-tot[0]-s.y[-1]))/tot[0])
def read(t,v,h,z):
    ii=int(h*5);v=v[:ii+1];v0=v[0];tot=v.sum(axis=1);v1=v[-1];frac=v1/tot[-1];lead=int(v1.argmax())
    covered=(v>=.8*tot[:,None]) & (tot[:,None]>=.5*tot[0])
    sustained=covered[:-2]&covered[1:-1]&covered[2:]
    hits=np.argwhere(sustained)
    return dict(total_ratio=float(tot[-1]/tot[0]),share=float(frac[lead]),leader=lead,
      cells=z['ids'][z['pairs'][lead]].tolist(),leader_ecc=float(np.linalg.norm(z['positions'][lead])),
      water_ecc=float(np.linalg.norm(frac@z['positions'])),min_vol=float(v.min()),
      dominance=bool(len(hits)),onset=float(t[hits[0,0]]) if len(hits) else None,
      joint=bool(sustained[:,lead].any() and frac[lead]>=.8 and tot[-1]>=2*tot[0]))
def maps(z,index):
    n=z['rho'];pairs=z['pairs']
    a=2+.25*n[pairs].sum(axis=1)
    sh=np.random.default_rng(20261203+index).permutation(len(n))
    b=2+.25*n[sh][pairs].sum(axis=1);b+=a.mean()-b.mean()
    assert np.isclose(b.mean(),a.mean()) and min(b.min(),a.min())>0
    return dict(native=a,shuffled=b,mean=np.full_like(a,a.mean()),uniform=np.full_like(a,2),no_pump=np.full_like(a,2)),sh
def shape_pass(a,b):
    return bool(all(m['min_jacobian']>0 and m['peak_strain']<=.1 and m['water_error']<1e-7 for m in (a,b))
                and abs(a['axis_change']-b['axis_change'])<.005)
def save(p,data):
    s=json.dumps(data,allow_nan=False,indent=1)+'\n'
    if p.exists():assert p.read_text()==s
    else:
        with p.open('x') as f:f.write(s)
def run_one(args):
    root,tag=args;index=int(tag[1:5]);z=dict(np.load(root/(tag+'.npz')))
    m,sh=maps(z,index); k=z['k'];v0=z['vol'];rows={};ends={}
    for key,mode in CASES:
        name=key+'_'+mode;coef=SCALES[key];end=36 if key=='reference' else 90;reads=[36] if end==36 else [36,90]
        checks={}
        for method in ('BDF','LSODA'):
            t,vol,err=solve(coef*k,v0,m[mode],pn.J_PUMP if mode!='no_pump' else 0.,end,method)
            checks[method]={'budget':err,'read':{str(h):read(t,vol,h,z) for h in reads}}
            if method=='BDF':
                for h in reads:ends[name,str(h)]=vol[5*h].copy()
        rows[name]={}
        for h in map(str,reads):
            a,b=[checks[method]['read'][h] for method in ('BDF','LSODA')]
            row=dict(primary=a,independent=b,budget=max(c['budget'] for c in checks.values()),
                     same_leader=a['leader']==b['leader'])
            row['hydraulic_pass']=bool(row['budget']<1e-7 and min(a['min_vol'],b['min_vol'])>0 and abs(a['share']-b['share'])<.005
                           and abs(a['total_ratio']-b['total_ratio'])<.005 and a['joint']==b['joint'] and a['dominance']==b['dominance'])
            rows[name][h]=row
    ref=json.loads(rc.V3_SUMMARY.read_text())['whole_embryo'][tag+'_backbone_sealed_unif_+1']['fine']
    r=rows['reference_uniform']['36']['primary']
    reduction=bool(r['leader']==ref['winner_index'] and abs(r['share']-ref['largest_share'])<1e-5)
    print(tag,'hydraulics done. Reference gate',reduction,flush=True)
    patches={}
    for level in (1,2):
        shell=Elastic(z['verts'],z['positions'],level);patches[level]=shell.patch()
        for (name,h),val in ends.items():
            sr=shell.response(val-v0,v0.sum());row=rows[name][h]
            row['shape'+str(level)]=sr
            if level==2:
                row['shape_pass']=shape_pass(row['shape1'],sr)
                x=row['shape1']['per_one_percent'];y=sr['per_one_percent']
                row['smallload_pass']=shape_pass(x,y) if x is not None and y is not None else None
    save(root/f'{tag}_results.json',dict(history=tag,archived_exterior_ratio=float(z['ext']),contacts=len(v0),
          primary_start_water_ecc=float(np.linalg.norm(v0@z['positions']/v0.sum())),
          patch_tests=patches,reference_pass=reduction,reference_share_diff=abs(r['share']-ref['largest_share']),
          shuffle=sh.tolist(),native_tension_range=[float(m['native'].min()),float(m['native'].max())],rows=rows))
    print('Finished',tag,flush=True)
def register(root):
    old=json.loads((rc.BENCH_ROOT/rc.STUDY/'registration.json').read_text())['pins']
    files=[HERE/n for n in ('protocol.md','prepare.py','elasticity.py','tissue.py')]+[Path(pn.__file__),Path(rc.__file__),BND,rc.V3_SUMMARY]
    return dict(files={str(p):rc.sha256_file(p) for p in files},checkpoints={t:old['checkpoint:'+t] for t in rc.HISTORIES},cases=CASES,scales=SCALES,
                inputs={tag:rc.sha256_file(root/(tag+'.npz')) for tag in rc.HISTORIES})
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);args=p.parse_args();c=register(args.root);save(args.root/'registration.json',c)
    with ProcessPoolExecutor(3) as pool:list(pool.map(run_one,[(args.root,t) for t in rc.HISTORIES]))
