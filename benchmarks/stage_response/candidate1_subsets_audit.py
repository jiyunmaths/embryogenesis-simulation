"""Compare every finalist with the original stepper and derive paired history effects."""
import json

import numpy as np
from scipy.stats import norm

from benchmarks.stage_response import candidate1_subsets as S


def original_trace(masks,gain,noise,level):
    # Each row here is a different arm evaluated on exactly the same fresh history.
    pars=[S.parameters(m) for m in masks]
    def group(which):
        result={}
        for k in pars[0][which]:
            v=np.array([p[which][k] for p in pars])
            if np.all(v==v[0]):
                result[k]=float(v[0])
            else:
                result[k]=v if k=='kdf' else v[:,None]
        return result
    gains=np.broadcast_to(gain,(len(masks),16))
    dt=S.parent.H.FINE*(level+1)
    batch=S.parent.H.Batch(group(0),group(1),S.START['state'],S.START['F'],gains,
                           np.zeros_like(gains),dt,True)
    mask=np.ones(len(masks),bool)
    out=[batch.x[:,:,:2].copy()]
    stride=round(.125/dt)
    for k,xi in enumerate(noise):
        batch.step(k*dt,'abrupt',xi,mask)
        if (k+1)%stride==0:
            out.append(batch.x[:,:,:2].copy())
    return np.stack(out,axis=1)


def interval(k,n):
    z=norm.ppf(.975)
    p=k/n
    center=(p+z*z/(2*n))/(1+z*z/n)
    radius=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return [float(max(0,center-radius)),float(min(1,center+radius))]


def event(c):
    # c has one row of 16 per history at a requested deadline.
    return np.array([sum(row==0)>=2 and sum(row==1)>=2 for row in c])


def run():
    S.verify()
    slate=S.read(S.DATA/'selection.json')
    res=S.read(S.DATA/'confirmation.json')
    assert res['selection_sha256']==S.sha(S.DATA/'selection.json')
    assert slate['discovery_sha256']==S.sha(S.DATA/'discovery.json')
    masks=slate['masks']
    gains,fine,coarse=S.streams(S.SEED,1)
    checks=[original_trace(masks,gains[0],z[0],lv) for lv,z in enumerate((fine,coarse))]
    full=S.DATA/'confirmed'/f'{S.FULL}.npz'
    with np.load(full) as f:
        ref=[event(f['cls'][0,:,i]) for i in (S.H24,S.H40)]
    boot=np.random.default_rng(20261202).integers(0,48,(10000,48))
    audit={}
    failures=[]
    for j,m in enumerate(masks):
        p=S.DATA/'confirmed'/f'{m}.npz'
        with np.load(p) as d:
            assert int(d['mask'])==m and np.array_equal(d['times'],S.T)
            cls=d['cls']
            assert cls.shape==(2,48,97,16) and np.isin(cls,[0,1,2,3]).all() and (cls[:,:,0]==2).all()
            err=max(float(abs(checks[lv][j]-d['markers_h0'][lv]).max()) for lv in (0,1))
            hmm=sum(int((S.classify(checks[lv][j])!=cls[lv,0]).sum()) for lv in (0,1))
            if err>=1e-8 or hmm:
                raise ValueError(f'Python-stepper replay failed for {m}: {err} {hmm}')
            np.testing.assert_array_equal(S.classify(d['markers_at_deadlines']),cls[:,:,[S.H24,S.H40]])
            bits=[]
            by_h={}
            for t,i,control in zip((24,40),(S.H24,S.H40),ref):
                a,b=event(cls[0,:,i]),event(cls[1,:,i])
                v=a.astype(float)-control
                flips=int(np.sum(a!=b))
                if flips>2:
                    failures.append([m,t,flips])
                assert int(a.sum())==res['stats'][str(m)][0][f'at{t}']
                assert int(b.sum())==res['stats'][str(m)][1][f'at{t}']
                bits.append(a)
                by_h[t]=dict(n=int(a.sum()),wilson=interval(a.sum(),48),delta_vs_full=float(v.mean()),
                           delta_ci=np.quantile(v[boot].mean(1),[.025,.975]).tolist(),gained=int(np.sum(a&~control)),
                           lost=int(np.sum(control&~a)),refinement_flips=flips)
            joint=int((bits[0]&bits[1]).sum())
            assert joint==res['stats'][str(m)][0]['joint']
            audit[m]=dict(names=S.named(m),sha256=S.sha(p),trace_error=err,trace_class_disagreements=hmm,
                          windows=by_h,passes_both_targets=by_h[24]['n']>=24 and by_h[40]['n']>=44,joint=joint)
    obj=dict(confirmation_sha256=S.sha(S.DATA/'confirmation.json'),parent=S.read(S.DATA/'parent_replay.json'),
             max_python_reference_error=max(a['trace_error'] for a in audit.values()),flagged=failures,arms=audit)
    S.write(S.DATA/'audit.json',obj)
    print('Confirmed arms',len(audit),'max Python error',obj['max_python_reference_error'],'flagged',failures,flush=True)


if __name__=='__main__':
    run()
