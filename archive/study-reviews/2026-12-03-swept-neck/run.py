from kernel import *
import json,traceback,argparse,os
from time import monotonic
from concurrent.futures import ProcessPoolExecutor,as_completed
LV={'base':(1,.025),'end2':(2,.025),'end3':(3,.025),'clock':(2,.0125)}
def run(args):
    S,lab,end=args;fac,dt=LV[lab];L,h,r,e,rest,V0=start(fac);W=Wet(L,h);G=Geometry(W,h,r);wall=Wall(L,h,r);V=V0.copy();stores0=G.stores.copy();sh0=G.sh.copy();sides0=np.cumsum(np.r_[0,G.slabv]);cv0=G.cutv.copy();qint=np.zeros(L.n+1);cint=np.zeros(L.n);gross=0.;tot0=V.sum()+sum(stores0);start_delta=tot0-12
    rows=[];cuts=[];meshflow=[];unfit=[];meshvol=[];probes=[];ptime=[];hs=[];rs=[];es=[];st=[];why='reached endpoint';error=None;clock=monotonic()
    cdet=0.;err=0.;quad=0.;stats=(0,0,0,0);q=np.zeros_like(qint);cq=np.zeros_like(cint);inst=np.zeros_like(cint);cres=np.zeros(2);werr=0.;swpres=0.
    def save():
        p=S/(lab+'.partial.npz')
        np.savez_compressed(p,trace=rows,section_rate=meshflow,cut_rate=cuts,cut_budget=unfit,slab_budget=meshvol,probe_time=ptime,probe=probes,shape_time=st,h=hs,r=rs,e=es,x=L.xx,s=L.ss,k=L.k,dt=dt)
        p.replace(S/(lab+'.npz'))
        put(S/(lab+'_status.json'),dict(t=float(rows[-1][0]),wall_s=monotonic()-clock,reason=why,error=error))
    try:
      for it in range(round((end-7)/dt)+1):
        t=round(7+it*dt,8);dry=(h[:,1:-1]==0).sum();sites=(h[[0,-1],1:-1]>0).sum(1)
        if min(V)<=0:why='chamber exhausted'
        if np.min(e-r)<=0:why='exterior seal breached'
        if not W.path:why='disconnection'
        terminal=t>=end or why!='reached endpoint'
        age=(np.cumsum(np.r_[0,G.slabv])-sides0)-(qint[0]-qint)
        cb=(G.cutv-cv0)-(qint[0]-cint)
        rows.append([t,*V,gross,qint[L.n//2],werr,*cres,np.max(abs(age)),np.max(abs(cb)),np.max(abs(inst)),cdet,swpres,err,*stats,int(W.path),dry,L.dry_area(h,r),np.min(e-r),*sites,*h[[0,-1]].max(1),*G.ports[[0,-1]].sum(1),float(h.max()),float(G.slabv.sum()),quad])
        meshflow.append(q.copy());cuts.append(cq.copy());meshvol.append(age);unfit.append(cb)
        at=any(abs(t-target)<1e-8 for target in [7,7.5,7.6,8,9,12,16])
        M=assemble(G.x,W.t,MU)[0] if not terminal or at or not W.path else None
        if at or (terminal and why=='disconnection'):
            pq,pc=probe(G,M);probes.append(np.r_[pq,pc]);ptime.append(t);hs.append(h.copy());rs.append(r.copy());es.append(e.copy());st.append(t)
        if it==0 or abs(2*t-round(2*t))<1e-7 or terminal:save()
        if terminal:break
        hh,rr,ee,q,cq,err,stats,c=step(G,M,wall,h,r,e,rest,V,dt)
        Q=W if np.array_equal(h==0,hh==0) else Wet(L,hh)
        if Q.empty:raise ArithmeticError('entire mesh collapsed without terminal pressure probe')
        G1=Geometry(Q,hh,rr)
        vm=L.coords((h+hh)/2,(r+rr)/2)[W.old][W.t];vm=W.sign*np.linalg.det(vm[:,1:]-vm[:,:1])/6
        v1=L.coords(hh,rr)[W.old][W.t];v1=W.sign*np.linalg.det(v1[:,1:]-v1[:,:1])/6
        cdet=np.sum(abs(2*(v1+G.vol-2*vm)-dt*c));quad=np.sum(dt*c)
        swpres=abs(sum(v1)-G1.slabv.sum())
        inst=cq-q[0]+(G1.cutv-G.cutv)/dt
        qint+=dt*q;cint+=dt*cq;gross+=dt*abs(q[L.n//2])
        V=V0+np.array([-qint[0],qint[-1]])-(G1.sh-sh0)
        independent=V0+np.array([-qint[L.n//2],qint[L.n//2]])-(G1.stores-stores0)
        cres=V-independent;werr=abs(V.sum()+G1.stores.sum()-tot0)/tot0
        h,r,e,W,G=hh,rr,ee,Q,G1
    except Exception:
        error=traceback.format_exc();why='numerically censored';save()
    return lab,rows[-1][0],why,error
def register(S):
    inputs=[ARC/'direct_fine_combined.npz',ARC/'input.npz']; manifest=dict((s.split(maxsplit=1)[1].strip().lstrip('*').removeprefix('./'),s.split()[0]) for s in (ARC/'SHA256SUMS').read_text().splitlines())
    assert all(sha(p)==manifest[p.name] for p in inputs)
    src=[HERE/k for k in ['protocol.md','kernel.py','run.py','checks.py']]+[PRE/k for k in ['study.py','contactmesh.py']]+[OLD/k for k in ['stokes.py','direct.py','shared.py']]
    rec=S/'receipt.json';assert not rec.exists() and sha(S/'protocol.md')==sha(HERE/'protocol.md');put(rec,dict(files={str(p):sha(p) for p in inputs+src},levels=LV))
if __name__=='__main__':
    S=Path(sys.argv[1]);register(S)
    with ProcessPoolExecutor(max_workers=4) as pool:
        for task in as_completed([pool.submit(run,(S,l,16.)) for l in LV]):print(task.result(),flush=True)
