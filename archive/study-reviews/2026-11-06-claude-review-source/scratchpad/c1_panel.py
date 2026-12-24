# Published perturbation phenotypes applied to the project's N/G/F circuit on saved 32-cell geometry.
# Exploratory: quasi-steady ligand, frozen geometry, deterministic unless stated.
import json,time,numpy as np
from scipy.integrate import solve_ivp
S='/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies'
alpha,K,tg,theta,eta,l2=10.,.9,.1,.5,.1,0.4531189267839659
xM=alpha/(1+(2*K)**-4);Gs=.22412101425105438
P={1201:f'{S}/fresh-regulatory-pilot/h1201_control_fine',1202:f'{S}/fresh-regulatory-h1202/control/h1202_control_fine',1203:f'{S}/fresh-regulatory-h1203/control/h1203_control_fine'}
def conc(r):return np.array(r['paths']['2']['concentrations'])[0]
def lab(N,G):return np.where((N>.8*xM)&(G<Gs),1,np.where((N<.2*xM)&(G>Gs),-1,0))
def W_from(g,q,u,e):
    L=np.diag(g.sum(1))-g;return np.linalg.solve(np.diag(theta*e+u)+l2*L,np.diag(q))
def sim(W,N0,G0,T,a=1.,gf=1.,qf=1.,s=1.,Fx=0.,ix=None):
    n=len(N0)
    def f(t,y):
        N,G=y[:n],y[n:]
        F=s*(qf*(W@N)+Fx);z=F*G/K**2
        return np.r_[a*alpha/(1+z*z)-N,(gf*F/(1+N*N)-G)/tg]
    r=solve_ivp(f,(0,T),np.r_[N0,G0],method='LSODA',rtol=1e-7,atol=1e-9)
    return r.y[:n,-1],r.y[n:,-1]
def uniform(**kw):
    N,G=sim(np.array([[1.]]),np.array([4.2252]),np.array([Gs]),60.,**kw);return N[0],G[0]
D={}
for h,p in P.items():
    H=json.load(open(p+'/history.json'));f=H[-1];A=f['addresses']
    r0=next(r for r in H if len(r['ids'])==32 and not r['dividing_ids'])
    o=[r0['addresses'].index(a) for a in A]
    g=np.array(r0['conductance'])[np.ix_(o,o)];q=np.array(r0['q'])[o];u=np.array(r0['u'])[o];e=eta*np.array(r0['volumes'])[o]
    c=conc(r0);N0,G0=c[0][o],c[1][o]
    D[h]=dict(W=W_from(g,q,u,e),N0=N0,G0=G0,g=g,q=q,u=u,e=e,t0=r0['time'],saved=lab(*conc(f)[:2]),A=A,c=np.array(r0['centers'])[o])
def counts(N,G):
    L=lab(N,G);return int((L==1).sum()),int((L==-1).sum()),int((L==0).sum())
def germline(h,T=40.,**kw):
    d=D[h];un,ug=uniform(**kw)
    dev=np.log(d['N0'])-np.log(d['N0']).mean();dg=np.log(d['G0'])-np.log(d['G0']).mean()
    return sim(d['W'],np.maximum(un,1e-9)*np.exp(dev),np.maximum(ug,1e-9)*np.exp(dg),T,**kw)
def row(name,fn):
    out=[]
    for h in D:out.append(counts(*fn(h)))
    print(f'{name:48s} '+'  '.join(f'{a:2d}/{b:2d}/{c:2d}' for a,b,c in out),flush=True)
t=time.time()
print('t0',{h:round(D[h]['t0'],2) for h in D},'  entry SD logN',{h:round(float(np.std(np.log(D[h]['N0']))),3) for h in D})
print('Row sum of W, mean',{h:round(float(D[h]['W'].sum(1).mean()),3) for h in D})
print('\nN-high / G-high / other for histories 1201 1202 1203 (32 cells, frozen geometry)')
row('Saved moving run at t=24',lambda h:(np.where(D[h]['saved']==1,9.,np.where(D[h]['saved']==-1,.05,4.)),np.where(D[h]['saved']==-1,1.,np.where(D[h]['saved']==1,.01,.2))))
row('Baseline from entry state',lambda h:sim(D[h]['W'],D[h]['N0'],D[h]['G0'],40.))
row('Baseline, germline start',lambda h:germline(h))
print('-- germline genotypes')
row('Fgf4-/- (no ligand)',lambda h:germline(h,qf=0.))
row('Fgf4+/- (ligand x0.5)',lambda h:germline(h,qf=.5))
row('Gata6-/- (no G)',lambda h:germline(h,gf=0.))
row('Gata6-/- + high FGF4 (F_ext=50)',lambda h:germline(h,gf=0.,Fx=50.))
row('Gata6+/- (G x0.5)',lambda h:germline(h,gf=.5))
row('Nanog-/- (no N)',lambda h:germline(h,a=0.))
row('Nanog-/- + high FGF4',lambda h:germline(h,a=0.,Fx=50.))
row('Nanog+/- (N x0.5)',lambda h:germline(h,a=.5))
print('G level in Fgf4-/- at start (real GATA6 is expressed without FGF4):',{h:float(uniform(qf=0.)[1]) for h in [1201]})
print('G level in Nanog-/- at start (real GATA6 is maintained early):',float(uniform(a=0.)[1]))
print('-- sustained acute treatment from entry (T=40)')
for x in (.25,.5,1,2,4,8,16,50):row(f'Exogenous FGF4, F_ext={x}',lambda h:sim(D[h]['W'],D[h]['N0'],D[h]['G0'],40.,Fx=x))
for x in (.9,.8,.7,.6,.5,.4,.3,.2,.1,0.):row(f'FGFR/MEK inhibition, signal x{x}',lambda h:sim(D[h]['W'],D[h]['N0'],D[h]['G0'],40.,s=x))
print('-- Fgf4-/- plus exogenous FGF4 dose (Krawchuk: PrE rises progressively with dose)')
for x in (.25,.5,1,1.5,2,2.5,3,4,5,6,8,12,16,50):row(f'Fgf4-/- + F_ext={x}',lambda h:germline(h,qf=0.,Fx=x))
print('\n-- inhibition or FGF4 applied late: classes at end of a 5-unit treatment, then after 15-unit washout')
for dt_ in (0.,1.5,3.,6.,12.,24.):
  for nm,kw in (('MEKi',dict(s=0.)),('FGF4',dict(Fx=50.))):
    a=[];b=[]
    for h,d in D.items():
        N,G=sim(d['W'],d['N0'],d['G0'],max(dt_,1e-6))
        c0=counts(N,G);N,G=sim(d['W'],N,G,5.,**kw);c1=counts(N,G);N,G=sim(d['W'],N,G,15.);c2=counts(N,G);a.append((c0,c1,c2))
    print(f'  start entry+{dt_:4.1f} {nm}: '+' | '.join(f'{x[0][0]}/{x[0][1]}/{x[0][2]} > {x[1][0]}/{x[1][1]}/{x[1][2]} > {x[2][0]}/{x[2][1]}/{x[2][2]}' for x in a),flush=True)
print('\n-- short inhibition pulse from entry, then washout (Bessonnard 2017: 4 h can convert ICM to epiblast before E3.75)')
for T_ in (.25,.5,.75,1.,1.5,2.,3.,5.):
    o=[]
    for h,d in D.items():
        N,G=sim(d['W'],d['N0'],d['G0'],T_,s=0.);m=counts(N,G);N,G=sim(d['W'],N,G,30.);o.append((m,counts(N,G)))
    print(f'  pulse {T_:4.2f}: '+' | '.join(f'{x[0][0]}/{x[0][1]}/{x[0][2]} > {x[1][0]}/{x[1][1]}/{x[1][2]}' for x in o),flush=True)
print('\n-- lineage ablation (Saiz 2020: 50-100% of a lineage, response weakens with stage)')
rng=np.random.default_rng(7)
def ablate(d,tau,frac,target,mode):
    N,G=sim(d['W'],d['N0'],d['G0'],max(tau,1e-6))
    Nf,Gf=sim(d['W'],d['N0'],d['G0'],40.);fate=lab(Nf,Gf)
    idx=np.where(fate==target)[0];k=int(round(frac*len(idx)));rm=rng.choice(idx,k,replace=False);keep=np.setdiff1d(np.arange(len(N)),rm)
    if mode=='delete':
        W=W_from(d['g'][np.ix_(keep,keep)],d['q'][keep],d['u'][keep],d['e'][keep])
    else:  # retained extracellular space: the removed cell stops secreting and taking up
        q2=d['q'].copy();q2[rm]=0;u2=d['u'].copy();u2[rm]=0
        Wf=W_from(d['g'],q2,u2,d['e']);W=Wf[np.ix_(keep,keep)]
    N2,G2=sim(W,N[keep],G[keep],40.)
    L=lab(N2,G2);switch=int((L!=fate[keep]).sum())
    return int((L==1).sum()),int((L==-1).sum()),int((L==0).sum()),switch,len(keep)
for mode in ('delete','retain'):
  for target,tn in ((1,'N-high'),(-1,'G-high')):
    for frac in (.5,1.):
      for tau in (0.,1.,2.,3.,6.):
        o=[ablate(d,tau,frac,target,mode) for d in D.values()]
        print(f'  {mode:6s} remove {int(frac*100):3d}% {tn} at entry+{tau:3.1f}: '+' | '.join(f'{a}/{b}/{c} switched {s} of {n}' for a,b,c,s,n in o),flush=True)
print('-- proportional random removal of 50% of all cells at entry+3 (Saiz 2020 in silico: no effect)')
for h,d in D.items():
    N,G=sim(d['W'],d['N0'],d['G0'],3.);keep=np.sort(rng.choice(32,16,replace=False))
    W=W_from(d['g'][np.ix_(keep,keep)],d['q'][keep],d['u'][keep],d['e'][keep]);print(' ',h,counts(*sim(W,N[keep],G[keep],40.)))
print('\n-- chimeras, global kernel: ESC-like cells with N fixed at 9.13, in units of control epiblast (Saiz 2020: composition normal to 2-4x, host shifts to PrE)')
for h,d in D.items():
    nE=int((d['saved']==1).sum());n=32
    for x in (0,.5,1,2,4,8):
        k=int(round(x*nE));tot=n+k;w=d['W'].sum(1).mean()/tot
        def fg(t,y):
            N,G=y[:n],y[n:];F=w*(N.sum()+k*xM)*np.ones(n);z=F*G/K**2
            return np.r_[alpha/(1+z*z)-N,(F/(1+N*N)-G)/tg]
        r=solve_ivp(fg,(0,40),np.r_[d['N0'],d['G0']],method='LSODA',rtol=1e-7,atol=1e-9);c=counts(r.y[:n,-1],r.y[n:,-1])
        print(f'  {h} ESC {x}xEPI ({k} cells): host N/G/other {c[0]}/{c[1]}/{c[2]}; total N-high fraction {(c[0]+k)/tot:.2f}')
print('\n-- size series, global kernel, uniform plus lognormal SD 0.1, 40 reps: mean N-high fraction (SD), other fraction')
rng=np.random.default_rng(11)
for n in (2,4,8,16,32,64,128,256):
    fr=[];ot=[]
    for _ in range(40 if n<128 else 12):
        un,ug=uniform();N0=un*np.exp(rng.normal(0,.1,n));G0=ug*np.exp(rng.normal(0,.1,n))
        def fg(t,y):
            N,G=y[:n],y[n:];F=N.mean();z=F*G/K**2
            return np.r_[alpha/(1+z*z)-N,(F/(1+N*N)-G)/tg]
        r=solve_ivp(fg,(0,40),np.r_[N0,G0],method='LSODA',rtol=1e-6,atol=1e-8);c=counts(r.y[:n,-1],r.y[n:,-1]);fr.append(c[0]/n);ot.append(c[2]/n)
    print(f'  n={n:3d} N-high {np.mean(fr):.3f} ({np.std(fr):.3f}) other {np.mean(ot):.3f}',flush=True)
print('\n-- K needed for 40% N-high with entry state, frozen kernel')
for k_ in (.7,.75,.8,.85,.9):
    K=k_;un,ug=uniform();print(f'  K={k_}',[counts(*sim(D[h]['W'],D[h]['N0'],D[h]['G0'],40.)) for h in D])
K=.9
# Gata6+/- and Fgf4+/- restricted to the saved 40/60 target
print('\nInterior-cell-only N/G on the saved 32-cell geometry (hull interior cells keep the circuit; outer cells neither secrete nor take up N/G)')
from scipy.spatial import ConvexHull
for h,d in D.items():
    hull=set(ConvexHull(d['c']).vertices);ins=np.array([i for i in range(32) if i not in hull])
    if len(ins)<2:print(h,'interior',len(ins));continue
    W=W_from(d['g'][np.ix_(ins,ins)],d['q'][ins],d['u'][ins],d['e'][ins]);print(' ',h,'interior',len(ins),counts(*sim(W,d['N0'][ins],d['G0'][ins],40.)))
print('elapsed %.0f s'%(time.time()-t))
