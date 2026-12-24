# Can the circuit form fit published dose phenotypes? Vectorized mean-field search; exploratory.
import time,numpy as np
t0=time.time()
rng=np.random.default_rng(2026)
n=64;dt=.01;T=30.;tg=.1;alpha=10.
CONDS=[('WT',dict()),('Fgf4+/-',dict(qf=.5)),('Gata6+/-',dict(gf=.5)),('Fgf4-/-',dict(qf=0.)),('Gata6-/-',dict(gf=0.)),('FGF4 high',dict(Fx=50.)),('MEKi',dict(s=0.))]+[(f'Fgf4-/- +{x}',dict(qf=0.,Fx=x)) for x in (.5,1,2,3,4,6,8,12)]
m_=len(CONDS)
def run(K,h,m,g0,se,seed=1):
    S_=len(K);r=np.random.default_rng(seed)
    z0=r.normal(0,1,(n,2));zs=r.normal(0,1,n)
    # sets x conds x cells
    def arr(key,default):return np.array([c[1].get(key,default) for c in CONDS])[None,:,None]
    qf,gf,s,Fx=arr('qf',1.),arr('gf',1.),arr('s',1.),arr('Fx',0.)
    K=K[:,None,None];h=h[:,None,None];mm=m[:,None,None];g=g0[:,None,None];e=np.exp(se[:,None,None]*zs[None,None,:])
    N=np.full((S_,m_,n),4.)*np.exp(.1*z0[:,0])[None,None,:];G=np.full((S_,m_,n),.3)*np.exp(.1*z0[:,1])[None,None,:]
    for _ in range(int(T/dt)):
        F=s*(qf*N.mean(2,keepdims=True)+Fx)*e
        z=np.power(np.maximum(F*G,0)/(K*K),h)
        dN=alpha/(1+z)-N
        dG=(gf*(g+F)/(1+np.power(N,mm))-G)/tg
        N=N+dt*dN;G=G+dt*dG
    return (N>5.).mean(2),N,G
names=[c[0] for c in CONDS]
def score(fr):
    i={k:j for j,k in enumerate(names)}
    t=np.zeros(fr.shape[0]);det={}
    pen=lambda x,c,w:np.minimum(1,np.abs(x-c)/w)
    t+=pen(fr[:,i['WT']],.40,.15);t+=pen(fr[:,i['Fgf4+/-']],.60,.15);t+=pen(fr[:,i['Gata6+/-']],.60,.15)
    t+=pen(fr[:,i['Fgf4-/-']],1.,.1);t+=pen(fr[:,i['Gata6-/-']],1.,.1);t+=pen(fr[:,i['FGF4 high']],0.,.1);t+=pen(fr[:,i['MEKi']],1.,.1)
    dose=fr[:,[i[k] for k in names if '+' in k and 'Fgf4-/-' in k]]
    grad=((dose>.1)&(dose<.9)).sum(1);t+=np.where(grad>=3,0,np.where(grad==2,.33,np.where(grad==1,.67,1.)))
    return t,grad
# current circuit under the same scoring
cur=dict(K=np.array([.9]),h=np.array([2.]),m=np.array([2.]),g0=np.array([0.]),se=np.array([0.]))
f,_,_=run(**cur);s,gr=score(f);print('current circuit, score',round(float(s[0]),2),'of 8 lost; dose steps graded',int(gr[0]));print(' ',{k:round(float(v),2) for k,v in zip(names,f[0])})
cur2=dict(K=np.array([.8]),h=np.array([2.]),m=np.array([2.]),g0=np.array([0.]),se=np.array([0.]))
f,_,_=run(**cur2);s,gr=score(f);print('K=0.8 only, score',round(float(s[0]),2),{k:round(float(v),2) for k,v in zip(names,f[0])})
S_=800;bs=100;P=[];Fr=[]
K=rng.uniform(.3,2.5,S_);h=rng.uniform(.8,2.5,S_);m=rng.uniform(1,3,S_);g0=rng.uniform(0,3,S_);se=rng.uniform(0,.5,S_)
for i in range(0,S_,bs):
    j=slice(i,i+bs);fr,_,_=run(K[j],h[j],m[j],g0[j],se[j]);Fr.append(fr)
Fr=np.vstack(Fr);sc,gr=score(Fr);o=np.argsort(sc)[:6]
print(f'\nsearch of {S_} parameter sets x {m_} conditions = {S_*m_} simulated populations in {time.time()-t0:.0f} s on CPU')
print('score quantiles (lost out of 8): best %.2f, 1%% %.2f, median %.2f'%(sc.min(),np.quantile(sc,.01),np.median(sc)))
for q in o:
    print(f' score {sc[q]:.2f} K={K[q]:.2f} h={h[q]:.2f} m={m[q]:.2f} g0={g0[q]:.2f} se={se[q]:.2f} graded {gr[q]}: '+' '.join(f'{k}={Fr[q,x]:.2f}' for x,k in enumerate(names)))
