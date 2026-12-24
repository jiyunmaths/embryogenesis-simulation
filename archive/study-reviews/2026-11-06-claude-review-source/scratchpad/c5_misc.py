import json,numpy as np,sys
exec(open('c1_panel.py').read().split("t=time.time()")[0])
print('Same cells after MEKi or FGF4 washout?')
for h,d in D.items():
    Nf,Gf=sim(d['W'],d['N0'],d['G0'],40.);L0=lab(Nf,Gf)
    for nm,kw in (('MEKi',dict(s=0.)),('FGF4',dict(Fx=50.))):
        for tr in (1.,5.):
            N,G=sim(d['W'],Nf,Gf,tr,**kw);N,G=sim(d['W'],N,G,20.);L=lab(N,G);print(' ',h,nm,'after',tr,'units: same class',int((L==L0).sum()),'/32, N-high',int((L==1).sum()))
print('Partition noise during a wave, global kernel: daughters N,G x exp(+-e), e~N(0,sd); 40 reps')
alpha=10.;K=.9;tg=.1
for h,d in D.items():
    for sd in (0.,.05,.1,.2,.3):
        F_=[];Sis=[];Ag=[];rng=np.random.default_rng(h)
        for rep in range(40):
            N=np.r_[d['N0'],d['N0']];G=np.r_[d['G0'],d['G0']];al=np.zeros(64,bool);al[:32]=True
            due=rng.permutation(32)*.1+.3;done=np.zeros(32,bool)
            t=0.;dt_=.005
            while t<15.:
                for i in np.where((~done)&(due<=t))[0]:
                    done[i]=True;al[32+i]=True;e=rng.normal(0,sd);e2=rng.normal(0,sd)
                    Ni,Gi=N[i],G[i];N[i]=Ni*np.exp(e);N[32+i]=Ni*np.exp(-e);G[i]=Gi*np.exp(e2);G[32+i]=Gi*np.exp(-e2)
                F=N[al].mean();z=F*G/K**2
                N=N+dt_*(alpha/(1+z*z)-N);G=G+dt_*(F/(1+N*N)-G)/tg;t+=dt_
            L=lab(N,G);F_.append((L==1).mean());Sis.append((L[:32]==L[32:]).mean())
            Ag.append(((L[:32]==1)==(d['saved']==1)).mean())
        print(f'  {h} sd={sd:.2f} N-high fraction {np.mean(F_):.3f} ({np.std(F_):.3f}) sisters same class {np.mean(Sis):.3f} first-daughter class matches deterministic {np.mean(Ag):.3f}',flush=True)
