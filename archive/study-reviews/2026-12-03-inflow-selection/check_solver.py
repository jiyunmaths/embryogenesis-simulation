"""Independent checks for the exact block solve, tied ranks, signed transfer and decision gates."""
from panel import *
from scipy.stats import spearmanr
def main():
    rng=np.random.default_rng(386);n=8;nv=5
    b=rng.uniform(size=(n,nv));b/=b.sum(axis=1,keepdims=True)
    x=rng.uniform(size=(nv,nv));x=x+x.T;l=np.diag(x.sum(axis=1))-x
    emb={'n_contacts':n,'n_foam_vertices':nv,'L_pj':l,'B_pv':b}
    z=dict(k=rc.sealed_keff(emb),initial=rng.uniform(3.,5.,n),gamma=np.full(n,2.))
    a=rng.uniform(.5,1.5,n)
    for scale,stall,rate in [(.004,True,13),(.03,False,1)]:
        ref=mod.solve(b,l,z['gamma'],a,scale,rate,stall,z['initial'],'fine',horizon=36)
        fast=run(z,a,scale,rate,stall,'fine',36)
        for k in ('vols','pumped'):np.testing.assert_allclose(ref[k],fast[k],rtol=1e-7,atol=2e-7)
    x=np.array([1.,1.,4.,1.,4.,2.]);y=np.arange(6.)[::-1]
    assert abs(mod.spearman(x,y)-spearmanr(x,y).statistic)<1e-12
    t=np.arange(183)/5; v=np.ones((183,2));v[179:]=[9.,1.]
    tr=dict(times=t,vols=v,totals=v.sum(axis=1),pumped=np.zeros_like(v))
    tr['pumped'][:,0]=10
    g=dict(ecc=np.ones(2),buried=[False,True]);first=rc.dominance_time(t,v/tr['totals'][:,None],tr['totals'])
    assert first==35.8
    read=lambda end:mod.read_at(tr,end,g,v[0],np.ones(2),first)
    assert not read(36)['dominant'] and read(36.2)['dominant']
    assert read(36)['transfer_fraction']==-.25
    lo=dict(water_budget_error=1e-14,min_volume_over_start=.01,reads={'T=36':read(36),'T=90':read(36.2)})
    hi={**lo,'reads':{'T=36':dict(lo['reads']['T=36'],leader=1),'T=90':read(36.2)}}
    assert not mod.qualify(lo,hi)['qualified']
    print('Dense and reduced solutions agree; tie, signed transfer, clock and winner tests passed.')
if __name__=='__main__':main()
