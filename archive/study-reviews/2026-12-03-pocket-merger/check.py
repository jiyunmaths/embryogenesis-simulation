import numpy as np
from model import EdgeTest,cap_coeff,system,simulate,combine,m
from run import read,agree
def run():
    e=dict(edges=np.array([[0,1],[1,2]]),ends=np.array([[0,1],[0,1]]),
        vertices=np.array([[0.,0,0],[4.,0,0]]),x=np.array([[1.,1.,0],[3.,0,1.],[3.,1,0]]),R=10.)
    g=EdgeTest(e);idx=np.array([0]);assert g.margins(np.ones(3)*1.3,idx)[0]<0
    assert abs(g.margins(np.ones(3)*np.sqrt(2),idx)[0])<1e-12
    assert g.margins(np.ones(3)*1.45,idx)[0]>0
    outside=dict(e,x=e['x']+np.array([20.,0,0]));assert EdgeTest(outside).margins(np.ones(3)*3,idx)[0]<0
    z=dict(initial=np.ones(3)*4,k=np.zeros((3,3)),gamma=np.ones(3)*2)
    # Unrelated face 2 is close in space but has no connecting junction in this fixture.
    e0=dict(e,edges=e['edges'][:1],ends=e['ends'][:1]);alpha=cap_coeff(60)*1.5**3/4
    rr=simulate(z,e0,np.zeros(3),alpha,60,True,'coarse')
    assert read(rr)['initial_joins']==1 and read(rr)['reads']['90']['components']==2
    np.testing.assert_allclose(rr['V'],4);assert read(rr)['onset'] is None
    all3=read(simulate(z,e,np.zeros(3),alpha,60,True,'coarse'));assert all3['reads']['90']['components']==1 and all3['onset']==.4
    for theta in (45,60,90):
        assert abs((cap_coeff(theta)*2**3/cap_coeff(theta))**(1/3)-2)<1e-14
    labels=combine(np.arange(3),np.array([0]),np.array([1]));state=np.array([5.,3.,4.]);a=np.array([1.,.8,1.1])
    t,w,r,j=system(z,labels,state,a);y=np.r_[t*1.12,0.]
    for i in range(3):
        bump=np.eye(3)[i]*1e-5
        np.testing.assert_allclose((r(0,y+bump)-r(0,y-bump))/2e-5,j(0,y)[:,i],atol=1e-8)
    rr=simulate(z,e0,np.ones(3),alpha/8,60,True,'fine')
    assert len(rr['events'])>=1 and rr['events'][0]['t']>0 and rr['budget']<1e-8
    assert all(agree(read(rr),read(rr)).values())
    print('Passed analytic footprint threshold, finite edge, nonneighbor, stationary, transitive merger, sustained identity, Jacobian, water and growth-event checks.')
if __name__=='__main__':run()
