import numpy as np
from embryo.fresh_cell_exchange import select,classify
from embryo.cell_response_exchange import transplant

def test_exchange_amounts_and_exact_donor():
    u=np.array([[1.,4.,2.],[2.,8.,3.]]);v=np.array([1.,3.,2.])
    exact=transplant(u,v,[0,1],'exact');con=transplant(u,v,[0,1],'conservative')
    assert np.array_equal(exact[:,0],u[:,1])
    assert not np.allclose(exact@v,u@v)
    assert np.allclose(con@v,u@v)
    assert np.array_equal(con[:,2],u[:,2])

def test_selection_id_permutation():
    u=np.array([[1.,2.,4.],[1.,1.,1.]]);v=np.array([1.,2.,3.]);d=np.array([[-2.,1.,1.],[.5,-1.,.5],[1/3,1/3,-2/3]]);ids=np.array([15,16,17]);o=np.array([2,0,1])
    a=select(u,v,d,ids);b=select(u[:,o],v[o],d[np.ix_(o,o)],ids[o])
    assert sorted(a['ids'])==sorted(b['ids'])

def test_classification_requires_full_window_and_settling():
    r=np.array([.1,.2]);d=np.array([1.,1.]);s=np.ones(2)
    assert classify(r,d,s,True)=='recipient-nearer'
    assert classify(d,r,s,True)=='donor-nearer'
    assert classify(r,d,s,False)=='unsettled'
    assert classify(r,d,np.array([.01,1]),True)=='uninformative'
    assert classify(np.array([.1,2]),d,s,True)=='mixed-or-ambiguous'
