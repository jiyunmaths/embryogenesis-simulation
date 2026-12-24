import numpy as np
import pytest
from embryo.consistent_metric_contact_event import opening, closing, simulate

def test_film_transfer_is_conservative_and_reversible():
    a=np.array([1.,2.,3.,0.]); v=np.array([1.,2.,2.,0.])
    b,w=opening(a,v,.25)
    assert b[3]==pytest.approx(.375) and b[2]==pytest.approx(2.625)
    assert b.sum()==a.sum() and w.sum()==v.sum()
    c,z=closing(b,w)
    np.testing.assert_allclose(c,a,atol=1e-15);np.testing.assert_allclose(z,v,atol=1e-15)

def test_event_steps_and_control_isolation():
    for branch in ('event','impermeable','fixed','uniform'):
        r=simulate([1.,2.],.5,branch,16)
        assert r['times'][-1]==1 and abs(r['amounts'][-1].sum()-r['amounts'][0].sum())<1e-12
        assert len(r['events'])==(0 if branch=='fixed' else 2)
        if branch!='fixed':
            a=np.flatnonzero((r['times']==.43)&(r['phases']==0))[0]
            b=np.flatnonzero((r['times']==.57)&(r['phases']==1))[0]
            assert r['fluxes'][b,0]==r['fluxes'][a,0]
            if branch=='impermeable': assert np.all(r['fluxes'][b,1:]==r['fluxes'][a,1:])
        if branch=='uniform':
            c=np.divide(r['amounts'],r['volumes'],out=np.zeros_like(r['amounts']),where=r['volumes']>0)
            np.testing.assert_allclose(c[r['volumes']>0],.4,atol=1e-14)

def test_unresolved_capacity_rejected():
    with pytest.raises(ValueError): opening([1,1,1,0],[1,1,2,0],2)
