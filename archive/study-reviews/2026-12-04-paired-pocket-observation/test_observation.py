import numpy as np
from audit import reference
from observe import brackets,candidates,track
from phantoms import amplitudes,volume
from prepare import SP

def test_clean_time_order_and_censoring():
    x=reference()
    assert x['cross']['events']==[(2,3,-1)]
    assert x['no_cross']['frames']==6 and x['single']['frames']==0
    assert x['clip']['frames']<6 and x['merge']['frames']<6

def test_no_overturn_from_late_disappearance_or_near_tie():
    assert brackets([(10,5),(10,5),(9.8,10.2),(4,10)])==[]
    assert brackets([(10,5),(9.8,10.2),(4,10),(4,10)])==[(0,2,-1)]
    assert brackets([(5,10),(5,10),(10,5),(10,5)])==[(1,2,1)]

def test_two_links_to_a_merged_object_are_ambiguous():
    old=np.zeros((3,3,8),int);old[:,:,1:3]=1;old[:,:,4:6]=2
    new=np.where(old>0,5,0)
    desc=lambda a:{j:((a==j).sum(),np.argwhere(a==j).mean(0)*SP) for j in np.unique(a) if j}
    a=(old,desc(old));b=(new,desc(new));assert candidates(b,a,5)==[1,2]
    t,v,c,w=track([a,b],[a[1][1][1],a[1][2][1]])
    assert len(t)==1 and w=='lost_or_ambiguous_link'

def test_both_directions_and_volume_conservation():
    for site in range(6):
        for s in (1,-1):
            for kind in ('cross','no_cross'):
                old=[amplitudes(site,k,kind,s) for k in range(6)]
                ref=volume(4.,4.);v=[(volume(4*np.cbrt(1+a),4*np.cbrt(1+a)),volume(4*np.cbrt(1-a),4*np.cbrt(1-a))) for a in old]
                np.testing.assert_allclose(np.sum(v,axis=1),2*ref)
                assert brackets(v)==([(1+site%3,2+site%3,-s)] if kind=='cross' else [])
