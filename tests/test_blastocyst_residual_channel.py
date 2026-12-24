import numpy as np
from scipy.integrate import quad

from benchmarks.blastocyst_channel_stokes import solve_field, straight_reference
from benchmarks.blastocyst_residual_channel import pressure, replay


def test_square_duct_converges_and_all_axial_sections_agree():
    coarse,_=solve_field(8,'duct_wide',False)
    fine,f=solve_field(16,'duct_wide',False,keep_fields=True)
    theory=straight_reference(.5)
    assert abs(fine['cut'][0]-theory)<abs(coarse['cut'][0]-theory)
    # Construct complete cross-section sums from individual velocities.
    faces=f['faces_0']
    u=f['velocity_basis'][:len(faces),0]
    slices=np.bincount(faces[:,0],weights=u/16**2)[1:]
    np.testing.assert_allclose(slices, fine['cut'][0], rtol=1e-9)
    np.testing.assert_allclose(fine['port_outward'][1][0],slices[-1],rtol=1e-10)


def test_plug_separates_right_reservoir_while_left_can_drain():
    field,_=solve_field(8,'plug',True)
    rates=np.asarray(field['port_outward'])@np.array([2.,1.,0.])
    assert field['area']==0 and not np.any(field['cut'])
    assert rates[0]<0 and rates[2]>0
    np.testing.assert_allclose(rates[1],0,atol=1e-12)
    np.testing.assert_allclose(rates[0]+rates[2],0,atol=1e-12)


def test_sealed_replay_matches_independent_volume_quadrature():
    g=.5
    mode=dict(cut=[g,-g],port_outward=[[-g,g],[g,-g]])
    v=np.array([10.,13.])
    state=dict(volume=v,solute=3*v,other_volume=.16)
    path,stats=replay(state,{False:mode},'sealed',.2)
    transferred=path['volume'][-1,1]-v[1]
    elapsed=quad(lambda w:1/(g*(pressure(v[0]-w)-pressure(v[1]+w))),0,transferred)[0]
    np.testing.assert_allclose(elapsed,12.,rtol=1e-10)
    np.testing.assert_allclose(stats['net_cut'],transferred,rtol=1e-12)
