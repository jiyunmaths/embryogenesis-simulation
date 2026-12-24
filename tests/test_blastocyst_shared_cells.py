import numpy as np

from benchmarks.blastocyst_shared_cells import (
    BASE_VOLUME,
    CAPS,
    hub_flux,
    linear_analysis,
    read_geometry,
)


def test_solute_hub_mixes_the_two_donor_concentrations():
    q,j,p = hub_flux(np.array([1.,2.,3.]), np.array([0.,4.,6.]), np.array([9.,2.,7.]))
    assert p > 4  # The first two sites receive fluid from the third.
    np.testing.assert_allclose(j, 7*q, rtol=1e-13)
    q,j,_ = hub_flux(np.array([2.,1.,3.]),np.array([7.,6.,0.]),np.array([3.,9.,40.]))
    assert q[0] > 0 and q[1] > 0 and q[2] < 0
    np.testing.assert_allclose(j[:2],q[:2]*[3.,9.],rtol=1e-13)
    np.testing.assert_allclose(j[2],-j[:2].sum(),rtol=1e-13)
    np.testing.assert_allclose(hub_flux(np.array([0.,1.,0.]),np.arange(3.),np.ones(3))[0],0)


def test_pressure_includes_work_of_both_shared_cell_caps():
    direction = np.array([1.,0.,-1.])
    eps = BASE_VOLUME*1e-4
    b = np.array([.54,.57,.53])
    volumes = BASE_VOLUME*np.array([.99,1.02,.99])
    for cap in CAPS.values():
        p=read_geometry(b,volumes,cap)[2]
        energies=[read_geometry(b,volumes+t*eps*direction,cap)[-1] for t in (1,-1)]
        np.testing.assert_allclose((energies[0]-energies[1])/(2*eps),p@direction,atol=2e-8)
        base_shifts = [BASE_VOLUME + t*eps*direction for t in (1,-1)]
        slopes=[]
        for v in base_shifts:
            relaxed_b=.55*np.cbrt(v/BASE_VOLUME)
            slopes.append(read_geometry(relaxed_b,v,cap)[2]@direction)
        np.testing.assert_allclose((slopes[0]-slopes[1])/(2*eps*(direction@direction)),
                                   linear_analysis(cap)['relaxed_slope'],rtol=1e-7)
