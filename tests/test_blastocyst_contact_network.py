import numpy as np

from benchmarks.blastocyst_contact_network import solve, tetrahedron, VSTAR
from benchmarks.blastocyst_contact_topology import topology


def test_one_open_vent_matches_spherical_leak_solution():
    net = tetrahedron()
    path, report = solve(net, 'leak_only', -1, 'coarse', .01)
    start = path['volume'][0, net.vent]
    r0sq = (start/VSTAR)**(2/3)
    radius_squared = np.maximum(r0sq-.08*path['time'], .01**(2/3))
    expected = VSTAR*radius_squared**1.5
    np.testing.assert_allclose(path['volume'][:,net.vent],expected,rtol=2e-7)
    np.testing.assert_allclose(path['bath_water'],start-expected,atol=1e-8)
    np.testing.assert_allclose(report['closures'][0]['time'],(r0sq-.01**(2/3))/.08,rtol=1e-7)
    assert np.all(path['edge_water']==0)


def test_voxel_fixture_has_one_junction_and_exposed_rims():
    # Three rectangular cells fill a box. Every contact intersects the outer edge.
    owners=np.full((12,12,12),-1)
    owners[2:6,2:10,2:10]=0
    owners[6:10,2:6,2:10]=1
    owners[6:10,6:10,2:10]=2
    report=topology((owners>=0).astype(float),owners,np.zeros(3,int))
    assert report['stable_triples']==1
    assert report['stable_contacts']==report['stable_exposed']==3
    assert report['patch'] is None


def test_buried_contact_and_vent_are_identified_in_nested_fixture():
    owners=np.full((20,20,20),-1)
    owners[2:10,2:18,2:18]=0
    owners[10:18,2:18,2:18]=1
    owners[8:12,8:12,8:12]=2
    report=topology((owners>=0).astype(float),owners,np.zeros(3,int))
    assert (report['stable_buried'],report['stable_exposed'])==(2,1)
    assert report['eligible_mixed_edges']==2
    patch=report['patch']
    assert patch['sites'][patch['vent']]==(0,1)
    assert len(patch['edges'])==3
