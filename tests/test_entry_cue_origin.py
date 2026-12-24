import numpy as np

from benchmarks.stage_response.entry_cue_origin import mean_graph, volumes_with_shares, wave
from benchmarks.stage_response.entry_cue_zygote_projection import inherited_fraction


def test_birth_and_subsequent_changes_are_independently_conservative():
    v = np.array([[1., 3.], [3., 3.]])
    for share in (np.array([.5,.5]), v[0]/v[0].sum()):
        for moving in (False, True):
            w = volumes_with_shares(v, share, v[0], moving)
            np.testing.assert_allclose(w.sum(1), v.sum(1))
            np.testing.assert_allclose(w[0]/w[0].sum(), share)
    np.testing.assert_allclose(volumes_with_shares(v, v[0]/4., v[0], True), v)
    np.testing.assert_allclose(volumes_with_shares(v, [.5,.5], v[0], False), [[2,2],[3,3]])


def test_compound_birth_matches_parent_ids_and_transfers_all_capacity():
    events = [dict(time=1.,parent=1,ids_before=[1,2],ids_after=[2,3,4],
                   transfer=[[0,1],[.3,0],[.7,0]]),
              dict(time=1.,parent=2,ids_before=[2,3,4],ids_after=[3,4,5,6],
                   transfer=[[0,1,0],[0,0,1],[.6,0,0],[.4,0,0]])]
    for measured, predicted in [(True,[.3,.7,1.2,.8]),(False,[.5,.5,1.,1.])]:
        transfer = wave(events,np.array([1,2]),np.array([3,4,5,6]),1.,measured)
        volumes=transfer@np.array([1.,2.])
        np.testing.assert_allclose(volumes,predicted)
        np.testing.assert_allclose((transfer@np.array([7.,14.]))/volumes,7.)


def test_projected_cue_remains_conservative_and_respects_material_slices():
    initial=np.array([1., 2., 1.])
    excess=np.array([-1., 0., 1.])
    first=np.array([0., .5, 1.5])
    second=np.array([1.5, .5, 0.])
    inherited=inherited_fraction(initial,excess,first,second)
    np.testing.assert_allclose(inherited,[.25,-.25])
    np.testing.assert_array_equal(inherited_fraction(initial,excess,second,first),inherited[::-1])
    np.testing.assert_allclose(inherited_fraction(initial,excess,first+second,first+second),[0.,0.])


def test_exchange_homogenization_preserves_total_conductance_and_uniform_null():
    graph=np.array([[[0.,3.,0.],[3.,0.,6.],[0.,6.,0.]]])
    flat=mean_graph(graph)
    np.testing.assert_array_equal(flat.sum(axis=(1,2)),graph.sum(axis=(1,2)))
    np.testing.assert_array_equal(flat[0],3*(1-np.eye(3)))
