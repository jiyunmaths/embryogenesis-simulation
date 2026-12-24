"""Exact collision predicates; static geometry only, never mechanical dynamics."""
from itertools import permutations
import json
import os
from pathlib import Path

import numpy as np
import pytest

from embryo.vertex_intersection import (
    ExactTriangleIntersector, TriangleIntersectionError, triangles_cross,
)


def cases():
    tiny = 2.**-48
    return [
        ('transverse_crossing', [[-1,-1,0],[1,-1,0],[0,1,0],[0,0,-1],[0,0,1],[1,0,0]], [0,1,2], [3,4,5], True),
        ('parallel_gap', [[0,0,0],[1,0,0],[0,1,0],[0,0,tiny],[1,0,tiny],[0,1,tiny]], [0,1,2], [3,4,5], False),
        ('coplanar_separation', [[0,0,0],[1,0,0],[0,1,0],[1+tiny,0,0],[2,0,0],[1+tiny,1,0]], [0,1,2], [3,4,5], False),
        ('coplanar_overlap', [[0,0,0],[1,0,0],[0,1,0],[.2,.2,0],[.8,.2,0],[.2,.8,0]], [0,1,2], [3,4,5], True),
        ('tiny_coplanar_overlap', [[0,0,0],[1,0,0],[0,1,0],[1-tiny,0,0],[2,0,0],[1-tiny,tiny,0]], [0,1,2], [3,4,5], True),
        ('shared_edge_opposite', [[0,0,0],[1,0,0],[0,1,0],[0,-1,0]], [0,1,2], [1,0,3], False),
        ('shared_edge_same_side', [[0,0,0],[1,0,0],[0,1,0],[.2,.2,0]], [0,1,2], [0,1,3], True),
        ('noncoplanar_shared_edge', [[0,0,0],[1,0,0],[0,1,0],[0,0,1]], [0,1,2], [1,0,3], False),
        ('coplanar_shared_vertex', [[0,0,0],[1,0,0],[0,1,0],[-1,0,0],[0,-1,0]], [0,1,2], [0,3,4], False),
        ('noncoplanar_shared_vertex', [[0,0,0],[1,0,0],[0,1,0],[-1,0,1],[0,-1,1]], [0,1,2], [0,3,4], False),
        ('shared_vertex_overlap_ray', [[0,0,0],[1,0,0],[0,1,0],[.25,0,0],[0,-1,0]], [0,1,2], [0,3,4], True),
        ('shared_vertex_crossing_segment', [[0,0,0],[1,0,0],[0,1,0],[.25,.25,tiny],[.25,.25,-tiny]], [0,1,2], [0,3,4], True),
        ('nearly_parallel_crossing', [[0,0,0],[1,0,0],[0,1,0],[.75,.25,tiny],[.25,.75,-tiny]], [0,1,2], [0,3,4], True),
        ('distinct_id_point_touch', [[0,0,0],[1,0,0],[0,1,0],[0,0,0],[-1,0,0],[0,-1,0]], [0,1,2], [3,4,5], True),
        ('distinct_id_edge_touch', [[0,0,0],[1,0,0],[0,1,0],[0,0,0],[1,0,0],[0,-1,0]], [0,1,2], [3,4,5], True),
        ('duplicate_physical_face', [[0,0,0],[1,0,0],[0,1,0]], [0,1,2], [2,1,0], True),
    ]


@pytest.mark.parametrize('name,points,a,b,expected', cases(), ids=[v[0] for v in cases()])
def test_exact_adversarial_cases_and_all_vertex_orders(name, points, a, b, expected):
    x = np.asarray(points, dtype=float)
    for pa in permutations(a):
        for pb in permutations(b):
            assert triangles_cross(x, pa, pb) is expected
            assert triangles_cross(x, pb, pa) is expected
    cache = ExactTriangleIntersector(x, np.asarray([a,b]))
    assert cache.intersects(0,1) is expected
    assert cache.intersects(1,0) is expected
    assert cache.nonlocal_pairs([[0,1],[1,0]]) == ([(0,1),(1,0)] if expected else [])


@pytest.mark.parametrize('power', [-500,-80,0,80,500])
def test_power_of_two_scale_and_signed_axis_rigid_transform(power):
    # This transform is exact for the dyadic fixture values; it does not move
    # a boundary case through arbitrary floating rotation roundoff.
    matrix = np.asarray([[0.,-1.,0.],[0.,0.,1.],[-1.,0.,0.]])
    assert np.linalg.det(matrix) == 1.
    for _, points, a, b, expected in cases():
        x = np.asarray(points, dtype=float)
        transformed = np.ldexp(x@matrix, power)
        assert triangles_cross(transformed,a,b) is expected


def test_dyadic_translation_preserves_small_gap_and_crossing():
    for _, points, a, b, expected in cases():
        x = np.asarray(points, dtype=float)
        transformed = x+np.asarray([.125,-.125,.25])
        # Translation can round an arbitrarily tiny *overlap*, so these
        # selected representable fixtures retain their exact affine geometry.
        assert triangles_cross(transformed,a,b) is expected


def test_arbitrary_rigid_rotations_for_positive_margin_cases():
    rng = np.random.default_rng(146)
    for _ in range(8):
        rotation,_ = np.linalg.qr(rng.normal(size=(3,3)))
        if np.linalg.det(rotation)<0:
            rotation[:,0] *= -1
        for name,points,a,b,expected in (cases()[0],cases()[3]):
            # The coplanar-overlap fixture is deliberately excluded: arbitrary
            # floating transforms need not preserve exact coplanarity.
            if name=='coplanar_overlap':
                continue
            x=np.asarray(points,dtype=float)@rotation+np.asarray([.13,-.24,.35])
            assert triangles_cross(x,a,b) is expected


def test_subnormal_valid_triangles_do_not_underflow_to_degenerate():
    tiny=np.nextafter(0.,1.)
    x=np.asarray([[0.,0.,0.],[tiny,0.,0.],[0.,tiny,0.],[0.,0.,tiny]])
    assert triangles_cross(x,[0,1,2],[0,1,3]) is False


@pytest.mark.parametrize('bad', [np.nan,np.inf,-np.inf])
def test_nonfinite_coordinates_fail_closed(bad):
    x=np.asarray([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,bad]])
    with pytest.raises(TriangleIntersectionError):
        triangles_cross(x,[0,1,2],[0,1,2])


@pytest.mark.parametrize('face', [[0,0,1],[-1,1,2],[0,1,99],[0.,1.,2.],[False,True,False]])
def test_invalid_triangle_ids_fail_closed(face):
    x=np.asarray([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]])
    with pytest.raises(TriangleIntersectionError):
        triangles_cross(x,face,[0,1,2])


def test_exact_geometric_degeneracy_fails_even_for_disjoint_pair():
    x=np.asarray([[0.,0.,0.],[1.,0.,0.],[2.,0.,0.],[10.,0.,0.],[11.,0.,0.],[10.,1.,0.]])
    with pytest.raises(TriangleIntersectionError,match='degenerate'):
        triangles_cross(x,[0,1,2],[3,4,5])
    with pytest.raises(TriangleIntersectionError,match='degenerate'):
        ExactTriangleIntersector(x,[[0,1,2],[3,4,5]])


def test_invalid_coordinate_dtype_and_shape_fail_closed():
    for x in [np.zeros((3,3),dtype=int),np.zeros((3,3),dtype=complex),np.zeros((3,2)),np.zeros(9)]:
        with pytest.raises(TriangleIntersectionError):
            triangles_cross(x,[0,1,2],[0,1,2])


@pytest.mark.parametrize('pairs', [[[0,0]],[[-1,1]],[[0,2]],[[0.,1.]],[[False,True]],[[0,1,0]]])
def test_invalid_cached_pairs_fail_closed(pairs):
    x=np.asarray([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
    cache=ExactTriangleIntersector(x,[[0,1,2],[0,1,3]])
    with pytest.raises(TriangleIntersectionError):
        cache.nonlocal_pairs(pairs)


def test_cached_snapshot_is_independent_of_caller_mutation():
    x=np.asarray([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]])
    faces=np.asarray([[0,1,2],[0,1,3]])
    cache=ExactTriangleIntersector(x,faces)
    x[:]=0.;faces[:]=0
    assert cache.intersects(0,1) is False
    assert not cache.vertices.flags.writeable and not cache.faces.flags.writeable
    assert cache.nonlocal_pairs([])==[]
    stats=cache.statistics;stats['changed']=True
    assert 'changed' not in cache.statistics


PANEL=Path(os.environ.get('EMBRYO_EXACT_INTERSECTION_PANEL',
    '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-full-clock-refinement-v1'))


def _physical_faces(cells):
    # Saved audit face ordering: free patches by owner, then shared patches in
    # their first cell-face occurrence order. No project geometry reader needed.
    ownership={}
    for owner,faces in enumerate(cells):
        for face in faces:
            ownership.setdefault(tuple(sorted(map(int,face))),[]).append((owner,tuple(map(int,face))))
    free=[[] for _ in cells];interfaces={}
    for owners in ownership.values():
        if len(owners)==1:
            owner,face=owners[0];free[owner].append(face)
        else:
            assert len(owners)==2
            (left,face),(right,_)=owners;interfaces.setdefault((left,right),[]).append(face)
    return np.vstack([np.asarray(v,dtype=int).reshape(-1,3) for v in [*free,*interfaces.values()] if len(v)])


@pytest.mark.skipif(not (PANEL/'analysis/independent_review.json').is_file(), reason='Saved flagged-pair study unavailable')
def test_all_35_saved_false_flags_are_legal_shared_vertices_without_blanket_skip():
    total=0
    for name in [f'n{n}_{clock}' for n in [6,9,12] for clock in ['base','refined']]:
        report=json.loads((PANEL/'independent_audit_bounded_1/results'/(name+'.json')).read_text())
        audit=report['literal_case_with_declared_work_amendment']['audit']
        with np.load(PANEL/'analysis/cases'/(name+'.npz'),allow_pickle=False) as data:
            faces=_physical_faces([data[f'cell_faces_{i}'] for i in range(4)])
            states=data['states']
            for frame in audit['frames']:
                e=frame['embeddedness']
                assert len(e['examples'])==e['nonlocal_intersections'],'Do not silently test truncated examples'
                for a,b in e['examples']:
                    total+=1;x=states[frame['frame']]
                    assert len(set(faces[a])&set(faces[b]))==1
                    for pa in permutations(faces[a]):
                        for pb in permutations(faces[b]):
                            assert triangles_cross(x,pa,pb) is False
                            assert triangles_cross(x,pb,pa) is False
    assert total==35
