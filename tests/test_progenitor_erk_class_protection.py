from collections import Counter
from itertools import permutations

import numpy as np

from benchmarks.stage_response import progenitor_erk_class_protection as run
from benchmarks.stage_response.progenitor_erk_class_protection_score import original_projection


def test_cycle_projection_is_uniform_and_preserves_protected_cells():
    fixed = np.array([False, True, False, True, False])
    counts = Counter()
    for draw in permutations(range(5)):
        perm = np.array(draw)
        projected = run.project(perm,fixed)
        np.testing.assert_array_equal(projected[fixed],np.flatnonzero(fixed))
        np.testing.assert_array_equal(projected,original_projection(perm,fixed))
        counts[tuple(projected[~fixed])] += 1
    assert len(counts)==6 and set(counts.values())=={20}


def test_removing_empty_or_whole_class_and_preserving_existing_fixed_points():
    perm = np.array([0,1,2,3,5,6,4,7])
    remove = np.arange(8)<4
    np.testing.assert_array_equal(run.project(perm,remove),perm)
    np.testing.assert_array_equal(run.project(perm,np.ones(8,dtype=bool)),np.arange(8))
    remove[5] = True
    np.testing.assert_array_equal(run.project(perm,remove),[0,1,2,3,6,5,4,7])


def test_random_control_has_same_number_of_extra_protected_cells(monkeypatch):
    labels=np.array(list('GGNNGGNNNCCCCCOO'))
    base=[perm for _,_,perm in run.prev.assignments(0,0,labels)]
    class InputArchive(dict):
        def __enter__(self): return self
        def __exit__(self,*args): return False
    monkeypatch.setattr(np,'load',lambda _:InputArchive(permutations=np.array(base)))
    ops,perms,fixed=run.design(0,0,labels)
    movable=np.intersect1d(ops['G'],ops['N'])
    for draw in range(16):
        for j,cls in enumerate(run.CLASSES):
            np.testing.assert_array_equal(fixed[draw,j,movable],labels[movable]==cls)
            assert fixed[draw,j].sum()==fixed[draw,j+3].sum()
        for perm,mask in zip(perms[draw],fixed[draw]):
            np.testing.assert_array_equal(perm[mask],np.flatnonzero(mask))
            for keep in ops.values():
                np.testing.assert_array_equal(np.sort(perm[keep]), keep)
