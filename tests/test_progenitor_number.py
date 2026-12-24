import numpy as np

from benchmarks.stage_response import progenitor_number as run


def test_rosters_keep_original_focal_and_target_ids_and_match_sizes():
    labels=np.tile(np.array(list('CGNNGNGCGNCNNGGN')),24)
    levels=np.linspace(.001,.01,len(labels))
    targets,rows=run.design(1,5,labels,levels)
    host=set(range(80,96))
    foci=sorted(i for i in host if labels[i]=='C')
    reserved=set(np.concatenate(list(targets.values())))
    focal=foci[1]
    arms={(a,c):set(ids) for a,t,c,ids in rows if t==focal}
    assert len(reserved)==4
    assert all(focal in ids and reserved<=ids for ids in arms.values())
    for j in range(2):
        dp=arms['add_C',j]-host
        assert len(dp)==1 and labels[list(dp)[0]]=='C'
        assert all(len(arms['add_'+c,j])==17 and len(arms['swap_'+c,j])==16 for c in 'CGN')
        assert set.intersection(*(host-arms['swap_'+c,j] for c in 'CGN'))==host-arms['swap_C',j]
    assert (arms['add_C',0]-host)!=(arms['add_C',1]-host)
    removed=host-arms['remove_all',0]
    assert removed==set(foci)-{focal}
    assert len(arms['remove_all',0])==len(arms['remove_all_control',0])
    assert len(arms['refill_C',0])==len(arms['refill_single',0])==16
    assert all(labels[i]=='C' for i in arms['refill_C',0]-host)
    assert all(labels[i] in 'GN' for i in arms['refill_single',0]-host)
    assert len(arms['remove_all',0] & set(foci))==1


def test_secretion_matched_removal_uses_distinct_candidates_and_handles_infeasibility():
    p=np.array([.4,.8,.25,.4])
    assert run.closest_subset([0,1,2,3],2,.65,p)==(0,2)
    assert run.closest_subset([0],2,.65,p) is None
