from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from live_reporter_matio import decode_csc,sampling,traces,overlap


def test_zero_based_symmetric_csc():
    assert np.array_equal(decode_csc([1,0,2,1],[0,1,3,4],3,2),[[0,1],[1,2]])

@pytest.mark.parametrize('ir,jc,n,e',[
    ([1],[0,1,1],2,1), # asymmetric
    ([1,1,0],[0,2,3],2,1), # duplicate
    ([0],[0,1],1,1), # self
    ([1,0],[1,1,2],2,1), # not zero based pointer
    ([2,0],[0,1,2],2,1), # out of bounds
    ([1,0],[0,2,1],2,1), # invalid terminal pointer
    ([1,0],[0,1,2],2,2), # edge count
    ([1.,0.],[0,1,2],2,1), # ambiguous index dtype
])
def test_bad_csc_rejected(ir,jc,n,e):
    with pytest.raises(ValueError):decode_csc(ir,jc,n,e)


def fixture():
    c={'Name':np.array(['001_1','002_1','003_1','003_2'])}
    for m in ['Histone','Nanog','Gata6']:
        c[m+'_raw']=np.array([2.,np.nan,4.,5.]);c[m+'_interp']=np.array([2.,3.,4.,5.]);c[m+'_norm']=np.arange(4.)/3
    return c


def test_masks_do_not_claim_acquisition_metadata():
    s=sampling(fixture());assert s['Nanog']['raw_nan']==1 and s['Nanog']['observed_frame_gap_counts']=={'2':1}
    assert s['Nanog']['minmax_norm_max_abs']==0 and not s['instrument_acquisition_mask_verified']


def test_paths_copy_ancestors_and_retain_raw_missingness():
    t,r=traces(fixture(),np.array([[1,0],[1,2],[3,1]]))
    assert r['full_frame_paths']==2 and r['duplicated_ancestor_entries']==2
    assert np.isnan(t['Nanog_raw'][:,1]).all() and t['division_flag'][:,1].all()
    assert np.array_equal(t['node_index'],[[0,1,2],[0,1,3]])


def test_overlap_matches_ids_not_row_order():
    c=fixture();order=np.array([3,0,2,1]);b={k:v[order] for k,v in c.items()};inv=np.argsort(order)
    e=np.array([[0,1],[1,2],[1,3]]);b['Gata6_norm']=b['Gata6_norm']+.1
    r=overlap((c,e),(b,inv[e]));assert r['shared_nodes']==4 and r['short_only_edges_on_short_nodes']==0
    assert r['fields']['Nanog_raw']['differing']==0 and r['fields']['Gata6_norm']['differing']==4
