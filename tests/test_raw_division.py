from pathlib import Path
import sys,json,copy
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
from raw_division import topology,marker_response,analyze,verify_split
BASE=Path(__file__).resolve().parents[1]/'benchmarks/stage_response'

def test_registered_split():
    c=json.loads((BASE/'raw_division_config.json').read_text());verify_split(c)
    c['recordings']['NG-1']['role']='development'
    with pytest.raises(ValueError):verify_split(c)

def test_duplicate_recording_rejected():
    c=json.loads((BASE/'raw_division_config.json').read_text());c['recordings']['NG-2']['file']=c['recordings']['NG-1']['file']
    with pytest.raises(ValueError):verify_split(c)

@pytest.mark.parametrize('names,e',[
    (['001_1','001_1'],[[0,1]]),(['001_1','003_1'],[[0,1]]),
    (['001_1','001_2','002_1'],[[0,2],[1,2]]),
    (['001_1','002_1'],[[0,1],[1,0]])])
def test_bad_ancestry(names,e):
    with pytest.raises(ValueError):topology(names,np.array(e))

def test_daughters_equal_weight_despite_unequal_sampling():
    r=marker_response(np.array([10.,10.,20.,20.,40.,10.,10.]),[0,1],[[[2,3],[4]],[[5],[6]]])
    assert r['metrics']=={'early':.5,'late':1.5,'late_minus_early':1.}

def test_baseline_uses_pre_only_and_gain_not_offset_invariance():
    a=np.array([10.,10.,20.,30.,20.,30.]);bins=[[[2],[3]],[[4],[5]]]
    r=marker_response(a,[0,1],bins);scaled=marker_response(4*a,[0,1],bins);offset=marker_response(a+10,[0,1],bins)
    assert r['metrics']==scaled['metrics'] and r['metrics']!=offset['metrics']
    a[2:]=999
    assert marker_response(a,[0,1],bins)['baseline']==10

def test_missing_samples_are_not_interpolated():
    r=marker_response(np.array([10.,np.nan,20.,np.nan]),[0,1],[[[2],[3]],[[2],[3]]])
    assert set(r['reasons'])=={'insufficient_mother_samples','missing_daughter_bin'} and 'metrics' not in r

def tree():
    names=[f'{i:03}_1' for i in range(1,10)]+[f'{i:03}_2' for i in range(10,18)]+[f'{i:03}_3' for i in range(10,18)]
    edges=[(i,i+1) for i in range(8)]+[(8,9),(8,17)]+[(i,i+1) for i in range(9,16)]+[(i,i+1) for i in range(17,24)]
    raw={k:np.full(25,10.) for k in ['Nanog','Gata6','Histone']}
    cfg=dict(pre_frames=8,post_frames=8,bin_frames=4,minimum_pre_samples=2,markers=list(raw),primary_markers=['Nanog','Gata6'])
    return np.array(names),np.array(edges),raw,cfg

def test_complete_window_and_quality_intersection():
    n,e,r,c=tree();a=analyze(n,e,r,c,[]);assert a['summary']['primary_eligible']==1
    b=analyze(n,e,r,c,[[17,20]]);assert b['summary']['primary_eligible']==0
    assert 'quality_window_intersection' in b['events'][0]['common_exclusions']

def test_first_frame_censoring_and_no_fate_selection():
    n,e,r,c=tree();e=e[8:]-8;n=n[8:];r={k:v[8:] for k,v in r.items()}
    a=analyze(n,e,r,c,[]);assert a['summary']['divisions']==1 and a['summary']['primary_eligible']==0
    assert 'incomplete_mother_window' in a['events'][0]['common_exclusions']

def test_histone_missingness_does_not_select_primary():
    n,e,r,c=tree();r['Histone'][:]=np.nan;a=analyze(n,e,r,c,[])
    assert a['summary']['primary_eligible']==1 and a['summary']['markers']['Histone']['events']==0

def test_parent_segment_does_not_cross_previous_division():
    from raw_division import segments
    names=['001_1','002_1','002_2','003_1','004_1','004_2']
    f,p,c=topology(names,np.array([[0,1],[0,2],[1,3],[3,4],[3,5]]))
    before,after=segments(3,p,c);assert before==[1,3] and after==[[4],[5]]
