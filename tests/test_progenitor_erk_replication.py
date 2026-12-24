from benchmarks.stage_response import progenitor_erk_replication as study
from benchmarks.stage_response.progenitor_erk_replication_score import evaluate


def sample(qualified, counts, positives=1):
    arm=dict(counts=counts, wave=.01, exact=12,direct_exact=14,
             changes=dict(corrected_fp=0,new_fp=0,rescued_fn=0,lost_tp=0))
    return dict(feasible=True,ok=qualified,positive=positives,tags=2,fixed=.1,arms={'marker':arm,'matched':arm})


def test_replication_thresholds_include_boundary_and_require_witnesses():
    row=sample(True,[8,1,9,2])
    assert evaluate([row]*5,'matched',True)['pass_point']
    assert evaluate([row]*4,'matched',True)['pass_point'] is None
    failing=sample(True,[7,1,9,3])
    assert evaluate([failing]*5,'matched',True)['pass_point'] is False


def test_unqualified_reference_bounds_use_only_forecast_signs():
    rows=[sample(True,[8,1,9,2])]*5+[sample(False,[2,3,4,1])]
    result=evaluate(rows,'matched',True)
    assert result['pass_point'] is None
    assert result['sensitivity_bounds']==[40/55,45/55]


def test_histories_disjoint_and_groups_balanced():
    assert min(study.IDS)>max(study.noise.IDS)
    for start in study.IDS[::36]:
        assert [sum(i%3==k for i in range(start,start+36)) for k in range(3)]==[12]*3
