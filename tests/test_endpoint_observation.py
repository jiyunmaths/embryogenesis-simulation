import importlib.util
from pathlib import Path
import numpy as np

P=Path(__file__).parents[1]/'benchmarks/stage_response/endpoint_observation.py'
spec=importlib.util.spec_from_file_location('endpoint_observation',P)
e=importlib.util.module_from_spec(spec);spec.loader.exec_module(e)


def rows():
    return [dict(Experiment=exp,Embryo_ID=exp+arm,Cell_ID=str(i),Treatment=arm,
                 **{'CH5.ebLogCor':n,'CH4.ebLogCor':g,'Identity.km':label})
            for exp in ['A','B'] for arm in e.ARMS
            for i,(n,g,label) in enumerate([(5,1,'EPI'),(1,5,'PRE'),(5,5,'DP'),(1,1,'DN')])]


def test_control_only_training_does_not_read_withheld_or_treated_labels():
    rr=rows();a=e.analyze(rr,['A','B'])['folds'][1]
    swapped={'EPI':'PRE','PRE':'EPI','DP':'DN','DN':'DP'}
    changed=[dict(r,**{'Identity.km':swapped[r['Identity.km']]}) if r['Experiment']=='A' or r['Treatment']=='PD03_1' else r for r in rr]
    other=e.analyze(changed,['A','B'])['folds'][1]
    assert a['rectangle']==other['rectangle'] and a['centroid']==other['centroid']
    assert [r['centroid'] for r in a['cells']]==[r['centroid'] for r in other['cells']]


def test_two_marker_centroids_preserve_intermediates_and_absent_classes_are_explicit():
    rr=rows();model=e.fit_centroids(rr)
    assert e.predict_centroids(rr,model)==[r['Identity.km'] for r in rr]
    model=e.fit_centroids([r for r in rr if r['Identity.km']!='DN'])
    assert model['unsupported']==['DN']
    assert 'DN' not in e.predict_centroids(rr,model)


def test_label_calibration_does_not_identify_model_cuts():
    rr=rows();model=e.b.fit(rr);report=e.mapping_check(rr,model)
    assert report['choices']==81 and report['classes_preserved'] and report['bounded']
    assert all(s['raw_N_threshold']>model['thresholds'][0] for s in report['N_cut_sensitivity'])


def test_arm_effects_do_not_pool_unequal_cell_numbers():
    rr=rows();rr += [r.copy() for r in rr if r['Embryo_ID']=='AControl']*4
    summary=e.evaluate(rr,[r['Identity.km'] for r in rr])
    assert summary['measurement_passed']
    assert all(x['error']==0 for x in summary['effects'])
    assert summary['arms']['Control']['balanced_accuracy']==1
