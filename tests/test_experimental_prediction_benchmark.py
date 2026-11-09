"""Scientific failure modes in the outcome-holdout benchmark."""
import importlib.util
from pathlib import Path
import copy
import json
import numpy as np
import pytest

path=Path(__file__).resolve().parents[1]/'benchmarks/stage_response/benchmark.py'
spec=importlib.util.spec_from_file_location('stage_response_benchmark',path)
b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)


def row(exp,regime,arm,cell='1',label='EPI'):
    return dict(Experiment=exp,Regime=regime,Embryo_ID=exp+'_'+arm,Treatment=arm,
        Tt_length='20h',Xpoint='ep',Markers='C2G6NG',TE_ICM='ICM',Cell_ID=cell,
        **{'Identity.km':label})


def fixture():
    c=b.read(b.PROTOCOL);rows=[];refs=[]
    for e,r,date in [('misleading_R4','R5','20140101'),('early','R3','20140201'),
                     ('late','R4','20140301'),('old','R6','20140401'),
                     ('shared','R5','20140301')]:
        refs.append(dict(Experiment=e,Exp_date=date))
        rows.extend(row(e,r,a) for a in ['Control','PD03_1'])
    return c,rows,refs


def test_split_uses_corrected_stage_and_excludes_shared_dates():
    c,rows,refs=fixture();records,excluded,calibration=b.select(rows,refs,c)
    assert calibration=={'misleading_R4','early'}
    assert any(r['Experiment']=='shared' and r['reason']=='shared_evaluation_collection_date' for r in excluded)
    assert {r['Embryo_ID'] for r in records if r['split']=='calibration'}.isdisjoint(
        r['Embryo_ID'] for r in records if r['split']=='evaluation')
    # Classes are not inspected when choosing the split.
    for r in rows:r['Identity.km']='UNKNOWN'
    assert b.select(rows,refs,c)[0]==records


def test_fraction_keeps_intermediates_and_rejects_missing_classes():
    rows=[row('x','R5','Control',str(i),label) for i,label in enumerate(['EPI','PRE','DP','DN'])]
    assert b.embryo_fractions(rows,['x_Control'])['x_Control']['p_epi']==.25
    rows[0]['Identity.km']='NA'
    with pytest.raises(ValueError,match='invalid author'):b.embryo_fractions(rows,['x_Control'])


def test_exact_duplicate_is_flagged_with_sensitivity():
    r=row('x','R5','Control')
    g=row('x','R5','Control','2','PRE')
    result=b.embryo_fractions([r,r,g],['x_Control'])['x_Control']
    assert result['exact_duplicate_rows']==1
    assert result['p_epi']==2/3
    assert result['p_epi_unique']==.5
    conflict=dict(r);conflict['Identity.km']='PRE'
    with pytest.raises(ValueError,match='Conflicting duplicate'):
        b.embryo_fractions([r,conflict],['x_Control'])


def test_effect_weights_embryos_within_litters_not_cells():
    records=[dict(Embryo_ID=k,Regime='R4',Experiment='litter',collection_date='date',Treatment=a)
        for k,a in [('c1','Control'),('c2','Control'),('d','PD03_1')]]
    r=b.effects(records,{'c1':0.,'c2':1.,'d':1.},'Control','PD03_1')
    assert r[0]['effect']==.5


def test_archive_never_overwrites(tmp_path):
    p=tmp_path/'x.json';b.write_new(p,{'a':1});b.write_new(p,{'a':1})
    with pytest.raises(ValueError,match='Preserve'):b.write_new(p,{'a':2})


def test_full_ligand_matches_exact_blockade_limit(tmp_path):
    c=b.read(b.PROTOCOL);c['root']=str(tmp_path)
    r=b.structural_check(c)
    assert r['passed']
    assert all(x['ligand_changed'] for x in r['records'])
    assert all(min(x['endpoint_N'])>9 for x in r['records'])


def test_score_requires_frozen_complete_predictions(tmp_path,monkeypatch):
    c,rows,refs=fixture();c['root']=str(tmp_path)
    monkeypatch.setattr(b,'load_source',lambda config:(rows,refs))
    b.prepare(c)
    records=b.read(tmp_path/'prepared/split.json')['records']
    model=tmp_path/'model.json';model.write_text('{}')
    p=dict(protocol_sha256=b.digest(b.PROTOCOL),source_sha256=c['source_sha256'],
           calibration_passed=True,frozen_model_files=[dict(path=str(model),sha256=b.digest(model))],
           predictions=[dict(Embryo_ID=r['Embryo_ID'],p_epi=1.) for r in records if r['split']=='evaluation'])
    pred=tmp_path/'prediction.json';pred.write_text(json.dumps(p))
    result=b.score(c,pred)
    assert all(s['point_accuracy_passed'] for s in result['summaries'])
    assert not result['beats_all_baselines'] # a trivial accurate baseline is not mechanistic skill
    p['predictions'].pop();pred.write_text(json.dumps(p))
    with pytest.raises(ValueError,match='Exactly one'):b.score(c,pred)
    model.write_text('{"changed":true}');pred.write_text(json.dumps(p))
    with pytest.raises(ValueError,match='Changed fitted'):b.score(c,pred)
