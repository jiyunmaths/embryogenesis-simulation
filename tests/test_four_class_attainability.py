"""Control-flow and grouping checks with manufactured data only."""
from copy import deepcopy
from pathlib import Path
import sys

import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/stage_response'))
import four_class_attainability as audit


def test_protocol_keeps_protected_inputs_and_no_fitting():
    cfg = audit.read(audit.PROTOCOL)
    audit.validate_protocol(cfg)
    for mutation in ('late','fit','inputs'):
        changed = deepcopy(cfg)
        if mutation == 'late':
            changed['execution']['late_Saiz_opened'] = True
        elif mutation == 'fit':
            changed['execution']['new_kinetic_or_observation_parameter_fits'] = 1
        else:
            changed['inputs_sha256']['/tmp/unregistered-input'] = '0'*64
        with pytest.raises(ValueError):
            audit.validate_protocol(changed)


def test_groups_do_not_mix_start_and_endpoint_and_retain_rare_classes():
    rows=[]
    for point, arm, gene, label in [('sp','Littermate',1,'DP'),('ep','Control',0,'DN'),('ep','PD03_1',2,'DP')]:
        rows.append(dict(Xpoint=point,Treatment=arm,Experiment='test',Embryo_ID=arm,
                         Cell_ID=1,**{'Identity.km':label,'N':gene,'G':gene}))
    cfg=dict(calibration=dict(N_channel='N',G_channel='G'))
    groups=audit.audit_groups(rows,cfg)
    pooled=[r for r in groups if r['group'][0]=='pooled_point']
    assert len(pooled)==2
    start=next(r for r in pooled if r['group'][1]=='sp')
    endpoint=next(r for r in pooled if r['group'][1]=='ep')
    assert start['rows']==1 and start['classes']['DN']==0
    assert endpoint['rows']==2 and endpoint['dp_dn_coexist']
    assert all(set(r['classes'])==set(audit.CLASSES) for r in groups)


def test_conflict_witness_points_to_labeled_source_records():
    rows=[dict(Xpoint='ep',Treatment='Control',Experiment='test',Embryo_ID='e',Cell_ID=i,
               **{'Identity.km':label,'N':value,'G':value})
          for i,(label,value) in enumerate([('DP',0),('DN',2)])]
    groups=audit.audit_groups(rows,dict(calibration=dict(N_channel='N',G_channel='G')))
    witness=groups[0]['constraints']['channels'][0]['conflict_witness']
    assert witness['high_record']['Identity.km']=='DP'
    assert witness['low_record']['Identity.km']=='DN'
    assert not groups[0]['constraints']['feasible']


def test_overwrite_rejected_before_input_read(monkeypatch,tmp_path):
    output=tmp_path/'existing'
    output.mkdir()
    def forbid(_):
        raise AssertionError('Inputs must not be opened when output exists')
    monkeypatch.setattr(audit,'sha',forbid)
    with pytest.raises(ValueError,match='overwrite'):
        audit.run(output)


def test_duplicate_sensitivity_preserves_bounds_but_can_change_counts():
    row=dict(Xpoint='ep',Treatment='Control',Experiment='test',Embryo_ID='e',Cell_ID=1,
             **{'Identity.km':'DP','N':1,'G':2})
    cfg=dict(calibration=dict(N_channel='N',G_channel='G'))
    primary=audit.audit_groups([row,row],cfg)
    unique=audit.audit_groups([row],cfg)
    audit.check_duplicate_invariance(primary,unique)
    assert primary[0]['classes']['DP']==2 and unique[0]['classes']['DP']==1
    broken=deepcopy(unique)
    broken[0]['constraints']['channels'][0]['upper_exclusive']=3
    with pytest.raises(ValueError,match='constraints'):
        audit.check_duplicate_invariance(primary,broken)
