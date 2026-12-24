"""Small manufactured byte-integrity guards; no scientific solver imports."""
import importlib.util
import json
from pathlib import Path
import pytest

spec=importlib.util.spec_from_file_location('partition_seal',Path(__file__).with_name('verify_and_seal.py'))
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)


def miniature(tmp_path):
    for name in ('cases','case_receipts'):(tmp_path/name).mkdir()
    raw=tmp_path/'cases/one.npz';raw.write_bytes(b'accepted-scientific-bytes')
    source=dict(context='local',source_clock=1,pi=0,origin='sham',solver='Radau',file='parent.npz',sha256='parent-pin',target_parent=3)
    cfg=dict(contexts=['local'],source_clocks=[1],preparations=[0],origins=['sham'],solvers=['Radau'],arms=['biased_birth'],inputs=[source])
    row={k:v for k,v in source.items() if k not in ('file','sha256')}
    row.update(arm='biased_birth',key='one',file='cases/one.npz',sha256=module.sha(raw),source_file='parent.npz',
               source_sha256='parent-pin',segments=[dict(phase=0,success=True,reached_end=True,cells=64),
                   dict(phase=1,success=True,reached_end=True,cells=128)],numerical_pass=True,checks=[dict(passed=True)])
    (tmp_path/'case_receipts/one.json').write_text(json.dumps(row))
    return cfg,row


def test_every_raw_case_byte_is_bound_before_and_after_copy(tmp_path):
    cfg,row=miniature(tmp_path);module.verify_cases(tmp_path,cfg,[row],module.Checks(),expected_count=1)
    (tmp_path/row['file']).write_bytes(b'changed-after-audit')
    with pytest.raises(ValueError,match='one/raw'):module.verify_cases(tmp_path,cfg,[row],module.Checks(),expected_count=1)


def test_receipt_and_duplicate_coverage_are_exact(tmp_path):
    cfg,row=miniature(tmp_path);altered=dict(row,segments=3)
    (tmp_path/'case_receipts/one.json').write_text(json.dumps(altered))
    with pytest.raises(ValueError,match='one/receipt'):module.verify_cases(tmp_path,cfg,[row],module.Checks(),expected_count=1)
    with pytest.raises(ValueError,match='case_identity_count'):module.verify_cases(tmp_path,cfg,[row,row],module.Checks(),expected_count=2)


def test_existing_artifacts_are_only_accepted_when_byte_equal(tmp_path):
    source=tmp_path/'source';destination=tmp_path/'destination';source.write_bytes(b'original')
    module.copy_equal(source,destination);module.copy_equal(source,destination)
    destination.write_bytes(b'older-preserved')
    with pytest.raises(ValueError,match='Refuse to overwrite'):module.copy_equal(source,destination)
    assert destination.read_bytes()==b'older-preserved'


def test_summary_keeps_quantitative_fidelity_separate_from_retention():
    rows=[]
    for context in ('shared','local'):
        for origin in ('sham','pulse'):
            for arm in ('copy_birth','biased_birth'):
                for pi in range(6):
                    for clock in (0,1):
                        for solver in ('BDF','Radau'):
                            value=.012 if (context,origin,pi)==('local','sham',4) else .001
                            rows.append(dict(context=context,origin=origin,arm=arm,pi=pi,source_clock=clock,solver=solver,
                                selected_distances_to_no_birth=[[value],[value]],established_inheritance=True,no_birth_profile_fidelity=value<=.01))
    summary=module.expected_summary(rows)
    assert len(summary)==48 and all(r['established_inheritance'] for r in summary)
    failures=[r for r in summary if not r['no_birth_profile_fidelity']]
    assert len(failures)==2 and all((r['context'],r['origin'],r['preparation'])==('local','sham',4) for r in failures)
