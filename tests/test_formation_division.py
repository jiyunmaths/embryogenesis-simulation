"""Scientific timing, unbiased entry selection and unchanged numerical methods."""
from copy import deepcopy
import importlib.util
import inspect
from pathlib import Path
import numpy as np
import pytest
from embryo.formation_division_gpu import FormationDivisionGpu,DUE,ORIGIN
from embryo.post_pattern_gpu import PostPatternGpu
from embryo.formation_division_assays import select_mothers,formation_overlap,pair_overlap

ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/'archive/study-runs/2026-11-03-formation-division'
OLD=HERE.with_name('2026-11-03-post-pattern-division')
spec=importlib.util.spec_from_file_location('formation_runner_tests',HERE/'run.py')
C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)


def test_existing_numerical_methods_and_complete_checkpoint_schema_are_retained():
    for name in ('step','divide','_complete_division','refresh'):
        assert getattr(FormationDivisionGpu,name) is getattr(PostPatternGpu,name)
    for name in ('checkpoint','restore'):
        assert inspect.getsource(getattr(FormationDivisionGpu,name))==inspect.getsource(getattr(PostPatternGpu,name)).replace('post_pattern_spec','formation_division_spec')
    for name in ('reference.py','worker.py'):
        assert (HERE/name).read_bytes()==(OLD/name).read_bytes()
    expected=(OLD/'audit.py').read_text().replace('len(h) == 201','len(h) == 161').replace('np.arange(201)','np.arange(161)').replace("meta['time'] == 30","meta['time'] == 24")
    assert expected==(HERE/'audit.py').read_text()


def test_scoped_inventory_preserves_model_and_solver_tolerances():
    jobs,refs=C.inventory();old=C.R.read(C.SOURCE/'protocol.json')['jobs']
    assert len(jobs)==4 and len(refs)==16 and len({r['key'] for r in refs})==16
    assert ORIGIN==16.2 and DUE==(16.8,17.85)
    for j in jobs:
        parent=next(v for v in old if v['clock']==j['clock'])
        assert j['mechanical_config']==dict(parent['mechanical_config'],max_cells=34)
        assert j['observation_count']==161 and j['event_count']==(33 if j['branch']=='division' else 31)
    assert {(j['method'],j['rtol'],j['atol'],j['max_step']) for j in refs}=={(m,t,t/100,.0046875) for m in ('Radau','BDF') for t in (1e-12,1e-13)}


def test_entry_selection_uses_no_later_outcomes_and_excludes_sisters():
    h=[dict(time=16.2,ids=list(range(32)),addresses=[format(i,'05b') for i in range(32)],dividing_ids=[],
        profiles={t:[0]*32 for t in ('0.15/0.85','0.2/0.8','0.25/0.75')})]
    future=deepcopy(h[0]);future['time']=24.;future['profiles']={t:[1,-1]*16 for t in future['profiles']}
    a=h+[future];b=deepcopy(a)
    expected=[dict(address='00000',source_label=0),dict(address='00010',source_label=0)]
    assert select_mothers(dict(fine=a,refined=b))==expected
    for labels in b[-1]['profiles'].values():labels[:]=[1]*32
    assert select_mothers(dict(fine=a,refined=b))==expected
    b[0]['profiles']['0.2/0.8'][0]=1
    with pytest.raises(ValueError,match='precedes|precede'):select_mothers(dict(fine=a,refined=b))


def synthetic(onset=17.55):
    h=[]
    for i in range(27):
        t=round(16.2+.15*i,8);active=[1] if 16.8<=t<17.7 or 17.85<=t<18.75 else []
        h.append(dict(time=t,dividing_ids=active,profiles={k:[1,-1] if t>=onset else [0,0] for k in ('0.15/0.85','0.2/0.8','0.25/0.75')}))
    return h,[dict(time=17.7002),dict(time=18.7502)]


def test_formation_requires_sustained_overlap_not_endpoint_contrast():
    h,e=synthetic();yes=formation_overlap(h,e)
    assert yes['primary_overlap_demonstrated'] and yes['thresholds']['0.2/0.8']['new_births_in_formation_window']==1
    late=formation_overlap(*synthetic(19.05));assert not late['primary_overlap_demonstrated']
    absent=formation_overlap(*synthetic(25.));assert not absent['primary_overlap_demonstrated']
    assert pair_overlap(yes,yes)['both_primary_overlap_demonstrated']
    assert not pair_overlap(yes,late)['primary_overlap_agreement']


def test_old_or_partial_checkpoint_is_rejected(tmp_path):
    file=tmp_path/'old.npz';np.savez(file,numerical_backend=PostPatternGpu.numerical_backend)
    with pytest.raises(ValueError,match='checkpoint required'):FormationDivisionGpu.restore(file)


def test_actual_source_entry_is_all_intermediate_at_both_clocks():
    h={c:C.R.read(C.SOURCE/f'h1203_material_{c}/history.json') for c in ('fine','refined')}
    assert select_mothers(h)==[dict(address='00000',source_label=0),dict(address='00010',source_label=0)]
