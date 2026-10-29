import inspect
import json
from pathlib import Path

import numpy as np
import pytest

from embryo import moving_delayed_crossed_age_recovery as repair
from embryo import moving_delayed_crossed_age_response as original


def complete_fixture():
    waits=[];jobs=[];refs=[]
    for env,age in [(18,78),(78,18)]:
        for state in ['low','high']:
            for level,dt in original.old.LEVELS:
                waits.append(dict(seed=1101,environment_age=env,state_age=age,state=state,level=level,cell=3))
        for stage,signs in [('immediate',[-1,1]),('delayed',[0,-1,1])]:
            for state in ['low','high']:
                for sign in signs:
                    for level,dt in original.old.LEVELS:
                        jobs.append(dict(stage=stage,environment_age=env,state_age=age,state=state,
                            sign=sign,level=level,key=f'{stage}_{env}_{state}_{sign}_{level}',prefix_folder='old'))
            for sign in [-1,1]:refs.append(dict(stage=stage,environment_age=env,state_age=age,sign=sign))
    return waits,jobs,refs


def test_assessment_completes_both_clocks_and_all_contexts(monkeypatch,tmp_path):
    waits,jobs,refs=complete_fixture();seen=[]
    monkeypatch.setattr(original,'read',lambda p:dict(comparisons=refs))
    monkeypatch.setattr(original,'load_wave',lambda root,j,c:(np.full((41,2),.2 if j['state']=='high' else 0.),0.))
    def waiting(root,j):
        seen.append((j['environment_age'],j['state'],j['level']))
        u=np.full((2,16),2. if j['state']=='high' else 1.)
        # Different clocks must not accidentally share one history.
        if j['level']=='refined':u[0,3]*=1.01
        return [dict(chemistry=u.tolist()) for _ in range(161)]
    monkeypatch.setattr(original,'waiting_history',waiting)
    p=dict(jobs=waits,solver_waveform_limit=1e-5,waveform_max_error=.01,effect_floor=.01)
    with pytest.raises(StopIteration):original.assess(tmp_path,p,1101,jobs)
    records=repair.assess(tmp_path,p,1101,jobs)
    assert len(records)==8 and all(x['resolved'] for x in records)
    assert len(seen)==8 and len(set(seen))==8
    retention=json.loads((tmp_path/'h1101-waiting-separation.json').read_text())
    assert len(retention)==4
    assert {(r['environment_age'],r['level']) for r in retention}=={(18,'fine'),(18,'refined'),(78,'fine'),(78,'refined')}
    # The numerical loop and registered assessor remain byte-for-byte untouched.
    source=inspect.getsource(original.assess)
    assert repair.assessor_source().replace(repair.FIXED,repair.BROKEN)==source


@pytest.mark.parametrize('status',[
    dict(state='failed',error='FloatingPointError()',completed=64),
    dict(state='failed',error='StopIteration()',completed=63),
    dict(state='running',error='StopIteration()',completed=64)])
def test_recovery_rejects_other_failures_and_states(tmp_path,status):
    original.write(tmp_path/'status.json',status)
    record=dict(kind='reporting-only-stopiteration-recovery',stopped_status=status)
    with pytest.raises(ValueError,match='exact reviewed'):repair.validate_recovery(tmp_path,record)
