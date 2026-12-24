import importlib.util
import json
from pathlib import Path
import numpy as np
import pytest

REPO=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('surface_report_recovery',REPO/'archive/study-runs/2026-11-08-surface-contact-tension/recover_reports.py')
r=importlib.util.module_from_spec(spec);spec.loader.exec_module(r)


def test_reproduce_original_energy_bool_without_changing_numerical_value():
    history=[dict(energy=1.,projected_rate=0.,volume_error=0.,boundary_occupancy=0.,simplex_error=0.,minimum_phase=0.),
             dict(energy=.9,projected_rate=0.,volume_error=0.,boundary_occupancy=0.,simplex_error=0.,minimum_phase=0.)]
    gates=r.w.path_checks(history,r.w.read(r.w.CONFIG)['limits'])
    assert isinstance(gates['energy'],np.bool_)
    with pytest.raises(TypeError): json.dumps(gates)
    repaired=r.native(gates)
    assert repaired==gates and all(repaired.values())
    assert json.loads(json.dumps(repaired))==repaired
    history[1]['energy']=1.1
    assert r.native(r.w.path_checks(history,r.w.read(r.w.CONFIG)['limits']))['energy'] is False


def test_recursive_normalization_preserves_values_and_failure(tmp_path):
    value=dict(ok=np.bool_(False),amount=np.array([.2,.3]),time=np.float64(2),count=np.int64(3))
    path=tmp_path/'result.json';r.save(path,value)
    assert json.loads(path.read_text())==dict(ok=False,amount=[.2,.3],time=2.,count=3)
    with pytest.raises(FileExistsError): r.save(path,value)
    with pytest.raises(ValueError): r.save(tmp_path/'nonfinite.json',dict(x=np.float64(np.nan)))


def test_running_coordinator_or_other_failure_cannot_be_recovered(tmp_path,monkeypatch):
    (tmp_path/'coordinator.lock').touch()
    monkeypatch.setattr(r.w,'verify',lambda p:None)
    records={'protocol.json':{},'status.json':{'state':'running'},'failure.json':{'traceback':'TypeError: Object of type bool is not JSON serializable'}}
    monkeypatch.setattr(r.w,'read',lambda p:records[Path(p).name])
    with pytest.raises(ValueError,match='Only the completed'): r.recover(tmp_path)
    records['status.json']['state']='failed';records['failure.json']['traceback']='Numerical gate failed'
    with pytest.raises(ValueError,match='Only the completed'): r.recover(tmp_path)


def test_live_lock_blocks_recovery(tmp_path):
    import fcntl
    with (tmp_path/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        with pytest.raises(BlockingIOError): r.recover(tmp_path)
