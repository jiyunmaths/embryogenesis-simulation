"""Cross-history matching, preserved audit equations and safe reporting."""
from copy import deepcopy
import importlib.util
import inspect
import json
from pathlib import Path
import sys
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
HERE = REPO/'archive/study-runs/2026-11-06-division-feedback-1203-launch-recovery'
OLD = HERE.with_name('2026-11-05-division-feedback')


def load(file, name):
    spec = importlib.util.spec_from_file_location(name, file)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


C = load(HERE/'run.py', 'feedback_replication_run')
P = load(OLD/'run.py', 'feedback_first_history_run')


def test_replication_preserves_worker_equations_schedule_and_reference_inventory():
    assert C.HISTORY == 1203 and P.HISTORY == 1202
    assert C.DUE == P.DUE and C.ROOT != P.ROOT and C.ENTRY != P.ENTRY
    assert inspect.getsource(C.gpu_worker) == inspect.getsource(P.gpu_worker)
    for name in ('audit.py', 'reference.py', 'worker.py', 'assessment.py'):
        assert (HERE/name).read_bytes() == (OLD/name).read_bytes()
    jobs, refs = C.inventory(); accepted = C.R.read(C.ON_ROOT/'protocol.json')
    assert jobs == accepted['jobs'] and refs == accepted['references']
    assert len(jobs) == 4 and len(refs) == 16
    first_jobs, first_refs = P.inventory()
    for job, before in zip(jobs, first_jobs):
        assert job['mechanical_config'] == dict(before['mechanical_config'], seed=1203)
        for key in ('clock', 'event_count', 'final_cells', 'observation_count'):
            assert job[key] == before[key]
    assert {(r['method'], r['rtol'], r['atol'], r['max_step']) for r in refs} == {
        (r['method'], r['rtol'], r['atol'], r['max_step']) for r in first_refs}


def test_source_qualification_is_recorded_by_branch_without_promoting_wave():
    assert C.EXPERIMENT['source_cellwise_qualification'] == {'no_division': True, 'division': False}
    for branch, root in [('no_division', C.ON_BASE), ('division', C.ON_ROOT/'division')]:
        review = C.R.read(root/'review.json')
        assert review['aggregate_accepted']
        assert review['cell_specific_claims_qualified'] == C.EXPERIMENT['source_cellwise_qualification'][branch]
    for clock in ('fine', 'refined'):
        entry = C.R.read(C.ENTRY/clock/'history.json')[-1]
        assert entry['time'] == 16.2 and sorted(entry['addresses']) == C.ADDRESSES and not entry['dividing_ids']
        assert all(set(v) == {0} for v in entry['profiles'].values())


def test_exact_entry_check_normalizes_only_the_declared_intervention():
    original = C.R.read(C.ON_BASE/'h1203_no_division_fine/initial-signature.json')
    altered = deepcopy(original)
    altered['feedback_spec'].update(cg=0., ca=0.)
    altered['post_spec']['condition'] = 'division'
    altered['arrays']['due']['sha256'] = 'declared-schedule-array'
    assert C.initial_state(original) == C.initial_state(altered)
    altered['arrays']['phase_carry']['sha256'] = 'unintended-change'
    assert C.initial_state(original) != C.initial_state(altered)
    altered = deepcopy(original); altered['post_spec']['division_due']['00000'] += .1
    with pytest.raises(AssertionError): C.initial_state(altered)


def test_report_wrapper_preserves_numpy_false_values_and_restores_writer(monkeypatch, tmp_path):
    monkeypatch.setattr(C, 'ROOT', tmp_path)
    (tmp_path/'division/pairs').mkdir(parents=True)
    original = C.R.write
    calls = []
    def fake_review(branch):
        C.R.write(tmp_path/branch/'pairs/clock.json', {'passed': np.bool_(False), 'error': np.float64(.01)})
        C.R.write(tmp_path/branch/'review.json', {'aggregate_accepted': np.bool_(False)})
        calls.append(branch)
        return {'aggregate_accepted': False}
    from types import SimpleNamespace
    monkeypatch.setitem(sys.modules, 'audit', SimpleNamespace(R=C.R, review=fake_review))
    assert C.audit_report('division') == {'aggregate_accepted': False}
    assert json.loads((tmp_path/'division/pairs/clock.json').read_text()) == {'passed': False, 'error': .01}
    assert json.loads((tmp_path/'division/review.json').read_text())['aggregate_accepted'] is False
    assert C.R.write is original and calls == ['division']
    with pytest.raises(ValueError): C.audit_report('division')
    assert C.R.write is original


def test_report_wrapper_rejects_scientific_output_mutation(monkeypatch, tmp_path):
    monkeypatch.setattr(C, 'ROOT', tmp_path)
    from types import SimpleNamespace
    original = C.R.write
    def invalid_review(branch): C.R.write(tmp_path/branch/'history.json', {'modified': True})
    monkeypatch.setitem(sys.modules, 'audit', SimpleNamespace(R=C.R, review=invalid_review))
    with pytest.raises(ValueError): C.audit_report('division')
    assert C.R.write is original and not (tmp_path/'division/history.json').exists()


def test_failed_actual_entry_validation_stops_before_any_production(monkeypatch, tmp_path):
    import subprocess
    monkeypatch.setitem(sys.modules, 'run', C)
    S = load(HERE/'study.py', 'feedback_replication_coordinator')
    monkeypatch.setattr(S, 'ROOT', tmp_path)
    monkeypatch.setattr(S.R, 'read', lambda p: {'jobs': [], 'references': []} if Path(p).name == 'protocol.json' else {'state': 'prepared'})
    monkeypatch.setattr(S.R, 'verify', lambda p: None)
    states = []; calls = []
    monkeypatch.setattr(S, 'write', lambda p, v: states.append(v))
    def fail(command, **kwargs):
        calls.append(command); assert command[-1] == 'validate-source'
        raise subprocess.CalledProcessError(1, command)
    monkeypatch.setattr(S.subprocess, 'run', fail)
    with pytest.raises(subprocess.CalledProcessError): S.run()
    assert len(calls) == 1 and states[-1]['state'] == 'failed' and states[-1]['completed_new_paths'] == 0


def test_actual_cli_patches_the_imported_audits_writer_when_modules_are_distinct(tmp_path):
    """Reproduce __main__/run duplication, with a genuine subprocess import."""
    import os
    import subprocess
    fake = tmp_path/'modules'; fake.mkdir()
    reports = tmp_path/'reports'; (reports/'division/pairs').mkdir(parents=True)
    (fake/'audit.py').write_text('''
import os,sys
from pathlib import Path
import numpy as np
import run
main=sys.modules['__main__']
assert main.R is not run.R, 'Regression must exercise distinct helper objects'
main.ROOT=run.ROOT=Path(os.environ['FEEDBACK_REPORT_TEST_ROOT'])
R=run.R
def review(branch):
    R.write(run.ROOT/branch/'pairs/clock.json',dict(passed=np.bool_(False)))
    R.write(run.ROOT/branch/'review.json',dict(aggregate_accepted=np.bool_(False)))
''')
    script = 'import runpy,sys;sys.argv=[sys.argv[1],"review","--branch","division"];runpy.run_path(sys.argv[0],run_name="__main__")'
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(fake), str(HERE), str(REPO)]),
        FEEDBACK_REPORT_TEST_ROOT=str(reports), OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    subprocess.run([sys.executable, '-c', script, str(HERE/'run.py')], env=env, cwd=REPO, check=True)
    assert json.loads((reports/'division/pairs/clock.json').read_text()) == {'passed': False}
    assert json.loads((reports/'division/review.json').read_text()) == {'aggregate_accepted': False}
