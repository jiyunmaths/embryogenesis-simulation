"""Adapter routing, provenance and fail-closed tests; no scientific jobs."""
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import pytest
import worker_numba as worker


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


@pytest.fixture
def authorized(tmp_path, monkeypatch):
    root = tmp_path/'study'
    original = tmp_path/'original.py'
    original.write_text('# An independent original-worker fixture\n')
    monkeypatch.setattr(worker, 'ORIGINAL', original)
    protocol = dict(schema='thin-contact-calibration-v1',
        pinned_sha256={str(original): worker.sha(original)}, jobs=[dict(key='doublet_test')])
    write(root/'protocol.json', protocol)
    verified = []
    def verify(value):
        for name, digest in value['pinned_sha256'].items():
            if worker.sha(name) != digest: raise ValueError('Original fixture changed')
        verified.append(True)
    module = SimpleNamespace(verify=verify)
    monkeypatch.setattr(worker, 'load_original', lambda: module)
    qualification = dict(schema=worker.SCHEMA, passed=True,
        pinned_sha256={str(path): worker.sha(path) for path in worker.REQUIRED_NEW_FILES},
        protocol_sha256=worker.sha(root/'protocol.json'),
        scope=dict(keys=['doublet_test'], threads=[1]))
    path = tmp_path/'qualification.json'
    write(path, qualification)
    return root, path, qualification, module, verified


def test_authorization_checks_all_old_and_new_pins(authorized):
    root, path, qualification, module, verified = authorized
    returned, protocol, result, evidence = worker.verify_authorization(root, 'doublet_test', path, 1)
    assert returned is module and verified == [True]
    assert result == qualification
    assert evidence['original_pin_count'] == 1
    assert evidence['qualification_sha256'] == worker.sha(path)


@pytest.mark.parametrize('mutation', ['false','string_true','missing_pin','changed_pin',
                                    'protocol','case_scope','thread_scope'])
def test_rejects_unqualified_or_changed_sources(authorized, mutation):
    root, path, qualification, module, verified = authorized
    if mutation == 'false': qualification['passed'] = False
    elif mutation == 'string_true': qualification['passed'] = 'true'
    elif mutation == 'missing_pin': qualification['pinned_sha256'].pop(str(worker.REQUIRED_NEW_FILES[0]))
    elif mutation == 'changed_pin': qualification['pinned_sha256'][str(worker.REQUIRED_NEW_FILES[0])] = '0'*64
    elif mutation == 'protocol': qualification['protocol_sha256'] = '0'*64
    elif mutation == 'case_scope': qualification['scope']['keys'] = []
    else: qualification['scope']['threads'] = []
    write(path, qualification)
    with pytest.raises(ValueError): worker.verify_authorization(root, 'doublet_test', path, 1)
    assert not (root/'cases').exists()


def test_changed_original_source_rejected(authorized):
    root, path, _, _, _ = authorized
    worker.ORIGINAL.write_text('# mutated\n')
    with pytest.raises(ValueError): worker.verify_authorization(root, 'doublet_test', path, 1)


def test_factory_changes_only_the_new_object():
    calls = []
    sim = SimpleNamespace(mechanical_step=lambda: calls.append('old'))
    class Stepper:
        def __init__(self, received): assert received is sim
        def step(self): calls.append('new')
    factory = worker.wrapped_factory(lambda spec: sim,
        on_created=lambda obj,spec: calls.append(('created',spec)), stepper_type=Stepper)
    assert factory({'one':1}) is sim
    sim.mechanical_step()
    assert calls == [('created',{'one':1}), 'new']


def test_install_restores_factory_on_failure(monkeypatch):
    import embryo.contact_calibration_setup as setup
    original = setup.make_case
    with pytest.raises(RuntimeError, match='test abort'):
        with worker.install():
            assert setup.make_case is not original
            with pytest.raises(RuntimeError, match='Nested'):
                with worker.install(): pass
            raise RuntimeError('test abort')
    assert setup.make_case is original


def test_runs_original_worker_and_records_provenance(authorized, monkeypatch):
    root, path, _, original, _ = authorized
    import embryo.contact_calibration_setup as setup
    class Stepper:
        def __init__(self, sim): self.sim = sim
        def step(self): self.sim.steps += 1
    # Exercise the actual install/context routing without JIT or integration.
    def install(*, on_created=None):
        from contextlib import contextmanager
        @contextmanager
        def context():
            saved = setup.make_case
            setup.make_case = worker.wrapped_factory(lambda spec: SimpleNamespace(steps=0),
                on_created=on_created, stepper_type=Stepper)
            try: yield
            finally: setup.make_case = saved
        return context()
    monkeypatch.setattr(worker, 'install', install)
    monkeypatch.setattr(worker.numba, 'set_num_threads', lambda count: None)
    monkeypatch.setattr(worker.numba, 'get_num_threads', lambda: 1)
    monkeypatch.setattr(worker.numba, 'threading_layer', lambda: 'test')
    def run(root, key):
        output = root/'cases'/key
        output.mkdir(parents=True)
        sim = setup.make_case(dict(kind='doublet'))
        sim.mechanical_step()
        assert sim.steps == 1
        result = dict(complete=True, passed=True, original_gates=True)
        write(output/'result.json', result)
        return result
    original.worker = run
    result = worker.run_worker(root,'doublet_test',path,1)
    backend = worker.read(root/'cases/doublet_test/backend.json')
    assert result['original_gates'] and backend['state'] == 'complete' and backend['passed'] is True
    assert backend['qualification_sha256'] == worker.sha(path)
    assert backend['result_sha256'] == worker.sha(root/'cases/doublet_test/result.json')
    with pytest.raises(FileExistsError): worker.run_worker(root,'doublet_test',path,1)


@pytest.mark.parametrize('failure', ['original_worker','post_run_qualification',
                                    'mutated_passing_qualification'])
def test_failure_is_visible_without_rewriting_original_result(authorized, monkeypatch, failure):
    root, path, qualification, original, _ = authorized
    monkeypatch.setattr(worker.numba,'set_num_threads',lambda count: None)
    monkeypatch.setattr(worker.numba,'get_num_threads',lambda: 1)
    monkeypatch.setattr(worker.numba,'threading_layer',lambda: 'test')
    import embryo.contact_calibration_setup as setup
    saved_factory = setup.make_case
    callback = {}
    from contextlib import contextmanager
    @contextmanager
    def install(*,on_created=None):
        callback['created'] = on_created
        yield
    monkeypatch.setattr(worker,'install',install)
    def run(root,key):
        output = root/'cases'/key
        output.mkdir(parents=True)
        callback['created'](SimpleNamespace(),dict(kind='doublet'))
        if failure == 'original_worker':
            write(output/'failure.json',dict(error='original numerical gate failed'))
            raise FloatingPointError('original numerical gate failed')
        result = dict(complete=True,passed=True,original_gates=True)
        write(output/'result.json',result)
        if failure == 'post_run_qualification': qualification['passed'] = False
        else: qualification['changed_after_launch'] = 'still passing but a different report'
        write(path,qualification)
        return result
    original.worker = run
    with pytest.raises((FloatingPointError,RuntimeError,ValueError)):
        worker.run_worker(root,'doublet_test',path,1)
    output = root/'cases/doublet_test'
    assert worker.read(output/'backend.json')['state'] == 'failed'
    assert worker.read(output/'backend.json')['passed'] is False
    assert worker.read(output/'backend_failure.json')['source_transition_failed'] is True
    assert setup.make_case is saved_factory
    if failure == 'original_worker':
        assert worker.read(output/'failure.json')['error'] == 'original numerical gate failed'
        assert not (output/'result.json').exists()
    else:
        assert worker.read(output/'result.json') == dict(
            complete=True,passed=True,original_gates=True)

