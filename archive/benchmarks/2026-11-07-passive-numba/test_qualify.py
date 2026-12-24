"""Fail-closed report checks, using tiny files rather than numerical reruns."""
import copy
import json
from pathlib import Path

import pytest
import qualify as q


def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value))


def test_missing_reports_never_publish(tmp_path,monkeypatch):
    monkeypatch.setattr(q,'HERE',tmp_path)
    with pytest.raises(q.PendingReports): q.build(tmp_path/'study')
    assert not (tmp_path/'qualification.json').exists()


def test_exclusive_atomic_publication_preserves_old_file(tmp_path):
    path=tmp_path/'qualification.json'
    q.publish_exclusive(path,dict(passed=True))
    assert q.read(path)==dict(passed=True)
    with pytest.raises(FileExistsError): q.publish_exclusive(path,dict(passed=False))
    assert q.read(path)==dict(passed=True)
    assert not list(tmp_path.glob('*.tmp'))


@pytest.fixture
def benchmark(tmp_path,monkeypatch):
    here=tmp_path/'code';here.mkdir();monkeypatch.setattr(q,'HERE',here)
    for name in ('benchmark.py','passive_numba.py'): (here/name).write_text('# executed\n')
    value=dict(executed_pinned_sha256={str(here/name):q.sha(here/name)
        for name in ('benchmark.py','passive_numba.py')},
        results=[dict(grid=grid,steps=8,spec=dict(grid=grid,kind='doublet',
        adhesion=32.,repulsion=3.,dt=.0009375),timings={mode:dict(bitwise=True,
        all_step_seconds=[.1]*8) for mode in ('reference','1','2','4')}) for grid in (120,160)])
    path=tmp_path/'benchmark.json';write(path,value)
    return path,value


def test_benchmark_accepts_exact_array_endpoints(benchmark):
    path,_=benchmark
    result=q.validate_benchmark(path)
    assert result['endpoint_array_values_exact'] is True
    assert result['intermediate_array_equality_not_recorded'] is True
    assert result['executed_source_hashes_verified'] is True


@pytest.mark.parametrize('change',['missing_grid','missing_threads','not_exact','short','nonfinite',
                                   'missing_source_pins','changed_source'])
def test_bad_benchmark_fails(benchmark,change):
    path,value=benchmark
    if change=='missing_grid': value['results'].pop()
    elif change=='missing_threads': value['results'][0]['timings'].pop('2')
    elif change=='not_exact': value['results'][0]['timings']['4']['bitwise']=False
    elif change=='short': value['results'][0]['steps']=7
    elif change=='nonfinite': value['results'][0]['timings']['4']['all_step_seconds'][0]=float('nan')
    elif change=='missing_source_pins': value.pop('executed_pinned_sha256')
    else: Path(next(iter(value['executed_pinned_sha256']))).write_text('# changed\n')
    write(path,value)
    with pytest.raises(ValueError): q.validate_benchmark(path)


def test_validation_requires_pass_count_and_current_pins(tmp_path,monkeypatch):
    monkeypatch.setattr(q,'HERE',tmp_path)
    for name in q.VALIDATED_FILES: (tmp_path/name).write_text('# source\n')
    value=dict(passed=True,tests=61,files={str(tmp_path/name):q.sha(tmp_path/name)
                                        for name in q.VALIDATED_FILES})
    path=tmp_path/'validation.json';write(path,value)
    assert q.validate_validation(path)['tests']==61
    (tmp_path/q.VALIDATED_FILES[0]).write_text('# changed\n')
    with pytest.raises(ValueError): q.validate_validation(path)


@pytest.fixture
def replay(tmp_path,monkeypatch):
    here=tmp_path/'code';here.mkdir();monkeypatch.setattr(q,'HERE',here)
    for name in ('passive_numba.py','replay.py'): (here/name).write_text('# executed\n')
    root=tmp_path/'study';key='example';case=root/'cases'/key;case.mkdir(parents=True)
    for name in ('setup.json','history.json','initial.npz','endpoint.npz'):
        (case/name).write_bytes(b'original reference artifact')
    result=dict(complete=True,passed=True,observations=41,saved_sha256={
        name:q.sha(case/name) for name in ('setup.json','history.json','initial.npz','endpoint.npz')})
    write(case/'result.json',result)
    report=dict(passed=True,bitwise_endpoint=True,exact_observations=True,
        exact_per_step_maxima=True,grid=120,threads=2,protocol_sha256='protocol',
        executed_pinned_sha256={str(here/name):q.sha(here/name)
                               for name in ('passive_numba.py','replay.py')},
        key=key,steps=1600,observations=41,source_result_sha256=q.sha(case/'result.json'),
        source_endpoint_sha256=q.sha(case/'endpoint.npz'))
    path=here/'replay-g120.json';write(path,report)
    specs={key:dict(kind='doublet',grid=120,end=3.,dt=.001875,interval=.075)}
    return path,report,root,specs


def test_replay_requires_complete_exact_current_evidence(replay):
    path,_,root,specs=replay
    assert q.validate_replay(path,120,root,'protocol',specs)['exact_per_step_extrema'] is True


@pytest.mark.parametrize('change',['not_passed','not_exact','short','protocol','source','kernel','single_cell'])
def test_bad_replay_fails(replay,change):
    path,report,root,specs=replay
    if change=='not_passed': report['passed']=False
    elif change=='not_exact': report['exact_observations']=False
    elif change=='short': report['steps']=1599
    elif change=='protocol': report['protocol_sha256']='changed'
    elif change=='source': report['source_endpoint_sha256']='0'*64
    elif change=='kernel': Path(next(iter(report['executed_pinned_sha256']))).write_text('# mutated\n')
    else: specs['example']['kind']='single'
    write(path,report)
    with pytest.raises(ValueError): q.validate_replay(path,120,root,'protocol',specs)
