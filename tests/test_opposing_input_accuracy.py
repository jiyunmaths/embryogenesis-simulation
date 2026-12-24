"""Scope, reference immutability and numerical-setting tests for the correction."""
import copy
from pathlib import Path
import numpy as np
import pytest
from embryo.network_formation import read
from embryo.opposing_input_control import PROTOCOL as ORIGINAL, plan, solve_job
from embryo.opposing_input_accuracy import PROTOCOL, correction_tasks, solver_configuration, compose_references
from test_graph_daughter_exchange import source


def test_only_four_original_log_failures_are_eligible():
    cfg=read(ORIGINAL);correction=read(PROTOCOL)
    failed=dict(complete=True,numerical_checks_passed=False,failed_checks=[dict(name=k+':positive-log') for k in correction['solver_overrides']])
    tasks=correction_tasks(cfg,failed)
    assert len(tasks)==4 and {t['key'] for t in tasks}==set(correction['solver_overrides'])
    assert all(t['variant']=='BDF_original' and t['arm'].endswith('opposing') for t in tasks)
    for mutation in ['extra','missing','different']:
        bad=copy.deepcopy(failed)
        if mutation=='extra':bad['failed_checks'].append(dict(name='new:budget'))
        if mutation=='missing':bad['failed_checks'].pop()
        if mutation=='different':bad['failed_checks'][0]['name']='native-plus-BDF_original:positive-log'
        with pytest.raises(ValueError):correction_tasks(cfg,bad)


def test_absolute_tolerance_is_the_only_configuration_change():
    cfg=read(ORIGINAL);before=copy.deepcopy(cfg);new=solver_configuration(cfg,1e-15)
    assert cfg==before and new['variants']['BDF_original']==dict(method='BDF',rtol=1e-10,atol=1e-15)
    new['variants']['BDF_original']['atol']=1e-12
    assert new==cfg
    for atol in [1e-12,1e-14,1e-16]:
        with pytest.raises(ValueError):solver_configuration(cfg,atol)


def test_reference_composition_links_only_reused_cases_without_replacing_files(tmp_path):
    parent=tmp_path/'parent';root=tmp_path/'new'
    for p in [parent,root]:(p/'cases').mkdir(parents=True)
    tasks=[dict(key='keep'),dict(key='replace')]
    for key in ['keep','replace']:
        for suffix in ['.json','.npz']:(parent/'cases'/(key+suffix)).write_bytes(b'immutable parent')
    for suffix in ['.json','.npz']:(root/'cases'/('replace'+suffix)).write_bytes(b'fresh correction')
    refs=compose_references(parent,root,tasks,{'replace'})
    assert len(refs)==2
    for suffix in ['.json','.npz']:
        assert (root/'cases'/('keep'+suffix)).is_symlink()
        assert not (root/'cases'/('replace'+suffix)).is_symlink()
        assert (parent/'cases'/('replace'+suffix)).read_bytes()==b'immutable parent'
    with pytest.raises(ValueError):compose_references(parent,root,tasks,{'replace'})


def test_corrected_bdf_short_path_uses_unchanged_input_and_state(tmp_path):
    cfg=solver_configuration(read(ORIGINAL),1e-15);cfg.update(cells=8,parent_families=4,duration=190.02,samples=5,max_step=.005)
    parent=tmp_path/'source';output=tmp_path/'new'
    for p in [parent,output]:(p/'cases').mkdir(parents=True)
    cfg['source_root']=str(parent)
    task=next(t for t in plan(cfg) if t['arm']=='bounded_opposing' and t['sign']=='plus' and t['variant']=='BDF_original')
    s=source(cfg);np.savez_compressed(parent/'cases'/f"{task['parent']}.npz",**s)
    record=solve_job(task,cfg,output)
    with np.load(output/'cases'/f"{task['key']}.npz") as d:
        assert np.array_equal(d['initial'],s['state'][-1]) and d['times'][[0,-1]].tolist()==[190.,190.02]
        assert np.array_equal(d['state'][0],d['initial']) and np.array_equal(d['state'][-1],d['internal_state'][-1])
        assert set(d['forced_sites'])=={1,2} and min(d['forced_u'])==0.
        assert np.isfinite(d['state']).all() and record['success']
