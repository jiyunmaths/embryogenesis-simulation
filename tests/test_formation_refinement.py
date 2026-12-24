"""Prevent numerical correction from changing formation science or rerunning the matrix."""
import copy
from pathlib import Path
import pytest
from embryo.network_formation import read
from benchmarks.stage_response.refine_formation import numerical_configuration,selected_tasks


def fixture():
    base=read(Path('docs/random_formation_protocol.json'));repair=read(Path('docs/formation_refinement_protocol.json'))
    old=dict(complete=True,numerical_checks_passed=False,failed_checks=[dict(name='well_mixed-a0250-s11005-Radau-suffix:path')])
    return base,repair,old


def test_only_four_segments_of_one_declared_condition_are_selected():
    base,repair,old=fixture();tasks=selected_tasks(base,repair,old)
    assert len(tasks)==4 and {t['key'] for t in tasks}==set(repair['overrides'])
    assert {t['context'] for t in tasks}=={'well_mixed'} and {t['sigma'] for t in tasks}=={.025} and {t['seed'] for t in tasks}=={11005}
    assert {t['variant'] for t in tasks}=={'BDF','Radau'} and {t['stage'] for t in tasks}=={'prefix','suffix'}


def test_numerical_configuration_changes_only_tolerances_without_mutating_parent():
    base,repair,_=fixture();original=copy.deepcopy(base);new=numerical_configuration(base,repair)
    assert base==original
    for v in base['variants']:assert new['variants'][v]==dict(method=base['variants'][v]['method'],rtol=1e-13,atol=1e-16)
    new['variants']=copy.deepcopy(base['variants']);assert new==base


def test_unexpected_failure_or_condition_cannot_expand_the_correction():
    base,repair,old=fixture()
    bad=copy.deepcopy(old);bad['failed_checks'].append(dict(name='other:path'))
    with pytest.raises(ValueError):selected_tasks(base,repair,bad)
    for field,value in [('seed',11006),('sigma',.03),('context','local')]:
        bad=copy.deepcopy(repair);bad[field]=value
        with pytest.raises(ValueError):selected_tasks(base,bad,old)


def test_refinement_rejects_changed_precision_or_dropped_segment():
    base,repair,old=fixture();bad=copy.deepcopy(repair);next(iter(bad['overrides'].values()))['rtol']=1e-12
    with pytest.raises(ValueError):numerical_configuration(base,bad)
    bad=copy.deepcopy(repair);bad['overrides'].pop(next(iter(bad['overrides'])))
    with pytest.raises(ValueError):selected_tasks(base,bad,old)
