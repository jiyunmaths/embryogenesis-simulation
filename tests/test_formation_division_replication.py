"""Independent-background scope, explicit schedules and inherited state updates."""
import importlib.util
import inspect
import os
from pathlib import Path

import numpy as np
import pytest

from embryo.formation_division_assays import select_mothers
from embryo.formation_division_gpu import FormationDivisionGpu
from embryo.formation_schedule_gpu import ScheduledFormationGpu, validate_schedule
from embryo.post_pattern_gpu import PostPatternGpu

REPO = Path(__file__).resolve().parents[1]
HERE = REPO/'archive/study-runs/2026-11-03-formation-division-1202'
OLD = HERE.with_name('2026-11-03-formation-division')
spec = importlib.util.spec_from_file_location('formation_replication_tests', HERE/'run.py')
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)


def test_schedule_preserves_numerical_updates_and_complete_checkpoint_schema():
    for name in ('step', 'refresh', 'divide', '_complete_division'):
        assert getattr(ScheduledFormationGpu, name) is getattr(PostPatternGpu, name)
    for name in ('checkpoint', 'restore'):
        expected = inspect.getsource(getattr(FormationDivisionGpu, name)).replace(
            'formation_division_spec', 'formation_schedule_spec')
        assert inspect.getsource(getattr(ScheduledFormationGpu, name)) == expected
    for name in ('audit.py', 'reference.py', 'worker.py'):
        assert (HERE/name).read_bytes() == (OLD/name).read_bytes()


@pytest.mark.parametrize('selected,origin,due', [
    (['00000', '00001'], 16.2, (17.55, 18.6)),
    (['00000', '00000'], 16.2, (17.55, 18.6)),
    (['00000', '00010'], 16.2, (18.6, 17.55)),
    (['00000', '00010'], 16.2, (16.2, 18.6)),
    (['00000', '00010'], 16.2, (np.nan, 18.6)),
    (['00000', '00010'], np.inf, (17.55, 18.6)),
])
def test_invalid_schedule_is_rejected_before_restore(selected, origin, due):
    with pytest.raises(ValueError):
        ScheduledFormationGpu.from_fresh('not-a-checkpoint', 'division', selected,
                                        origin=origin, due=due)


def test_inventory_reuses_history1202_without_changing_physics_or_solver_gates():
    jobs, refs = C.inventory()
    parent = C.R.read(C.SOURCE/'protocol.json')
    assert len(jobs) == 4 and len(refs) == 16
    assert C.HISTORY == 1202 and C.ORIGIN == 16.2 and C.END == 24.
    np.testing.assert_allclose(np.array(C.DUE)-C.EXPERIMENT['baseline_primary_onset'],
                               [-.75, .30], rtol=0, atol=1e-14)
    assert C.DUE == (17.55, 18.6)
    for job in jobs:
        old = next(j for j in parent['jobs'] if j['clock'] == job['clock'])
        assert job['history'] == 1202 and job['mechanical_config']['seed'] == 1202
        assert job['mechanical_config'] == dict(old['mechanical_config'], max_cells=34)
        assert job['event_count'] == (33 if job['branch'] == 'division' else 31)
        assert job['observation_count'] == 161
    assert {(r['method'], r['rtol'], r['atol'], r['max_step']) for r in refs} == {
        (m, t, t/100, .0046875) for m in ('Radau', 'BDF') for t in (1e-12, 1e-13)}


def test_unresolved_entry_selection_and_failed_source_cellwise_gate_stay_explicit():
    histories = {c: C.R.read(C.SOURCE/f'h1202_material_{c}/history.json')
                 for c in ('fine', 'refined')}
    assert select_mothers(histories) == [dict(address='00000', source_label=0),
                                       dict(address='00010', source_label=0)]
    audit = C.R.read(C.SOURCE/'review.json')
    assert audit['aggregate_accepted'] and not audit['cell_specific_claims_qualified']
    validate_schedule(['00000', '00010'], C.ORIGIN, C.DUE)


def test_other_backend_checkpoint_is_rejected(tmp_path):
    path = tmp_path/'old.npz'
    np.savez(path, numerical_backend=FormationDivisionGpu.numerical_backend)
    with pytest.raises(ValueError, match='checkpoint required'):
        ScheduledFormationGpu.restore(path)


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit GPU opt-in')
def test_parameterized_adapter_matches_accepted_adapter_and_roundtrips(tmp_path):
    import gc
    import torch
    from embryo.fresh_regulatory_assays import exact_state
    source = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/'
                  'formation-during-division/sources/fine/final.npz')
    selected = ['00000', '00010']
    a = FormationDivisionGpu.from_fresh(source, 'division', selected)
    b = ScheduledFormationGpu.from_fresh(source, 'division', selected,
                                       origin=16.2, due=(16.8, 17.85))
    exact_state(a, b, full_native=True)
    for _ in range(8):
        a.step(); b.step(); exact_state(a, b)
    saved = dict(b.post_spec)
    path = tmp_path/'scheduled.npz'
    b.checkpoint(path)
    del a, b
    gc.collect(); torch.cuda.empty_cache()
    c = ScheduledFormationGpu.restore(path)
    assert c.post_spec == saved
    assert c.post_spec['division_due'] == dict(zip(selected, (16.8, 17.85)))
    c.validate_capabilities()
    del c
    gc.collect(); torch.cuda.empty_cache()
