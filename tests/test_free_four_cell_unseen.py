import copy, json, sys
from pathlib import Path
import numpy as np
import pytest
from benchmarks import free_four_cell_unseen as U

PROTOCOL = json.loads((Path(__file__).resolve().parents[1]/'docs/free_four_cell_unseen_protocol.json').read_text())
PARENT_SOURCE = Path(PROTOCOL['parent_root'])/'source'
CLOCK_SOURCE = Path(PROTOCOL['clock_root'])/'source'


def harness():
    sys.path.insert(0, str(CLOCK_SOURCE))
    return U.load(PARENT_SOURCE/'run_free_complex_mesh_qualification_v2.py', '_unseen_frozen_harness')


def test_config_changes_only_declared_physical_fields():
    parent = json.loads((Path(PROTOCOL['parent_root'])/'protocol.json').read_text())['config']
    cfg = U.build_config(PROTOCOL)
    assert cfg['parameters']['gamma_contact'] == 1.0 and cfg['parameters']['q_reference'] == .5 and cfg['parameters']['q_init'] == .3
    for key in ('subdivisions', 'duration', 'sample_interval', 'late_window', 'maximum_steps', 'solver', 'gates',
                'mesh_policy', 'mesh_maximum_maps', 'representation_gates', 'mesh_method'):
        assert cfg[key] == parent[key]
    changed = {k for k in parent['parameters'] if cfg['parameters'][k] != parent['parameters'][k]}
    assert changed == {'gamma_contact', 'q_init', 'q_reference'}


def test_specs_use_pilot_caps():
    s = U.specs(PROTOCOL)
    assert [x['dt'] for x in s] == [.032, .016, .008, .004, .005, .0025]
    assert [x['energy_fraction'] for x in s] == [.01, .005]*3


@pytest.mark.parametrize('n', [6, 9, 12])
def test_preparation_meets_registered_initial_requirements(n):
    H = harness()
    module = H.load_model(str(PARENT_SOURCE))
    cfg = U.build_config(PROTOCOL)
    model, x, _ = U.prepare_unseen(module, cfg, dict(subdivisions=n, energy_fraction=.005))
    init = model.reference_readout(x)
    req = PROTOCOL['preparation']['required_initial_conditions']
    assert np.max(abs(model.volumes_and_gradients(x)[0]-1)) <= 1e-10
    assert model.quality(x)['minimum_triangle_quality'] >= req['minimum_triangle_quality']
    assert init['envelope_axis_ratio'] >= req['envelope_axis_ratio_minimum']
    assert init['fitted_young_angle_absolute'] >= req['initial_young_angle_error_minimum_radians']
    q = model.observation_ids['quadruple_points']
    assert np.max(np.linalg.norm(x[q]-model.initial_vertices[q], axis=1))/model.reference_length >= req['central_junction_displacement_over_L_minimum']
    assert init['reference']['q'] == pytest.approx(.5)


def test_pipeline_smoke_on_an_unregistered_mesh(tmp_path):
    """Three subdivisions, 0.25 time units: exercises prepare, exact clock, storage and readouts only."""
    cfg = U.build_config(PROTOCOL)
    cfg.update(duration=.25, late_window=[0., .25], subdivisions=[3])
    spec = dict(case_id='n3_smoke', mesh_index=0, subdivisions=3, clock_index=0, dt=.032, energy_fraction=.01)
    record = U.worker((str(tmp_path), cfg, spec, str(PARENT_SOURCE), str(CLOCK_SOURCE)))
    assert record['trajectory_complete'] and record['operational_error'] is None
    assert record['preparation']['preparation']['interface_pair'] == [2, 3]
    progress = list((tmp_path/'n3_smoke_journal').rglob('*.json'))
    assert any('physical_clock_state' in p.read_text() for p in progress)
    extra = U.corrected((str(tmp_path/'n3_smoke.npz'), dict(PROTOCOL, late_window=[0., .25], horizon=.25)))
    assert extra['complete'] and extra['nonlocal_total'] == 0 and abs(extra['exact_interval_sum_error']) <= 1e-10
    assert extra['reconstruction_energy_relative_max'] <= 1e-12


def fake(passing=True):
    cases, extra = [], {}
    for spec in U.specs(PROTOCOL):
        checks = {'raw_facet_rim_force_rms_scaled': False, 'late_rms_speed_scaled': False, 'horizon': True, 'fitted_young_angle_absolute': True}
        cases.append(dict(spec=spec, trajectory_complete=True, operational_error=None, checks=checks))
        q = {6: .3, 9: .1, 12: .05}[spec['subdivisions']]
        extra[spec['case_id']] = dict(complete=True, quadratic_max=q, remaining_max=1e-5, nonlocal_total=0,
            exact_interval_sum_error=0., reconstruction_energy_relative_max=0., reconstruction_volume_relative_max=0.)
    summary = dict(cases=cases, paired_clock_checks=[dict(subdivisions=n, passed=True) for n in (6, 9, 12)],
        mesh_checks=dict(fitted_young_angle_absolute_decreases=passing), source_checks_passed=False)
    return summary, extra


def test_replaced_gates_do_not_block_and_kept_gates_do():
    summary, extra = fake()
    d = U.judge(PROTOCOL, summary, extra)
    assert d['qualified'] and not d['original_gates_would_qualify']
    summary, extra = fake(passing=False)
    assert not U.judge(PROTOCOL, summary, extra)['qualified']
    summary, extra = fake()
    summary['cases'][0]['checks']['horizon'] = False
    assert not U.judge(PROTOCOL, summary, extra)['qualified']
    summary, extra = fake()
    extra['n12_refined']['quadratic_max'] = .2
    assert not U.judge(PROTOCOL, summary, extra)['qualified']
    summary, extra = fake()
    extra['n9_base']['remaining_max'] = 2e-4
    assert not U.judge(PROTOCOL, summary, extra)['qualified']
    summary, extra = fake()
    summary['paired_clock_checks'][1]['passed'] = False
    assert not U.judge(PROTOCOL, summary, extra)['qualified']
