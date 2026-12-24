from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np
import pytest

from embryo.common_ligand import (assess, digest, measurements, profile_labels, read, recipes,
                                  score, VARIANTS, worker)
from embryo.forced_regulation import ForcedRegulation, LigandInput, integrate
from embryo.frozen_assays import write
from embryo.regulation import RegulatoryNetwork
from embryo.regulatory_response import solve


def test_conditional_equations_match_original_and_jacobian():
    for initial, ligand in (([8., .05], 4.), ([.02, 3.], 2.), ([3., .4], 7.)):
        context = ForcedRegulation(); old = RegulatoryNetwork(np.eye(1), signal=[ligand])
        state = np.r_[initial, 5.]
        np.testing.assert_allclose(context.rhs(initial, ligand), old.rhs(state)[:2], rtol=1e-15)
        np.testing.assert_allclose(context.jacobian(initial, ligand), old.jacobian(state)[:2, :2], rtol=1e-15)
        y = np.array(initial)
        numeric = np.column_stack([(context.rhs(y+e*1e-6, ligand)-context.rhs(y-e*1e-6, ligand))/2e-6 for e in np.eye(2)])
        np.testing.assert_allclose(context.jacobian(y, ligand), numeric, rtol=2e-7, atol=1e-7)


@pytest.mark.parametrize('kind', ['pchip', 'linear'])
def test_positive_input_exact_knots_and_no_extrapolation(kind):
    times = np.linspace(0, 1, 9); values = np.array([2., 5., 1., 3., .001, 6., 4., 2., 1.])
    forcing = LigandInput(times, values, kind)
    np.testing.assert_allclose([forcing(t) for t in times], values, rtol=1e-15)
    assert min(forcing(t) for t in np.linspace(0, 1, 1000)) > 0
    for t in (-1e-16, 1+1e-14, np.nan):
        with pytest.raises(ValueError):
            forcing(t)
    with pytest.raises(ValueError):
        LigandInput([0, 1], [1, 0], kind)


@pytest.mark.parametrize('method', ['Radau', 'BDF'])
def test_known_constant_equilibrium_and_exact_same_input(method):
    reference = RegulatoryNetwork(np.eye(1)).uniform()
    forcing = LigandInput([0., 1.], [reference[2]]*2)
    times = np.linspace(0, 1, 41)
    a, _ = integrate(ForcedRegulation(), forcing, reference[:2], times, method, 1e-10, 1e-12, .025)
    b, _ = integrate(ForcedRegulation(), forcing, reference[:2], times, method, 1e-10, 1e-12, .025)
    np.testing.assert_allclose(a, np.broadcast_to(reference[:2], a.shape), atol=1e-12, rtol=0)
    np.testing.assert_array_equal(a, b)


def test_varying_input_matches_independent_time_dependent_system():
    from scipy.integrate import solve_ivp
    t = np.linspace(0, 1, 321); f = LigandInput(t, 3+t)
    y, _ = integrate(ForcedRegulation(), f, [8., .05], t[::8], 'Radau', 1e-10, 1e-12, .025)
    old = RegulatoryNetwork(np.eye(1))
    def rhs(time, state):
        old.signal = np.array([3+time])
        return old.rhs(state)
    ref = solve_ivp(rhs, [0, 1], [8., .05, 3.], method='DOP853', rtol=1e-12, atol=1e-14, t_eval=t[::8])
    np.testing.assert_allclose(y, ref.y[:2].T, rtol=2e-9, atol=1e-11)


def test_effect_score_and_intermediate_class_are_explicit():
    times = np.linspace(0, 2, 81); state = np.c_[np.exp(times), np.ones(len(times))]
    np.testing.assert_allclose(score(state, times, 1.), [2., 1.5])
    labels = profile_labels(np.array([[9., .02], [.02, 3.], [6.8, .1]]), dict(alpha=10., K=.9, tau_g=.1))
    for value in labels.values():
        np.testing.assert_array_equal(value, [1, -1, 0])


def fixture(tmp_path):
    # Reordered biological IDs ensure the worker resolves ancestry, not array position.
    v = np.array([1.2, 1.]); concentrations = np.array([[.02, 8.5], [3., .05], [4., 3.]])
    s = dict(ids=[23, 30], ancestry=[[23, -1], [30, -1]], volumes=v.tolist(),
             config=dict(alpha=10., K=.9, tau_g=.1, tau_f=.1, eta=.1, theta=.5, length_squared=.4),
             amounts=(concentrations*np.array([v, v, .1*v])).tolist(),
             conductance=[[0., .02], [.02, 0.]], secretion=(.1*v).tolist(), uptake=(.05*v).tolist())
    c = dict(duration=.2, interval=.025, dense_interval=.003125, input_strides=[1, 2], late_window=.1,
             max_step=.025, tolerances=dict(original=[1e-9, 1e-11], tighter=[1e-10, 1e-12]),
             limits=dict(solver_log=1e-5, replay_log=.001, input_refinement_log=.001,
                         interpolation_log=.001, source_clock_log=.01), effect_floor=.01, numerical_factor=5.)
    old = dict(duration=.2, interval=.025, max_step=.025, tolerances=c['tolerances'],
               pulse_fraction=.2, limits=dict(budget=1e-8))
    arrays = {}
    for variant in VARIANTS:
        method, tol = variant.split('_'); r = solve(s, 0, 1, 'crossed', 0, old, method, tol)
        arrays['times'] = r['times']; arrays[variant] = r['concentrations']; arrays[variant+'_budgets'] = r['budgets']
    np.savez_compressed(tmp_path/'source.npz', **arrays)
    write(tmp_path/'source.json', dict(target=0, donor=1, passed=True))
    write(tmp_path/'snapshot.json', s)
    job = dict(key='fixture', recipient='G_high', snapshot=str(tmp_path/'snapshot.json'),
               source_arrays=str(tmp_path/'source.npz'), source_record=str(tmp_path/'source.json'))
    p = dict(config=c, source_config=old, selected=dict(N_high=dict(mother=30), G_high=dict(mother=23)),
             initials=dict(N_high=concentrations[:2, 1].tolist(), G_high=concentrations[:2, 0].tolist()),
             parameters=dict(alpha=10., K=.9, tau_g=.1), pinned_sha256={job[k]: digest(job[k])
             for k in ('snapshot', 'source_arrays', 'source_record')})
    write(tmp_path/'protocol.json', p); (tmp_path/'cases').mkdir()
    return job, p


def test_real_spawn_dense_replay_and_numerical_gates(tmp_path):
    job, p = fixture(tmp_path)
    with ProcessPoolExecutor(1, mp_context=get_context('spawn')) as pool:
        result = pool.submit(worker, (str(tmp_path), job)).result(timeout=60)
    assert result['source_exact'] and result['passed']
    assert result['initials']['self'] == pytest.approx(p['initials']['N_high'])
    with np.load(result['file']) as z:
        saved = {k: z[k] for k in z.files}
    for name in recipes(p['config']):
        np.testing.assert_array_equal(saved['N_high__'+name], saved['self__'+name])
    # A corrupt receiver path must fail the reconstruction or numerical gate.
    saved['self__pchip_1_Radau_tighter'] *= 1.1
    assert not measurements(saved, p['parameters'], p['config'])['passed']


def test_source_mutation_is_rejected_and_failure_retained(tmp_path):
    job, _ = fixture(tmp_path)
    write(job['snapshot'], dict(corrupt=True))
    with pytest.raises(ValueError, match='Changed input'):
        worker((str(tmp_path), job))
    assert 'Changed input' in read(tmp_path/'cases/fixture_failure.json')['error']


@pytest.mark.parametrize('clock_change, accepted', [(0., True), (.02, False)])
def test_saved_assessment_separates_effect_size_from_clock_failure(tmp_path, clock_change, accepted):
    import itertools
    _, p = fixture(tmp_path)
    c = p['config']; times = np.linspace(0, .2, 9); dense = np.linspace(0, .2, 65)
    jobs = []
    for stage, branch, clock, recipient in itertools.product(
            ('mothers', 'daughters'), ('control', 'combined'), ('fine', 'refined'), ('N_high', 'G_high')):
        key = f'{stage}_{branch}_{clock}_{recipient}'
        job = dict(key=key, stage=stage, branch=branch, clock=clock, recipient=recipient); jobs.append(job)
        high = np.array([9., .02])*np.exp(clock_change if clock == 'fine' else 0.)
        arrays = dict(times=times, input_times=dense)
        for variant in VARIANTS:
            arrays['source_'+variant] = np.tile(np.r_[high, 3.], (len(dense), 1))
        for initial, value in (('N_high', high), ('G_high', [.02, 3.]), ('self', high)):
            for name in recipes(c):
                arrays[initial+'__'+name] = np.tile(value, (len(times), 1))
        file = tmp_path/'cases'/(key+'.npz'); np.savez_compressed(file, **arrays)
        write(file.with_suffix('.json'), dict(job=job, file=str(file), sha256=digest(file),
            **measurements(arrays, p['parameters'], c)))
    p['jobs'] = jobs; write(tmp_path/'protocol.json', p)
    result = assess(tmp_path, p)
    assert result['passed'] is accepted
    assert all(x['endpoint']['resolved'] for x in result['state_separations'])
    assert not any(x['endpoint']['resolved'] for x in result['input_effects'])
