import numpy as np
import pytest

from embryo.kinetics import Kinetics
from embryo.frozen_assays import Context, fold_between, integrate
from embryo.fresh_clamped_neighbors import local_system
from embryo.fresh_crossed_context import equilibria as old_equilibria


def test_zero_parameters_reproduce_original_context_and_roots():
    state=np.array([[.03,1.2,.4],[.3,1.1,.8]])
    delta=np.array([[-2.,1.,1.],[1.,-1.,0.],[1.,0.,-1.]])
    ctx=Context(2.,.02*1.6,.55*1.9)
    f,j=local_system(state,delta,0,2.,.02,.55)
    y=np.array([.2,.4])
    assert np.allclose(ctx.rhs(y,Kinetics(),1),f(0,y),rtol=1e-14,atol=1e-14)
    assert np.allclose(ctx.jacobian(y,Kinetics(),1),j(0,y))
    new=ctx.equilibria(Kinetics(),1)
    old=old_equilibria(state,delta,0,2.,.02,.55)['roots']
    assert np.allclose([r['state'] for r in new],[r['state'] for r in old])


@pytest.mark.parametrize('rho,kappa',[(0,0),(.001,0),(.01,.1)])
def test_jacobian_and_elimination_match_original_rational_system(rho,kappa):
    ctx=Context(1.64,.0287,.844); kinetics=Kinetics(rho,kappa)
    y=np.array([.3,.4]); eps=1e-6
    fd=np.column_stack([(ctx.rhs(y+eps*e,kinetics,.3)-ctx.rhs(y-eps*e,kinetics,.3))/(2*eps) for e in np.eye(2)])
    assert np.allclose(ctx.jacobian(y,kinetics,.3),fd,rtol=1e-8,atol=1e-9)
    for s in [0,1e-8,.01,1]:
        for r in ctx.equilibria(kinetics,s):
            assert max(abs(ctx.rhs(r['state'],kinetics,s)))<1e-9


def test_positive_basal_production_has_finite_fold_and_single_isolated_state():
    ctx=Context(1.64,.0287,.844); kin=Kinetics(rho=.001)
    assert len(ctx.equilibria(kin,.001))==1
    assert len(ctx.equilibria(kin,1))==3
    fold=fold_between(ctx,kin,.001,1)
    assert fold['root_counts_below_above']==[1,3]
    assert min(abs(np.array(fold['eigenvalues_real'])))<1e-8
    assert np.allclose(ctx.equilibria(kin,0)[0]['state'],[1.001,1.001**2])
    assert len(ctx.equilibria(Kinetics(),1e-8))==3


def test_network_transport_preserves_species_amounts():
    volumes=np.array([1.,2.,3.]); conductance=np.array([[0,1,2],[1,0,3],[2,3,0.]])
    delta=(conductance-np.diag(conductance.sum(axis=1)))/volumes[:,None]
    state=np.array([[.1,.6,1.4],[.2,.4,1.8]])
    kin=Kinetics(.01,.1)
    transport=kin.network_rhs(state,delta)-kin.reaction(state)
    assert np.allclose(transport@volumes,0,atol=1e-14)


def test_wait_and_ramp_have_distinct_paths_and_correct_clock():
    ctx=Context(1.64,.0287,.844); kin=Kinetics()
    initial=ctx.equilibria(kin,1)[0]['state']
    hold=dict(duration=10.,scale_start=1.,scale_end=1.,samples=21)
    post=dict(duration=20.,scale_start=.01,scale_end=.01,samples=21)
    t,y=integrate(ctx,kin,initial,[hold,post],'Radau')
    assert t[0]==0 and t[-1]==30 and np.all(np.diff(t)>0)
    assert np.allclose(y[20],initial,rtol=1e-8)
    _,ramp=integrate(ctx,kin,initial,[dict(hold,scale_end=.01),post],'DOP853')
    assert np.max(abs(np.log(y/ramp)))>.01


def test_invalid_coefficients_rejected():
    with pytest.raises(ValueError): Kinetics(rho=-.1)
    with pytest.raises(ValueError): Kinetics(kappa=float('nan'))


def _local_registration(tmp_path):
    """Synthetic publication metadata; no dynamics or biological scoring."""
    import json
    from pathlib import Path
    from embryo.frozen_assays import digest, prepare_local_circuit
    config = json.loads((Path(__file__).resolve().parents[1]/'docs/published_circuit_config.json').read_text())
    parameters = dict(config['parameters'], Fp=config['signal'])
    parameters['vi'] = parameters.pop('vin'); parameters['kdf'] = parameters.pop('kdfr')
    ode = tmp_path/'author.ode'
    ode.write_text('param '+', '.join(f'{key}={value}' for key,value in parameters.items())+
                   '\nini G=0, N=0, FR=2.8, ERK=.25\n')
    paper = tmp_path/'paper.pdf'; paper.write_bytes(b'synthetic provenance fixture')
    config.update(source_ode=str(ode), source_paper=str(paper), source_ode_sha256=digest(ode),
                  source_paper_sha256=digest(paper), sources=[str(ode)])
    path = tmp_path/'config.json'; path.write_text(json.dumps(config))
    output = tmp_path/'prepared'
    prepare_local_circuit(path, output)
    return path, ode, output


def test_local_prepare_checks_existing_output_before_loading_configuration(tmp_path):
    from embryo.frozen_assays import prepare_local_circuit
    with pytest.raises(FileExistsError): prepare_local_circuit(tmp_path/'absent', tmp_path)


def test_local_registration_pins_coefficients_sources_and_author_start(tmp_path):
    import json
    from embryo.frozen_assays import prepare_local_circuit
    config_path, ode, output = _local_registration(tmp_path)
    protocol = json.loads((output/'protocol.json').read_text())
    assert protocol['independent_histories'] == 0
    assert all(protocol['source_validation'].values())
    config = json.loads(config_path.read_text()); config['parameters']['Ka'] *= 2
    config_path.write_text(json.dumps(config))
    with pytest.raises(ValueError, match='coefficients'):
        prepare_local_circuit(config_path, tmp_path/'changed-parameters')
    assert not (tmp_path/'changed-parameters').exists()
    config['parameters']['Ka'] /= 2; config['starts']['author_zero_genes'][0] = .01
    config_path.write_text(json.dumps(config))
    with pytest.raises(ValueError, match='Author initial'):
        prepare_local_circuit(config_path, tmp_path/'changed-start')


def test_local_run_rejects_mutated_inputs_before_any_solver_call(tmp_path, monkeypatch):
    from embryo import frozen_assays as module
    _, ode, output = _local_registration(tmp_path)
    ode.write_text(ode.read_text()+'\n# changed source')
    monkeypatch.setattr(module, 'solve_ivp', lambda *a,**k: pytest.fail('Must not integrate'))
    with pytest.raises(ValueError, match='Changed pinned input'): module.run_local_circuit(output)
    assert not (output/'summary.json').exists()


def test_local_run_rejects_mutated_protocol_and_nonprepared_state(tmp_path, monkeypatch):
    import json
    from embryo import frozen_assays as module
    _, _, output = _local_registration(tmp_path)
    status = json.loads((output/'status.json').read_text()); status['state'] = 'completed_pending_review'
    (output/'status.json').write_text(json.dumps(status))
    monkeypatch.setattr(module, 'solve_ivp', lambda *a,**k: pytest.fail('Must not integrate'))
    with pytest.raises(ValueError, match='unchanged prepared'): module.run_local_circuit(output)


def test_local_endpoint_and_root_stationarity_gates_remain_separate():
    from embryo.frozen_assays import _local_diagnostics
    class LinearFixture:
        upper_bounds = np.full(4, 2.)
        @staticmethod
        def rhs(y): return np.array([1.+1e-9, 1., 1., 1.])-y
        @staticmethod
        def jacobian(y): return -np.eye(4)
    limits = dict(relative_floor=1e-12, endpoint_absolute_rhs=1e-8, endpoint_relative_rhs=1e-8,
                  root_absolute_rhs=1e-10, root_relative_rhs=1e-10, physical_box=1e-12)
    assert _local_diagnostics(LinearFixture(), np.ones(4), dict(limits=limits))['stationary']
    assert not _local_diagnostics(LinearFixture(), np.ones(4), dict(limits=limits), True)['stationary']


def _pair_registration(tmp_path):
    """Literal two-cell parameter schema, with separate kdf and kdfr rates."""
    import json
    from pathlib import Path
    from embryo.frozen_assays import digest, prepare_local_circuit
    config = json.loads((Path(__file__).resolve().parents[1]/'docs/endogenous_pair_config.json').read_text())
    parameters = dict(config['parameters'], gamma=.03)
    parameters['vi'] = parameters.pop('vin')
    ligand = dict(config['ligand_parameters'])
    ligand['vsf0'] = ligand.pop('basal')
    parameters.update(ligand)
    ode = tmp_path/'pair.ode'
    ode.write_text('par '+', '.join(f'{key}={value}' for key,value in parameters.items())+
        '\nini G1=0, N1=0, FR1=2.8, ERK1=.25, G2=0, N2=0, FR2=2.8, ERK2=.25, Fp1=.066, Fp2=.066\n')
    paper = tmp_path/'paper.pdf'; paper.write_bytes(b'synthetic pair provenance fixture')
    config.update(source_ode=str(ode), source_paper=str(paper), source_ode_sha256=digest(ode),
                  source_paper_sha256=digest(paper), sources=[str(ode)])
    path = tmp_path/'config.json'; path.write_text(json.dumps(config))
    output = tmp_path/'prepared'
    prepare_local_circuit(path, output)
    return path, ode, output


def test_pair_registration_distinguishes_ligand_and_receptor_loss_and_pins_budget(tmp_path):
    import json
    from embryo.frozen_assays import prepare_local_circuit, make_local_model
    path, _, output = _pair_registration(tmp_path)
    protocol = json.loads((output/'protocol.json').read_text())
    assert all(protocol['source_validation'].values())
    config = json.loads(path.read_text())
    model = make_local_model(config, 'published', 'author_zero_genes')
    assert model.parameters['kdfr'] == 1
    assert model.ligand_parameters['kdf'] == .0825
    assert model.upper_bounds.shape == (9,)
    config['ligand_parameters']['kdf'] = 1
    path.write_text(json.dumps(config))
    with pytest.raises(ValueError, match='coefficients'):
        prepare_local_circuit(path, tmp_path/'changed-ligand')


@pytest.mark.parametrize('change', ['bias', 'perturbation', 'budget', 'clock'])
def test_pair_registration_rejects_changes_to_matched_controls(tmp_path, change):
    import json
    from embryo.frozen_assays import prepare_local_circuit
    path, _, _ = _pair_registration(tmp_path)
    config = json.loads(path.read_text())
    if change == 'bias': config['condition_parameters']['gamma_minus']['gamma'] = .03
    if change == 'perturbation': config['starts']['receptor_minus'][2] += 1e-8
    if change == 'budget': config['budget']['root_calls'] += 1
    if change == 'clock': config['late_window'] = config['duration']+1
    path.write_text(json.dumps(config))
    with pytest.raises(ValueError): prepare_local_circuit(path, tmp_path/'changed')
    assert not (tmp_path/'changed').exists()


def test_pair_diagnostics_use_only_physical_jacobian_and_keep_modes_separate(tmp_path):
    import json
    from embryo.frozen_assays import make_local_model, _local_diagnostics
    path, _, _ = _pair_registration(tmp_path)
    config = json.loads(path.read_text())
    model = make_local_model(config, 'published', 'author_zero_genes')
    y = np.r_[np.array([1., 1., 2., .25]), np.array([1., 1., 2., .25]), .066]
    result = _local_diagnostics(model, y, config, True)
    assert len(result['eigenvalues_real']) == 9
    assert np.asarray(result['jacobian']).shape == (9, 9)
    assert result['jacobian_error'] < 1e-8
    assert result['uniform_modes']['eligible']
    assert result['uniform_modes']['block_error'] < 1e-7
    assert result['uniform_modes']['stationarity_required_separately']
    assert not result['stationary']


def test_pair_workflow_integrates_budgets_but_roots_only_physical_states(tmp_path, monkeypatch):
    import json
    from types import SimpleNamespace
    from embryo import frozen_assays as module
    _, _, output = _pair_registration(tmp_path)
    calls = dict(integrations=0, roots=0)
    def synthetic_solver(fun, interval, initial, jac, **kwargs):
        # This workflow fixture never evolves scientific states.
        initial = np.asarray(initial)
        assert initial.shape == fun(0., initial).shape == (11,)
        assert jac(0., initial).shape == (11, 11)
        calls['integrations'] += 1
        return SimpleNamespace(success=True, message='synthetic workflow only',
            sol=lambda times: np.repeat(initial[:, None], len(times), axis=1),
            t=np.array(interval), y=np.repeat(initial[:, None], 2, axis=1),
            nfev=0, njev=0, nlu=0)
    def synthetic_root(fun, initial, jac, **kwargs):
        assert initial.shape == fun(initial).shape == (9,)
        assert jac(initial).shape == (9, 9)
        calls['roots'] += 1
        return SimpleNamespace(x=initial.copy(), success=False,
                               message='synthetic workflow only', nfev=0)
    monkeypatch.setattr(module, 'solve_ivp', synthetic_solver)
    monkeypatch.setattr(module, 'root', synthetic_root)
    module.run_local_circuit(output)
    assert calls == dict(integrations=40, roots=40)
    result = json.loads((output/'summary.json').read_text())
    assert result['integrations'] == result['root_calls'] == 40
    assert not result['numerical_checks_passed']
    with np.load(output/'paths.npz') as arrays:
        for record in result['cases']:
            assert arrays[record['key']+'__sampled_states'].shape == (401, 9)
            assert arrays[record['key']+'__sampled_budgets'].shape == (401, 2)
            assert arrays[record['key']+'__internal_states'].shape == (2, 9)
            assert arrays[record['key']+'__internal_budgets'].shape == (2, 2)


def _restart_registration(tmp_path):
    """Accepted synthetic parent with distinct raw endpoints for every variant.

    No ODE or root is evaluated here. The forged scientific acceptance fields
    serve only to exercise input/provenance and workflow validation.
    """
    import json
    from embryo import frozen_assays as module
    config_path, _, parent = _pair_registration(tmp_path)
    original = json.loads(config_path.read_text())
    arrays = {'times': np.linspace(0., original['duration'], original['samples'])}
    cases = []
    for arm in original['arms']:
        for start in ('gamma_plus', 'gamma_minus'):
            model = module.make_local_model(original, arm, start)
            for index, variant in enumerate(original['variants']):
                state = np.array([.2, 1., 2., .2, .8, .3, 3., .4, .066])
                state[0] += index*.001
                if start == 'gamma_minus':
                    state = state[[4, 5, 6, 7, 0, 1, 2, 3, 8]]
                budgets = np.full(2, 1.+index*.01)
                key = '__'.join((arm, start, variant))
                arrays[key+'__sampled_states'] = np.repeat(state[None], original['samples'], axis=0)
                arrays[key+'__sampled_budgets'] = np.repeat(budgets[None], original['samples'], axis=0)
                arrays[key+'__internal_states'] = np.repeat(state[None], 2, axis=0)
                arrays[key+'__internal_budgets'] = np.repeat(budgets[None], 2, axis=0)
                cases.append(dict(key=key, arm=arm, start=start, variant=variant,
                    endpoint=dict(state=state.tolist(), rhs=model.rhs(state).tolist()),
                    root=dict(state=(state*.5).tolist())))
    np.savez_compressed(parent/'paths.npz', **arrays)
    module.write(parent/'summary.json', dict(cases=cases, numerical_checks_passed=True,
        protocol_sha256=module.digest(parent/'protocol.json'), paths_sha256=module.digest(parent/'paths.npz')))
    module.write(parent/'independent_review.json', dict(passed=True, failures=[],
        numerical_checks_passed_independent=True, protocol_sha256=module.digest(parent/'protocol.json'),
        summary_sha256=module.digest(parent/'summary.json'), paths_sha256=module.digest(parent/'paths.npz')))
    module.write(parent/'status.json', dict(state='completed', independent_review_passed=True,
        protocol_sha256=module.digest(parent/'protocol.json'), summary_sha256=module.digest(parent/'summary.json'),
        independent_review_sha256=module.digest(parent/'independent_review.json')))
    config = dict(original, kind='local_circuit_restart', parent=str(parent),
        parent_sha256={name: module.digest(parent/name) for name in
            ('protocol.json', 'summary.json', 'paths.npz', 'status.json', 'independent_review.json')},
        conditions={}, mirror_pairs=[['plus_maintain', 'minus_maintain'], ['plus_withdraw', 'minus_withdraw']],
        budget=dict(integrations=32, root_calls=32, parameter_fits=0, experimental_datasets=0, new_histories=0))
    for name in ('starts', 'condition_parameters', 'symmetry_reference', 'perturbation_epsilon'):
        config.pop(name)
    for orientation, gamma in (('plus', .03), ('minus', -.03)):
        for intervention in ('maintain', 'withdraw'):
            config['conditions'][orientation+'_'+intervention] = dict(parent_start='gamma_'+orientation,
                gamma=gamma if intervention == 'maintain' else 0., intervention=intervention)
    path = tmp_path/'restart-config.json'; module.write(path, config)
    output = tmp_path/'restart'
    module.prepare_local_restart(path, output)
    return path, parent, output


def test_restart_uses_own_raw_variant_endpoint_and_preserves_cumulative_budget(tmp_path):
    import json
    from embryo import frozen_assays as module
    _, parent, output = _restart_registration(tmp_path)
    protocol = json.loads((output/'protocol.json').read_text())
    assert len(protocol['restart_initials']) == 32
    old = json.loads((parent/'summary.json').read_text())
    records = {row['key']: row for row in old['cases']}
    for key, initial in protocol['restart_initials'].items():
        arm, condition, variant = key.split('__')
        source = records[initial['parent_key']]
        assert initial['physical'] == source['endpoint']['state']
        assert initial['physical'] != source['root']['state']
        assert initial['parent_key'].endswith('__'+variant)
        assert np.all(np.asarray(initial['budgets']) >= 1.)
        assert initial['derivative_continuity_passed']
        model = module.make_local_model(protocol['config'], arm, condition)
        assert model.initial_ligand == .066
        assert model.budget_error(initial['physical'][-1], *initial['budgets']) < 1e-12
        jump = np.asarray(initial['intervention_derivative_change'])
        if condition.endswith('maintain'):
            assert np.array_equal(jump, np.zeros(11))
        else:
            assert np.count_nonzero(jump) == 2
            assert np.count_nonzero(jump[[3, 7]]) == 2


@pytest.mark.parametrize('change', ['parent_bytes', 'model', 'variants', 'bias', 'budget'])
def test_restart_rejects_corruption_or_changes_before_creating_output(tmp_path, change):
    import json
    from embryo import frozen_assays as module
    path, parent, _ = _restart_registration(tmp_path)
    config = json.loads(path.read_text())
    if change == 'parent_bytes':
        with (parent/'paths.npz').open('ab') as stream:
            stream.write(b'changed')
    elif change == 'model': config['parameters']['Ka'] *= 2
    elif change == 'variants': config['variants']['BDF_original']['rtol'] *= 2
    elif change == 'bias': config['conditions']['plus_withdraw']['gamma'] = .01
    elif change == 'budget': config['budget']['root_calls'] += 1
    module.write(path, config)
    output = tmp_path/'changed-restart'
    with pytest.raises(ValueError): module.prepare_local_restart(path, output)
    assert not output.exists()


def test_restart_runner_carries_all_coordinates_and_never_restarts_from_root(tmp_path, monkeypatch):
    import json
    from types import SimpleNamespace
    from embryo import frozen_assays as module
    _, _, output = _restart_registration(tmp_path)
    protocol = json.loads((output/'protocol.json').read_text())
    pending = list(protocol['restart_initials'].values())
    calls = dict(integrations=0, roots=0)
    def synthetic_solver(fun, interval, initial, jac, **kwargs):
        expected = pending[calls['integrations']]
        assert np.array_equal(initial, np.r_[expected['physical'], expected['budgets']])
        assert initial.shape == fun(0., initial).shape == (11,)
        assert jac(0., initial).shape == (11, 11)
        calls['integrations'] += 1
        return SimpleNamespace(success=True, message='synthetic restart workflow only',
            sol=lambda times: np.repeat(initial[:, None], len(times), axis=1),
            t=np.array(interval), y=np.repeat(initial[:, None], 2, axis=1),
            nfev=0, njev=0, nlu=0)
    def synthetic_root(fun, initial, jac, **kwargs):
        expected = pending[calls['roots']]
        assert np.array_equal(initial, expected['physical'])
        assert initial.shape == fun(initial).shape == (9,)
        assert jac(initial).shape == (9, 9)
        calls['roots'] += 1
        return SimpleNamespace(x=initial.copy(), success=False,
            message='synthetic restart workflow only', nfev=0)
    monkeypatch.setattr(module, 'solve_ivp', synthetic_solver)
    monkeypatch.setattr(module, 'root', synthetic_root)
    module.run_local_restart(output)
    assert calls == dict(integrations=32, roots=32)
    result = json.loads((output/'summary.json').read_text())
    assert result['integrations'] == result['root_calls'] == 32
    assert not result['numerical_checks_passed']
    with np.load(output/'paths.npz') as arrays:
        for record in result['cases']:
            key = record['key']; expected = protocol['restart_initials'][key]
            assert np.array_equal(arrays[key+'__sampled_states'][0], expected['physical'])
            assert np.array_equal(arrays[key+'__sampled_budgets'][0], expected['budgets'])
            assert record['initial_budgets'] == expected['budgets']
    with pytest.raises(ValueError, match='unchanged prepared'):
        module.run_local_restart(output)


def test_retention_requires_both_starting_genes_and_preserves_orientation(tmp_path):
    import json
    from embryo import frozen_assays as module
    path, _, _ = _restart_registration(tmp_path)
    config = json.loads(path.read_text())
    model = module.make_local_model(config, 'published', 'plus_withdraw')
    y = np.array([[.2, 1., 2., .2, .8, .3, 3., .4, .066]])
    split = np.repeat(y, 3, axis=0)
    times = np.array([0., 80., 100.])
    retained = module._restart_descriptors(model, split, times, config)
    assert retained['starting_split_eligible'] and retained['late_retained_split']
    assert retained['final_G_retention_ratio'] == retained['final_N_retention_ratio'] == 1.
    split[1:] = split[1:, [4, 5, 6, 7, 0, 1, 2, 3, 8]]
    swapped = module._restart_descriptors(model, split, times, config)
    assert swapped['late_opposing_gene_contrast'] and not swapped['late_retained_split']
    split[:] = y
    split[0, [0, 1]] = split[0, [4, 5]]
    ineligible = module._restart_descriptors(model, split, times, config)
    assert not ineligible['starting_split_eligible'] and not ineligible['late_retained_split']
    assert ineligible['final_G_retention_ratio'] is None
    assert ineligible['final_N_retention_ratio'] is None


def _autoactivation_registration(tmp_path, prepare=True, parent_split=True):
    """Synthetic accepted withdrawal parent; no ODE/root evaluations occur."""
    import json
    from embryo import frozen_assays as module
    _, _, parent = _restart_registration(tmp_path)
    original = json.loads((parent/'protocol.json').read_text())['config']
    arrays = {'times': np.linspace(0., original['duration'], original['samples'])}
    cases = []
    for arm in original['arms']:
        for start in original['conditions']:
            model = module.make_local_model(original, arm, start)
            for index, variant in enumerate(original['variants']):
                state = np.array([.2+index*.001, 1., 2., .2, .8, .3, 3., .4, .066])
                if not parent_split:
                    state[4:6] = state[:2]
                if start.startswith('minus'):
                    state = state[[4, 5, 6, 7, 0, 1, 2, 3, 8]]
                budgets = np.full(2, 2.+index*.01)
                key = '__'.join((arm, start, variant))
                arrays[key+'__sampled_states'] = np.repeat(state[None], original['samples'], axis=0)
                arrays[key+'__sampled_budgets'] = np.repeat(budgets[None], original['samples'], axis=0)
                arrays[key+'__internal_states'] = np.repeat(state[None], 2, axis=0)
                arrays[key+'__internal_budgets'] = np.repeat(budgets[None], 2, axis=0)
                cases.append(dict(key=key, arm=arm, start=start, variant=variant,
                    endpoint=dict(state=state.tolist(), rhs=model.rhs(state).tolist()),
                    root=dict(state=(state*.5).tolist())))
    np.savez_compressed(parent/'paths.npz', **arrays)
    module.write(parent/'summary.json', dict(cases=cases, numerical_checks_passed=True,
        protocol_sha256=module.digest(parent/'protocol.json'), paths_sha256=module.digest(parent/'paths.npz')))
    module.write(parent/'independent_review.json', dict(passed=True, failures=[],
        numerical_checks_passed_independent=True, protocol_sha256=module.digest(parent/'protocol.json'),
        summary_sha256=module.digest(parent/'summary.json'), paths_sha256=module.digest(parent/'paths.npz')))
    module.write(parent/'status.json', dict(state='completed', independent_review_passed=True,
        protocol_sha256=module.digest(parent/'protocol.json'), summary_sha256=module.digest(parent/'summary.json'),
        independent_review_sha256=module.digest(parent/'independent_review.json')))
    config = dict(original, parent=str(parent),
        parent_sha256={name: module.digest(parent/name) for name in
            ('protocol.json', 'summary.json', 'paths.npz', 'status.json', 'independent_review.json')},
        restart_intervention='autoactivation', parent_arm='published',
        conditions={orientation: dict(parent_start=orientation+'_withdraw', gamma=0., intervention='continue')
                    for orientation in ('plus', 'minus')}, mirror_pairs=[['plus', 'minus']],
        budget=dict(integrations=16, root_calls=16, parameter_fits=0, experimental_datasets=0, new_histories=0))
    path = tmp_path/'autoactivation-config.json'; module.write(path, config)
    output = tmp_path/'autoactivation'
    if prepare:
        module.prepare_local_restart(path, output)
    return path, parent, output


def test_postformation_ablation_uses_identical_full_arm_states_and_cumulative_budgets(tmp_path):
    import json
    from embryo import frozen_assays as module
    _, parent, output = _autoactivation_registration(tmp_path)
    protocol = json.loads((output/'protocol.json').read_text())
    initial = protocol['restart_initials']
    assert len(initial) == 16
    parent_records = {record['key']: record for record in
                      json.loads((parent/'summary.json').read_text())['cases']}
    for key, record in initial.items():
        arm, condition, variant = key.split('__')
        source = parent_records[record['parent_key']]
        assert source['arm'] == 'published'
        assert source['start'] == condition+'_withdraw'
        assert source['variant'] == variant
        assert record['physical'] == source['endpoint']['state'] != source['root']['state']
        control = initial['__'.join(('published', condition, variant))]
        assert record['physical'] == control['physical']
        assert record['budgets'] == control['budgets']
        model = module.make_local_model(protocol['config'], arm, condition)
        assert model.initial_ligand == .066
        assert model.budget_error(record['physical'][-1], *record['budgets']) < 1e-12
        jump = np.asarray(record['intervention_derivative_change'])
        assert np.all(jump[[2, 3, 6, 7, 8, 9, 10]] == 0)
        if arm == 'published':
            assert np.array_equal(jump, np.zeros(11))
        else:
            assert np.count_nonzero(jump[[0, 1, 4, 5]]) == 4
            assert np.all(jump[[0, 1, 4, 5]] < 0)
            p = protocol['config']['parameters']
            expected = np.zeros(11)
            for offset in (0, 4):
                G, N = np.asarray(record['physical'])[offset:offset+2]
                expected[offset] = (-p['vsg2']*G**p['s']/(p['Kag2']**p['s']+G**p['s']) *
                    p['Kig']**p['q']/(p['Kig']**p['q']+N**p['q']))
                expected[offset+1] = (-p['vsn2']*N**p['v']/(p['Kan']**p['v']+N**p['v']) *
                    p['Kin2']**p['w']/(p['Kin2']**p['w']+G**p['w']))
            assert np.allclose(jump, expected, rtol=1e-13, atol=1e-15)


@pytest.mark.parametrize('change', ['parent_arm', 'gamma', 'condition', 'budget', 'control',
                                   'model', 'variants', 'unknown_intervention'])
def test_postformation_ablation_rejects_mismatched_sources_and_controls(tmp_path, change):
    import json
    from embryo import frozen_assays as module
    path, _, output = _autoactivation_registration(tmp_path, prepare=False)
    config = json.loads(path.read_text())
    if change == 'parent_arm': config['parent_arm'] = 'without_autoactivation'
    elif change == 'gamma': config['conditions']['plus']['gamma'] = .03
    elif change == 'condition': config['conditions']['plus']['parent_start'] = 'plus_maintain'
    elif change == 'budget': config['budget']['root_calls'] += 1
    elif change == 'control': config['arms'].pop('published')
    elif change == 'model': config['parameters']['Ka'] *= 2
    elif change == 'variants': config['variants']['BDF_original']['rtol'] *= 2
    elif change == 'unknown_intervention': config['restart_intervention'] = 'ligand'
    module.write(path, config)
    with pytest.raises(ValueError): module.prepare_local_restart(path, output)
    assert not output.exists()


def test_postformation_ablation_requires_established_contrast_before_any_runs(tmp_path, monkeypatch):
    from embryo import frozen_assays as module
    path, _, output = _autoactivation_registration(tmp_path, prepare=False, parent_split=False)
    monkeypatch.setattr(module, 'solve_ivp', lambda *a, **k: pytest.fail('Must not integrate'))
    with pytest.raises(ValueError, match='established opposing'):
        module.prepare_local_restart(path, output)
    assert not output.exists()


def test_postformation_ablation_runner_preserves_matched_preparation(tmp_path, monkeypatch):
    import json
    from types import SimpleNamespace
    from embryo import frozen_assays as module
    _, _, output = _autoactivation_registration(tmp_path)
    protocol = json.loads((output/'protocol.json').read_text())
    pending = list(protocol['restart_initials'].values())
    calls = dict(integrations=0, roots=0)
    def synthetic_solver(fun, interval, initial, jac, **kwargs):
        expected = pending[calls['integrations']]
        assert np.array_equal(initial, np.r_[expected['physical'], expected['budgets']])
        assert initial.shape == fun(0., initial).shape == (11,)
        assert jac(0., initial).shape == (11, 11)
        calls['integrations'] += 1
        return SimpleNamespace(success=True, message='synthetic postformation workflow only',
            sol=lambda times: np.repeat(initial[:, None], len(times), axis=1),
            t=np.array(interval), y=np.repeat(initial[:, None], 2, axis=1), nfev=0, njev=0, nlu=0)
    def synthetic_root(fun, initial, jac, **kwargs):
        expected = pending[calls['roots']]
        assert np.array_equal(initial, expected['physical'])
        assert initial.shape == fun(initial).shape == (9,)
        assert jac(initial).shape == (9, 9)
        calls['roots'] += 1
        return SimpleNamespace(x=initial.copy(), success=False,
            message='synthetic postformation workflow only', nfev=0)
    monkeypatch.setattr(module, 'solve_ivp', synthetic_solver)
    monkeypatch.setattr(module, 'root', synthetic_root)
    module.run_local_restart(output)
    assert calls == dict(integrations=16, roots=16)
    result = json.loads((output/'summary.json').read_text())
    assert not result['numerical_checks_passed']
    with np.load(output/'paths.npz') as arrays:
        for record in result['cases']:
            key = record['key']; expected = protocol['restart_initials'][key]
            assert np.array_equal(arrays[key+'__sampled_states'][0], expected['physical'])
            assert np.array_equal(arrays[key+'__sampled_budgets'][0], expected['budgets'])
