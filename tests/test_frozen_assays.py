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
