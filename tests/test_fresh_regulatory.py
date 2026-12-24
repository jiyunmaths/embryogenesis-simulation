import copy
import os
from types import SimpleNamespace

import numpy as np
import pytest
import torch

from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu, lineage_draws, spatial_force, validate_host
from embryo.inheritance_gpu import validate_host as old_validate
from embryo.model import Config
from embryo.regulation import RegulatoryNetwork
from embryo.regulatory_torch import OnlineRegulatoryState, division_transfer
from embryo.regulatory_checkpoint import pack_regulation, unpack_regulation

C = dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.4531189267839659)
tensor = lambda x: torch.tensor(x, dtype=torch.float64)


def test_lineage_draws_match_across_event_orders_and_have_independent_histories():
    addresses = ['', '0', '1', '00', '01', '10', '11', '000']
    a = {k: lineage_draws(1201, k, 2., .12) for k in addresses}
    b = {k: lineage_draws(1201, k, 2., .12) for k in reversed(addresses)}
    for key in addresses:
        assert a[key][0] == b[key][0] and 1.76 <= a[key][0] <= 2.24
        np.testing.assert_array_equal(a[key][1], b[key][1])
        assert not np.array_equal(a[key][1], lineage_draws(1202, key, 2., .12)[1])
    assert len({x[0] for x in a.values()}) == len(addresses)
    with pytest.raises(ValueError):
        lineage_draws(1201, '2', 2., .12)


def test_new_count_scope_does_not_relax_historical_adapter():
    c = Config(max_cells=32, feedback=False, differentiation=False, signal_partition_noise=0.)
    host = SimpleNamespace(ids=np.arange(1), config=c, divisions={}, fate=np.zeros(1))
    validate_host(host)
    with pytest.raises(ValueError):
        old_validate(host)
    for count in (2, 3, 8, 17, 32):
        host.ids = np.arange(count); host.fate = np.zeros(count); validate_host(host)
    host.config.max_cells = 64
    with pytest.raises(ValueError):
        validate_host(host)


def test_zygote_steady_state_and_conservative_repeated_births():
    equilibrium = RegulatoryNetwork(np.eye(1)).uniform()
    r = OnlineRegulatoryState(0., [0], tensor([2.]), tensor([[0.]]), tensor(equilibrium.reshape(1, 3, 1)), C)
    rhs, _ = r.model(r.v, r.g).rhs_and_budget(r.amounts[2])
    assert float(rhs.abs().max()) < 1e-12
    next_id = 1
    for division in range(31):
        r.advance_to(r.time+.01, r.v, r.g)
        parent = r.ids[0]; children = [next_id, next_id+1]; next_id += 2
        ids = r.ids[1:]+children
        event = dict(time=r.time, parent=parent, ids_before=r.ids, ids_after=ids, children=children, actual_fraction=.43)
        T = division_transfer(event, 'cpu'); v = T@r.v
        g = .02*(torch.ones((len(ids), len(ids)), dtype=torch.float64)-torch.eye(len(ids), dtype=torch.float64))
        before = r.amounts[2].sum(-1).clone(); q = r.q.sum().clone(); u = r.u.sum().clone()
        r.divide(event, v, g)
        torch.testing.assert_close(r.amounts[2].sum(-1), before, rtol=2e-15, atol=1e-15)
        torch.testing.assert_close(r.q.sum(), q, rtol=2e-15, atol=1e-15)
        torch.testing.assert_close(r.u.sum(), u, rtol=2e-15, atol=1e-15)
        if division in (0, 2, 6, 14, 30):
            restored = unpack_regulation(pack_regulation(r), 'cpu')
            for k in (1, 2):
                assert torch.equal(r.amounts[k], restored.amounts[k])
    assert len(r.ids) == 32 and r.max_event_error < 1e-10 and r.max_birth_log < 1e-7


def test_parent_or_partial_checkpoints_are_rejected(tmp_path):
    path = tmp_path/'old.npz'; np.savez(path, numerical_backend='regulatory-feedback-checkpoint-v1')
    with pytest.raises(ValueError, match='fresh regulatory checkpoint'):
        FreshRegulatoryGpu.restore(path)


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit CUDA opt-in')
@pytest.mark.parametrize('count', [1, 2, 3, 4, 8, 17, 32])
def test_count_generic_force_against_original_cuda(count):
    from embryo.gpu_precision_control import force
    gen = torch.Generator(device='cuda').manual_seed(1201901)
    n = 12; shape = (count, n, n, n); device = 'cuda:0'
    p = torch.rand(shape, generator=gen, device=device)
    tensors = [p, torch.rand(shape, generator=gen, device=device),
        torch.rand(shape, dtype=torch.float64, generator=gen, device=device),
        torch.rand((count, 3), dtype=torch.float64, generator=gen, device=device),
        .2*torch.rand((count, 3), dtype=torch.float64, generator=gen, device=device),
        torch.ones(count, dtype=torch.float64, device=device), torch.zeros(count, dtype=torch.float64, device=device),
        torch.empty(shape, dtype=torch.float64, device=device), torch.empty_like(p),
        torch.zeros(2, dtype=torch.int32, device=device), torch.full(shape, 1e-10, dtype=torch.float64, device=device),
        torch.zeros(2, dtype=torch.int32, device=device)]
    other = [x.clone() for x in tensors]; scalars = (count, n, 1, .1, .6, .085, .35, 3., .0001)
    spatial_force(tensors, scalars); force(other, scalars)
    assert float(abs(tensors[8].double()+tensors[10]-other[8].double()-other[10]).max()) < 1e-12
    assert torch.equal(tensors[9], other[9])


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit CUDA opt-in')
def test_fresh_actual_solver_checkpoint_active_ring_and_legacy_isolation(tmp_path):
    from embryo.fresh_regulatory_assays import exact_state
    c = Config(seed=991201, grid=32, extent=1.6, dt=.000234375, max_cells=32,
               feedback=False, differentiation=False, signal_partition_noise=0.)
    a = FreshRegulatoryGpu.fresh(c, C, dict(cg=.25, ca=.35, chi=.35))
    for _ in range(3):
        a.step()
    a.divide(0, np.array([1., 2., 3.]))
    path = tmp_path/'active.npz'; a.checkpoint(path)
    b = FreshRegulatoryGpu.restore(path)
    exact_state(a, b)
    for _ in range(8):
        a.step(); b.step(); exact_state(a, b)
    with torch.inference_mode():
        b.activator *= 1.1; b.inhibitor *= .9
    for _ in range(8):
        a.step(); b.step()
        assert torch.equal(a.phi, b.phi) and torch.equal(a.polarity, b.polarity)
        assert torch.equal(a.regulatory.amounts[2], b.regulatory.amounts[2])


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit CUDA opt-in')
def test_event_callback_keeps_timers_and_regulation_across_generations(tmp_path):
    from embryo.fresh_regulatory_assays import exact_state
    c = Config(seed=991202, grid=32, extent=1.6, dt=.000234375, max_cells=32,
               feedback=False, differentiation=False, signal_partition_noise=0.)
    sim = FreshRegulatoryGpu.fresh(c, C, dict(cg=0., ca=0., chi=0.))
    # Unit-test the event callback's wiring with computed partitions. This does
    # not qualify the physical neck criterion; production uses _finish_divisions.
    for index in (0, 0, 1):
        sim.divide(index, np.array([1., 2., 3.]))
        event = sim.host.divisions[int(sim.ids[index])]
        fields = sim._cleavage(index, event)
        sim._complete_division(index, *fields)
        assert np.isfinite(sim.host.due).all() and np.all(sim.host.due > sim.time)
        assert sim.regulatory.ids == sim.ids.tolist()
        assert sim.regulatory.max_event_error < 1e-10
    assert max(map(len, sim.addresses.values())) >= 2
    path = tmp_path/'successive.npz'; sim.checkpoint(path)
    restored = FreshRegulatoryGpu.restore(path); exact_state(sim, restored, full_native=True)


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit CUDA opt-in')
def test_clock_matching_and_native_reference_workflow(tmp_path):
    import json
    from pathlib import Path
    from embryo.fresh_regulatory_assays import initial_signature, observe, save_native, reference_worker, probe
    from embryo.frozen_assays import write
    c = Config(seed=991203, grid=32, extent=1.6, dt=.000234375, max_cells=32,
               feedback=False, differentiation=False, signal_partition_noise=0.)
    a = FreshRegulatoryGpu.fresh(c, C, dict(cg=0., ca=0., chi=0.))
    other = copy.deepcopy(c); other.dt /= 2
    b = FreshRegulatoryGpu.fresh(other, C, dict(cg=0., ca=0., chi=0.))
    assert initial_signature(a) == initial_signature(b)
    assert probe(a, tmp_path/'probe.npz', dict(prefix=1e-5, cpu_phase=2e-5), initial=True)['passed']
    rows = [observe(a, C)]
    for _ in range(3):
        a.step()
    a.divide(0, np.array([1., 2., 3.]))
    fields = a._cleavage(0, a.host.divisions[0])
    a._complete_division(0, *fields)
    # This is an event-map/reference integration test, not physical abscission.
    for _ in range(3):
        a.step()
    rows.append(observe(a, C))
    config = json.loads((Path(__file__).resolve().parents[1]/'docs/fresh_regulatory_config.json').read_text())
    write(tmp_path/'protocol.json', dict(config=config))
    folder = tmp_path/'fixture'; folder.mkdir()
    write(folder/'history.json', rows); write(folder/'events.json', a.regulatory.events)
    write(folder/'mechanical-events.json', a.event_audits); save_native(folder, a)
    assert reference_worker((str(tmp_path), 'fixture', 'original'))['passed']


def sample_row(time, ids=(1, 2), addresses=('0', '1'), values=((9., .02), (.02, 3.), (3., 4.))):
    y = np.array(values); n = len(ids)
    return dict(time=time, ids=list(ids), addresses=list(addresses), volumes=[1.]*n,
        polarity=np.zeros((n, 3)).tolist(), transport_spectrum=[0., 1.], axis_ratio=1.2,
        paths={'2':dict(concentrations=[y.tolist()], amounts=[y.tolist()])},
        log_N_sd=float(np.log(y[0]).std()), profiles={'0.2/0.8':[1, -1]})


def test_pair_comparison_uses_lineage_not_array_order_and_reports_cellwise_failure():
    from embryo.fresh_regulatory_assays import compare_paths
    import json
    from pathlib import Path
    limits = json.loads((Path(__file__).resolve().parents[1]/'docs/fresh_regulatory_config.json').read_text())['limits']
    a = sample_row(0.); b = copy.deepcopy(a)
    b['ids'].reverse(); b['addresses'].reverse(); b['profiles']['0.2/0.8'].reverse()
    for key in ('amounts', 'concentrations'):
        b['paths']['2'][key] = np.array(b['paths']['2'][key])[:, :, ::-1].tolist()
    result = compare_paths([a], [b], limits)
    assert result['passed'] and result['homologous_log'] == 0 and result['cell_specific_claims_qualified']
    b['addresses'].reverse()
    result = compare_paths([a], [b], limits)
    assert result['passed'] and not result['cell_specific_claims_qualified']


def test_formation_distinguishes_sustained_and_postdivision_coexistence():
    from embryo.fresh_regulatory_assays import formation
    rows = [sample_row(float(t)) for t in np.arange(0., 2.01, .15)]
    early = formation(rows, [dict(time=1.5)])['0.2/0.8']
    late = formation(rows, [dict(time=.5)])['0.2/0.8']
    assert early['first_sustained_onset'] == 0. and early['confirmed_before_final_division']
    assert not late['confirmed_before_final_division']
    for row in rows[::2]:
        row['profiles']['0.2/0.8'] = [0, 0]
    assert formation(rows, [dict(time=1.5)])['0.2/0.8']['first_sustained_onset'] is None


def test_inheritance_excludes_intermediate_mothers_and_censors_redivision():
    from embryo.fresh_regulatory_assays import inheritance
    event = dict(time=0., parent=0, ids_before=[0], ids_after=[1, 2], volumes_before=[1.],
                 paths={'2': dict(before=[[[9.], [.02], [.3]]])})
    rows = [sample_row(0.), sample_row(1.05)]
    result = inheritance(rows, [event], C)['0.2/0.8']
    assert result['eligible_daughters'] == 2 and result['retained'] == 1
    rows[-1]['ids'] = [3, 2]
    result = inheritance(rows, [event], C)['0.2/0.8']
    assert result['eligible_daughters'] == 1 and result['excluded']['daughter_redivided'] == 1
    event['paths']['2']['before'] = [[[4.], [.23], [.4]]]
    assert inheritance(rows, [event], C)['0.2/0.8']['eligible_daughters'] == 0
