"""Measurements and checks for the bounded fresh-regulatory developmental pilot."""
import copy
import gc
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path
import time

import numpy as np
from scipy.ndimage import label
from scipy.sparse.csgraph import connected_components
from scipy.stats import wasserstein_distance
import torch

from .common_ligand import digest, read, logerr
from .fresh_regulatory_gpu import FreshRegulatoryGpu
from .frozen_assays import write
from .regulation import RegulatoryNetwork
from .regulatory_checkpoint import ARRAYS, PATH_ARRAYS, STATS


def initial_signature(sim):
    """Clock-independent exact starting data, including random input state."""
    if sim.time != 0. or sim.step_number != 0:
        raise ValueError('Initial-state signature requires time zero')
    arrays = {k: getattr(sim, k).cpu().numpy() for k in
              ('phi', 'phase_carry', 'target', 'activator', 'inhibitor', 'polarity')}
    arrays.update({k: getattr(sim.host, k) for k in ('ids', 'parents', 'due', 'fate')})
    arrays.update({k: getattr(sim.regulatory, k).cpu().numpy() for k in ARRAYS})
    for name in PATH_ARRAYS:
        for parts, value in getattr(sim.regulatory, name).items():
            arrays[f'{name}_{parts}'] = value.cpu().numpy()
    return dict(arrays={k: dict(shape=list(v.shape), dtype=str(v.dtype),
                    sha256=hashlib.sha256(v.tobytes()).hexdigest()) for k, v in arrays.items()},
                addresses=sim.addresses, fresh_spec=sim.fresh_spec, feedback_spec=sim.feedback_spec,
                random_states={k: getattr(sim.host, k).bit_generator.state for k in ('rng', 'fate_rng', 'signal_rng')})


def exact_state(a, b, full_native=False):
    for k in ('time', 'step_number', 'addresses', 'event_audits', 'fresh_spec', 'feedback_spec', 'recorded_divisions'):
        assert getattr(a, k) == getattr(b, k), k
    np.testing.assert_array_equal(a.ids, b.ids)
    for k in ('phi', 'phase_carry', 'target', 'activator', 'inhibitor', 'polarity', 'chemical_correction', 'rounding', 'quality'):
        assert torch.equal(getattr(a, k), getattr(b, k)), k
    for k in ('ids', 'parents', 'due', 'fate'):
        np.testing.assert_array_equal(getattr(a.host, k), getattr(b.host, k))
    for k in ('lineage', 'divisions', 'next_id', 'initial_volume'):
        assert getattr(a.host, k) == getattr(b.host, k), k
    for k in ('rng', 'fate_rng', 'signal_rng'):
        assert getattr(a.host, k).bit_generator.state == getattr(b.host, k).bit_generator.state
    x, y = a.regulatory, b.regulatory
    assert x.time == y.time and x.ids == y.ids and x.c == y.c and x.events == y.events
    for k in ARRAYS:
        assert torch.equal(getattr(x, k), getattr(y, k)), k
    for k in PATH_ARRAYS:
        for parts in (1, 2):
            assert torch.equal(getattr(x, k)[parts], getattr(y, k)[parts]), (k, parts)
    for k in STATS:
        assert getattr(x, k) == getattr(y, k), k
    assert len(a.native_epochs) == len(b.native_epochs)
    # Full history is checked at roundtrip; each extension is covered by end state.
    for ex, ey in zip(a.native_epochs, b.native_epochs):
        assert len(ex) == len(ey)
        for first, second in (zip(ex, ey) if full_native else [(ex[-1], ey[-1])]):
            assert first[:2] == second[:2]
            np.testing.assert_array_equal(first[2], second[2]); np.testing.assert_array_equal(first[3], second[3])


def prefix_errors(a, b):
    if a.ids.tolist() != b.ids.tolist():
        raise ValueError('Force prefix changed division correspondence')
    return dict(phase=float((a.phi-b.phi).abs().max()),
                effective_phase=float((a.phi.double()+a.phase_carry-b.phi.double()-b.phase_carry).abs().max()),
                polarity=float((a.polarity-b.polarity).abs().max()),
                regulation=logerr(a.regulatory.concentrations(2).cpu().numpy(), b.regulatory.concentrations(2).cpu().numpy()))


def numpy_initial_mechanics(sim):
    """Independent NumPy force/polarity step at the actual initial state."""
    from .development_reference import ReferenceDevelopment
    from .polarity import exposure_cue, evolve
    from .signaling import normalized_graph
    host = copy.deepcopy(sim.to_cpu()); host.__class__ = ReferenceDevelopment
    host.phase_carry = sim.phase_carry.cpu().numpy().copy()
    c = host.config
    contacts, _ = host.contacts()
    cutoff = c.graph_contact_cutoff if c.polarity_contact_cutoff == -1 else c.polarity_contact_cutoff
    host.polarity = evolve(host.polarity, exposure_cue(host.phi, host.dx), np.ones(len(host.ids)),
                          normalized_graph(contacts, cutoff).delta, c.dt, c.polarity_rate,
                          c.polarity_alignment, c.polarity_decay)
    tension, adhesion, chi, _ = sim.coefficients()
    host.material_coefficients = lambda: (tension.cpu().numpy(), adhesion.cpu().numpy())
    c.feedback = True; c.polarity_tension = chi
    host.mechanical_step()
    other = copy.deepcopy(sim); other.step()
    result = dict(phase=float(abs(host.phi-other.phi.cpu().numpy()).max()),
        effective_phase=float(abs(host.phi.astype(float)+host.phase_carry-other.phi.double().cpu().numpy()-other.phase_carry.cpu().numpy()).max()),
        polarity=float(abs(host.polarity-other.polarity.cpu().numpy()).max()))
    del other, host; gc.collect(); torch.cuda.empty_cache()
    return result


def probe(sim, path, limits, steps=8, initial=False):
    started = time.monotonic(); sim.checkpoint(path)
    a = copy.deepcopy(sim); b = FreshRegulatoryGpu.restore(path, str(sim.device))
    exact_state(a, b, full_native=True)
    for _ in range(steps):
        a.step(); b.step(); exact_state(a, b)
    del a, b; gc.collect(); torch.cuda.empty_cache()
    a = FreshRegulatoryGpu.restore(path, str(sim.device)); b = FreshRegulatoryGpu.restore(path, str(sim.device))
    b.original_spatial = True
    maximum = dict.fromkeys(('phase', 'effective_phase', 'polarity', 'regulation'), 0.)
    for k in range(steps+1):
        if k:
            a.step(); b.step()
        for name, value in prefix_errors(a, b).items():
            maximum[name] = max(maximum[name], value)
    del a, b; gc.collect(); torch.cuda.empty_cache()
    cpu = numpy_initial_mechanics(sim) if initial else None
    result = dict(time=sim.time, cells=len(sim.ids), active=len(sim.host.divisions), restart_exact=True,
        original_force_errors=maximum, numpy_initial=cpu, seconds=time.monotonic()-started,
        checkpoint=str(path), checkpoint_sha256=digest(path),
        passed=max(maximum.values()) < limits['prefix'] and (cpu is None or
            max(cpu['phase'], cpu['effective_phase']) < limits['cpu_phase'] and cpu['polarity'] < limits['prefix']))
    write(Path(path).with_suffix('.json'), result)
    if not result['passed']:
        raise ValueError('Actual-state numerical prefix failed: '+str(result))
    return result


def spectrum(volumes, g):
    v = np.asarray(volumes); g = np.asarray(g)
    k = np.diag(g.sum(1))-g
    return np.linalg.eigvalsh(k/np.sqrt(v[:, None]*v[None, :]))


def observe(sim, chemistry):
    row = sim.observe(sim.time); r = sim.regulatory
    row['addresses'] = [sim.addresses[int(i)] for i in sim.ids]
    row['parents'] = sim.host.parents.tolist(); row['dividing_ids'] = sorted(sim.host.divisions)
    row['due'] = sim.host.due.tolist()
    # Due times for active cells are infinite and represented explicitly as null.
    row['due'] = [value if np.isfinite(value) else None for value in row['due']]
    fields = sim.phi.cpu().numpy()
    row['nondividing_components'] = [int(label(f >= .5)[1]) for cell, f in zip(sim.ids, fields)
                                    if int(cell) not in sim.host.divisions]
    if any(x != 1 for x in row['nondividing_components']) or row['boundary_occupancy'] >= .01:
        raise FloatingPointError('Cell connectivity or outer boundary failed')
    v, g = r.v.cpu().numpy(), r.g.cpu().numpy(); delta = np.asarray(row['delta'])
    residual = max(abs(delta.sum(1)).max(), abs(v@delta).max(), abs(v[:, None]*delta-(v[:, None]*delta).T).max())
    if residual > 1e-10 or connected_components(g > 0, directed=False, return_labels=False) != 1:
        raise FloatingPointError('Conservative connected graph required')
    if float(torch.linalg.vector_norm(sim.polarity, dim=1).max()) > 1+1e-12:
        raise FloatingPointError('Unbounded polarity')
    row.update(q=r.q.cpu().tolist(), u=r.u.cpu().tolist(), conductance=g.tolist(),
               transport_spectrum=spectrum(v, g).tolist(), transport_residual=float(residual),
               paths={str(k): dict(amounts=r.amounts[k].cpu().tolist(),
                   concentrations=r.concentrations(k).cpu().tolist(), correction=r.corrections[k].cpu().tolist(),
                   budget=r.budgets[k].cpu().tolist()) for k in (1, 2)})
    y = r.concentrations(2)[0].cpu().numpy(); score = np.log(y[0]); z = score-score.mean()
    def moran(graph):
        denom = graph.sum()*(z@z)
        return None if denom <= 1e-24 else float(len(z)*(z@graph@z)/denom)
    without_sisters = g.copy(); parents = np.asarray(row['parents'])
    without_sisters[parents[:, None] == parents[None, :]] = 0
    model = RegulatoryNetwork(np.eye(len(v)), **{k: chemistry[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    row.update(log_N_sd=float(score.std()), moran=moran(g), moran_without_sisters=moran(without_sisters),
        profiles={f'{lo:g}/{hi:g}': model.classify(y.ravel(), (lo, hi)).tolist()
                  for lo, hi in ((.15, .85), (.2, .8), (.25, .75))})
    return row


def event_gate(event):
    limits = dict(amount_relative_jump=2e-14, target_relative_jump=2e-14,
                  volume_relative_jump=1e-6, effective_occupancy_absolute_jump=1e-14)
    if any(event[k] > limit for k, limit in limits.items()) or event['daughter_components'] != [1, 1]:
        raise FloatingPointError('Division conservation/connectivity failed')
    if event['neck'] > .15 or event['overlap'] > .002 or not .1 < event['fraction'] < .9:
        raise FloatingPointError('Invalid abscission')


def save_native(folder, sim):
    arrays = {}
    for i, epoch in enumerate(sim.native_epochs):
        arrays[f'times_{i}'] = np.array([x[0] for x in epoch])
        arrays[f'ids_{i}'] = np.array(epoch[0][1])
        arrays[f'volumes_{i}'] = np.array([x[2] for x in epoch])
        arrays[f'graphs_{i}'] = np.array([x[3] for x in epoch])
    np.savez_compressed(Path(folder)/'native-geometry.npz', **arrays)


def compare_paths(first, second, limits):
    if len(first) != len(second):
        raise ValueError('Incomplete common observation grid')
    maxima = dict.fromkeys(('chemical_distribution_log', 'contrast_absolute', 'relative_spectrum',
        'relative_axis', 'relative_total_volume', 'relative_whole_amount', 'mean_polarity',
        'unmatched_observations', 'cell_count_difference'), 0.)
    homologous = 0.; categorical = True
    for a, b in zip(first, second):
        if a['time'] != b['time']:
            raise ValueError('Physical clocks do not match')
        x = np.array(a['paths']['2']['concentrations'])[0]; y = np.array(b['paths']['2']['concentrations'])[0]
        maxima['chemical_distribution_log'] = max(maxima['chemical_distribution_log'],
            *(wasserstein_distance(np.log(u), np.log(v)) for u, v in zip(x, y)))
        maxima['contrast_absolute'] = max(maxima['contrast_absolute'], abs(a['log_N_sd']-b['log_N_sd']))
        maxima['relative_axis'] = max(maxima['relative_axis'], abs(a['axis_ratio']/b['axis_ratio']-1))
        maxima['relative_total_volume'] = max(maxima['relative_total_volume'], abs(sum(a['volumes'])/sum(b['volumes'])-1))
        amounts = [np.array(z['paths']['2']['amounts'])[0].sum(-1) for z in (a, b)]
        maxima['relative_whole_amount'] = max(maxima['relative_whole_amount'], float(abs(amounts[0]/amounts[1]-1).max()))
        maxima['mean_polarity'] = max(maxima['mean_polarity'], float(abs(np.array(a['polarity']).mean(0)-np.array(b['polarity']).mean(0)).max()))
        counts = len(a['ids']), len(b['ids'])
        maxima['cell_count_difference'] = max(maxima['cell_count_difference'], abs(counts[0]-counts[1]))
        if counts[0] != counts[1]:
            maxima['unmatched_observations'] += 1
        else:
            ea, eb = np.array(a['transport_spectrum']), np.array(b['transport_spectrum'])
            maxima['relative_spectrum'] = max(maxima['relative_spectrum'], float(abs(ea-eb).max()/max(1e-12, abs(eb).max())))
        common = sorted(set(a['addresses']) & set(b['addresses']))
        if common:
            ia = [a['addresses'].index(k) for k in common]; ib = [b['addresses'].index(k) for k in common]
            homologous = max(homologous, logerr(x[:, ia], y[:, ib]))
            for name in a['profiles']:
                categorical &= np.array_equal(np.array(a['profiles'][name])[ia], np.array(b['profiles'][name])[ib])
    passed = all(v <= limits[k] if k in ('unmatched_observations', 'cell_count_difference') else v < limits[k]
                 for k, v in maxima.items())
    return dict(passed=bool(passed), errors=maxima, homologous_log=homologous,
                cellwise_profile_agreement=bool(categorical),
                cell_specific_claims_qualified=bool(homologous < .01 and categorical))


def formation(history, events):
    last_division = max((e['time'] for e in events), default=None)
    result = {}
    for threshold in history[0]['profiles']:
        start = None; onset = None; confirmation = None
        for row in history:
            labels = row['profiles'][threshold]
            if 1 in labels and -1 in labels:
                if start is None:
                    start = row['time']
                if onset is None and row['time']-start >= 1.-1e-12:
                    onset, confirmation = start, row['time']
            else:
                start = None
        result[threshold] = dict(first_sustained_onset=onset, confirmed_at=confirmation,
            confirmed_before_final_division=bool(confirmation is not None and last_division is not None and confirmation < last_division),
            final_counts={str(k): history[-1]['profiles'][threshold].count(k) for k in (-1, 0, 1)})
    return result


def inheritance(history, events, chemistry):
    """Observed retention at the first saved time >= birth+1; report censoring."""
    output = {}
    for name in history[0]['profiles']:
        threshold = tuple(map(float, name.split('/'))); records = []
        for event in events:
            ids = event['ids_before']; n = len(ids)
            v = np.array(event['volumes_before'])
            y = np.array(event['paths']['2']['before'])[0]/np.stack((v, v, chemistry['eta']*v))
            model = RegulatoryNetwork(np.eye(n), **{k: chemistry[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
            profile = int(model.classify(y.ravel(), threshold)[ids.index(event['parent'])])
            children = sorted(set(event['ids_after'])-set(ids))
            for child in children:
                row = next((h for h in history if h['time'] >= event['time']+1.-1e-12), None)
                reason = ('mother_intermediate' if profile == 0 else
                          'window_ended' if row is None else
                          'daughter_redivided' if child not in row['ids'] else None)
                after = None if row is None or child not in row['ids'] else row['profiles'][name][row['ids'].index(child)]
                records.append(dict(parent=event['parent'], child=child, birth=event['time'],
                    measured_at=None if row is None else row['time'], maternal_profile=profile,
                    daughter_profile=after, exclusion=reason,
                    retained=None if reason else bool(profile == after)))
        eligible = [r for r in records if r['exclusion'] is None]
        output[name] = dict(eligible_daughters=len(eligible), retained=sum(r['retained'] for r in eligible),
            excluded={reason: sum(r['exclusion'] == reason for r in records)
                      for reason in ('mother_intermediate', 'window_ended', 'daughter_redivided')}, records=records)
    return output


def reference_module():
    path = Path(__file__).resolve().parents[1]/'archive/study-reviews/2026-10-29-regulatory-mechanics/audit.py'
    spec = importlib.util.spec_from_file_location('fresh_regulatory_reference', path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def reference_worker(arguments):
    """Independent adaptive amount integration; importable by spawn workers."""
    root, key, tolerance = arguments; root = Path(root); folder = root/key
    p = read(root/'protocol.json'); c = p['config']['chemistry']; limits = p['config']['limits']
    audit = reference_module(); ref = audit.REF
    history = read(folder/'history.json'); events = read(folder/'events.json'); mechanics = read(folder/'mechanical-events.json')
    if len(events) != len(mechanics):
        raise ValueError('Incomplete mechanical/regulatory event correspondence')
    with np.load(folder/'native-geometry.npz') as z:
        arrays = dict(z)
    geos = [ref.Geometry(arrays, i) for i in range(len(events)+1)]
    maps = [ref.transfer(e) for e in mechanics]
    for i, (event, mechanical, transfer) in enumerate(zip(events, mechanics, maps)):
        if event['time'] != mechanical['time'] or event['parent'] != mechanical['parent']:
            raise ValueError('Reference division correspondence differs')
        if event['ids_before'] != geos[i].ids or event['ids_after'] != geos[i+1].ids:
            raise ValueError('Reference epoch identities differ')
        np.testing.assert_array_equal(transfer, event['transfer'])
        np.testing.assert_array_equal(event['volumes_before'], geos[i].v[-1])
        np.testing.assert_array_equal(event['volumes_after'], geos[i+1].v[0])
    records = [dict(time=h['time'], ids=h['ids'], values=np.array(h['paths']['2']['concentrations'])[0]) for h in history]
    for event in events:
        for side in ('before', 'after'):
            scale = ref.scales(np.array(event['volumes_'+side]), c['eta']).reshape(3, -1)
            records.append(dict(time=event['time'], ids=event['ids_'+side], values=np.array(event['paths']['2'][side])[0]/scale))
    initial = np.array(history[0]['paths']['2']['amounts'])[0].ravel()
    rtol, atol = audit.TOLERANCES[tolerance]; output = folder/'reference'/tolerance; output.mkdir(parents=True)
    results = []
    for method in ('Radau', 'BDF'):
        state = np.r_[initial, 0., 0., 0.]; ligand = initial[2:].sum()
        q = np.array(history[0]['q']); u = np.array(history[0]['u']); native = {}
        online_error = budget_error = event_error = birth_error = volume_error = 0.; matched = 0
        for epoch, geo in enumerate(geos):
            n = len(geo.ids); states, internal, _ = audit.integrate_epoch(geo, state, q, u, c, method, rtol, atol)
            for values in (states, internal):
                if not np.isfinite(values).all() or np.any(values[:, :-3] <= 0):
                    raise FloatingPointError('Invalid independent reference state')
                production, bulk, uptake = values[:, -3:].T
                denominator = np.maximum(1., np.maximum(ligand, np.maximum(abs(production), abs(bulk)+abs(uptake))))
                budget_error = max(budget_error, float((abs(values[:, 2*n:3*n].sum(1)-ligand-production+bulk+uptake)/denominator).max()))
            native[f'times_{epoch}'] = geo.t; native[f'ids_{epoch}'] = geo.ids; native[f'amount_states_{epoch}'] = states
            for record in records:
                if record['ids'] != geo.ids:
                    continue
                index = int(np.argmin(abs(geo.t-record['time'])))
                if abs(geo.t[index]-record['time']) > 1e-9:
                    raise ValueError('Missing native observation knot')
                y = (states[index, :3*n]/ref.scales(geo.v[index], c['eta'])).reshape(3, n)
                online_error = max(online_error, logerr(y, record['values'])); matched += 1
            state = states[-1].copy()
            if epoch < len(events):
                transfer = maps[epoch]; new_v = geos[epoch+1].v[0]
                amounts = state[:3*n].reshape(3, n); after = amounts@transfer.T
                event_error = max(event_error, float((abs(after.sum(1)-amounts.sum(1))/np.maximum(1., abs(amounts.sum(1)))).max()))
                birth_error = max(birth_error, logerr(after/ref.scales(new_v, c['eta']).reshape(3, -1),
                    (amounts/ref.scales(geo.v[-1], c['eta']).reshape(3, -1))@(transfer > 0).T))
                volume_error = max(volume_error, float(abs(transfer@geo.v[-1]/new_v-1).max()))
                q, u = transfer@q, transfer@u
                np.testing.assert_allclose(q, events[epoch]['q_after'], rtol=0, atol=1e-13)
                np.testing.assert_allclose(u, events[epoch]['u_after'], rtol=0, atol=1e-13)
                state = np.r_[after.ravel(), state[-3:]]
        if matched != len(records):
            raise ValueError('Incomplete independent reference coverage')
        file = output/(method+'.npz'); np.savez_compressed(file, **native)
        checks = dict(online=online_error < limits['online_reference_log'], budget=budget_error < limits['continuous_budget'],
                      event=event_error < limits['event_budget'], birth=birth_error < limits['birth_log'],
                      volume=volume_error < limits['event_volume_adjustment'])
        results.append(dict(method=method, passed=all(checks.values()), checks=checks, online_log=online_error,
            budget_error=budget_error, event_error=event_error, birth_error=birth_error, volume_error=volume_error,
            file=str(file), sha256=digest(file)))
    solver_error = audit.native_error(output/'Radau.npz', output/'BDF.npz')
    result = dict(key=key, tolerance=tolerance, results=results, solver_log=solver_error,
                  passed=all(r['passed'] for r in results) and solver_error < limits['solver_log'])
    write(output/'result.json', result)
    if not result['passed']:
        raise FloatingPointError('Independent chemistry gate failed: '+str(result))
    return result
