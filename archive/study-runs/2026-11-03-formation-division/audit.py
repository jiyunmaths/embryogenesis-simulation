"""Independent saved-array audit of a completed matched mechanical branch."""
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.sparse.csgraph import connected_components
from scipy.stats import wasserstein_distance
from run import R, ROOT, BASE, HISTORY, initial_state


def classifier(c):
    nstar = brentq(lambda n: c['alpha']/(1+(n*n/(c['K']**2*(1+n*n)))**2)-n, 1e-12, c['alpha'])
    gstar = nstar/(1+nstar*nstar); scale = c['alpha']/(1+(2*c['K'])**-4)
    def classify(y, threshold):
        lo, hi = map(float, threshold.split('/')); n, g, _ = y
        return np.where((n > hi*scale) & (g < gstar), 1,
                        np.where((n < lo*scale) & (g > gstar), -1, 0))
    return classify


def formation(h, mechanical):
    answer = {}
    for threshold in h[0]['profiles']:
        start = onset = confirmed = None
        for row in h:
            labels = row['profiles'][threshold]
            if 1 in labels and -1 in labels:
                if start is None: start = row['time']
                if onset is None and row['time']-start >= 1-1e-12:
                    onset, confirmed = start, row['time']
            else: start = None
        answer[threshold] = dict(first_sustained_onset=onset, confirmed_at=confirmed,
            confirmed_before_final_division=bool(confirmed is not None and confirmed < mechanical[-1]['time']),
            final_counts={str(k): h[-1]['profiles'][threshold].count(k) for k in (-1, 0, 1)})
    return answer


def audit_path(folder, c, limits, verify):
    result = R.read(folder/'result.json'); verify(folder/'result.json')
    assert result['passed'] and all(result['checks'].values())
    for name, expected in result['files'].items(): verify(folder/name, expected)
    for probe in result['probes']:
        verify(probe['checkpoint'], probe['checkpoint_sha256'])
        assert probe['passed'] and probe['restart_exact']
        assert max(probe['original_force_errors'].values()) < limits['prefix']
    assert {Path(x['checkpoint']).stem for x in result['probes']} == set(result['required_probes'])
    assert result['max_volume_error'] < .05 and result['min_radius'] >= 4
    h = R.read(folder/'history.json'); events = R.read(folder/'events.json')
    mechanical = R.read(folder/'mechanical-events.json'); classify = classifier(c)
    assert len(h) == 161 and len(events) == len(mechanical) == result['job']['event_count']
    assert len(h[0]['ids']) == 1 and len(h[-1]['ids']) == result['job']['final_cells'] and not h[-1]['dividing_ids']
    np.testing.assert_allclose([x['time'] for x in h], np.arange(161)*.15, rtol=0, atol=1e-12)
    ligand = np.array(h[0]['paths']['2']['amounts'])[0, 2].sum()
    errors = dict(budget=0., substep=0., event=0., transport=0.)
    for row in h:
        v = np.array(row['volumes']); g = np.array(row['conductance'])
        y = np.array(row['paths']['2']['concentrations'])[0]
        assert np.isfinite(y).all() and np.all(y > 0) and np.all(v > 0)
        assert connected_components(g > 0, directed=False, return_labels=False) == 1
        assert all(x == 1 for x in row['nondividing_components']) and row['boundary_occupancy'] < .01
        delta = (g-np.diag(g.sum(1)))/v[:, None]
        np.testing.assert_allclose(delta, row['delta'], rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(np.linalg.eigvalsh(-delta*np.sqrt(v[:, None]/v[None, :])),
                                   row['transport_spectrum'], rtol=1e-10, atol=1e-12)
        errors['transport'] = max(errors['transport'], float(abs(delta.sum(1)).max()), float(abs(v@delta).max()))
        assert abs(np.log(y[0]).std()-row['log_N_sd']) < 1e-12
        z = np.log(y[0]); z -= z.mean(); parents = np.array(row['parents'])
        for key, graph in [('moran', g), ('moran_without_sisters', g*(parents[:, None] != parents[None, :]))]:
            den = graph.sum()*(z@z)
            if den > 1e-24: assert abs(len(z)*(z@graph@z)/den-row[key]) < 1e-11
            else: assert row[key] is None
        for threshold, labels in row['profiles'].items():
            np.testing.assert_array_equal(classify(y, threshold), labels)
        for path in row['paths'].values():
            amounts = np.array(path['amounts'])[0]
            np.testing.assert_allclose(amounts/np.stack((v, v, c['eta']*v)),
                np.array(path['concentrations'])[0], rtol=1e-13, atol=1e-13)
            prod, bulk, uptake = np.array(path['budget'])[0]
            error = abs(amounts[2].sum()-ligand-prod+bulk+uptake)/max(1., ligand, abs(prod), abs(bulk)+abs(uptake))
            errors['budget'] = max(errors['budget'], float(error))
        errors['substep'] = max(errors['substep'], R.logerr(np.array(row['paths']['1']['concentrations'])[0], y))
    for event, m in zip(events, mechanical):
        assert event['time'] == m['time'] and event['parent'] == m['parent']
        transfer = np.array(event['transfer'])
        np.testing.assert_array_equal(transfer, R.REF.transfer(m))
        np.testing.assert_allclose(transfer.sum(0), 1., rtol=0, atol=1e-14)
        assert np.all(transfer >= 0) and m['daughter_components'] == [1, 1]
        assert m['neck'] <= .15 and m['overlap'] <= .002 and .1 < m['fraction'] < .9
        for name, bound in [('amount_relative_jump', 2e-14), ('target_relative_jump', 2e-14),
                            ('volume_relative_jump', 1e-6), ('effective_occupancy_absolute_jump', 1e-14)]:
            assert m[name] <= bound
        for cap in ('q', 'u'):
            np.testing.assert_allclose(transfer@np.array(event[cap+'_before']), event[cap+'_after'], rtol=0, atol=1e-13)
        for path in event['paths'].values():
            before, after = np.array(path['before'])[0], np.array(path['after'])[0]
            np.testing.assert_allclose(before@transfer.T, after, rtol=1e-13, atol=1e-13)
            errors['event'] = max(errors['event'], float((abs(before.sum(1)-after.sum(1))/np.maximum(1., abs(before.sum(1)))).max()))
        for side in ('before', 'after'):
            errors['substep'] = max(errors['substep'], R.logerr(np.array(event['paths']['1'][side]), np.array(event['paths']['2'][side])))
    assert errors['budget'] < limits['continuous_budget'] and errors['event'] < limits['event_budget']
    assert errors['substep'] < limits['chemistry_substep_log'] and errors['transport'] < 1e-10
    observed_formation = formation(h, mechanical); assert observed_formation == result['formation']
    inheritance = {}
    for threshold in h[0]['profiles']:
        eligible = retained = 0
        exclusions = dict(mother_intermediate=0, window_ended=0, daughter_redivided=0)
        for event in events:
            v = np.array(event['volumes_before'])
            y = np.array(event['paths']['2']['before'])[0]/np.stack((v, v, c['eta']*v))
            label = classify(y, threshold)[event['ids_before'].index(event['parent'])]
            after = next((row for row in h if row['time'] >= event['time']+1-1e-12), None)
            if after is not None: assert after['time'] < event['time']+1.15+1e-12
            for child in set(event['ids_after'])-set(event['ids_before']):
                reason = 'mother_intermediate' if label == 0 else 'window_ended' if after is None else 'daughter_redivided' if child not in after['ids'] else None
                if reason: exclusions[reason] += 1
                else:
                    eligible += 1; retained += int(label == after['profiles'][threshold][after['ids'].index(child)])
        inheritance[threshold] = dict(eligible_daughters=eligible, retained=retained, excluded=exclusions)
        for key, value in inheritance[threshold].items(): assert result['inheritance'][threshold][key] == value
    with np.load(folder/'final.npz') as checkpoint:
        meta = json.loads(str(checkpoint['reg_metadata']))
        assert meta['time'] == 24 and meta['ids'] == h[-1]['ids']
        np.testing.assert_array_equal(checkpoint['reg_amounts_2'], h[-1]['paths']['2']['amounts'])
        np.testing.assert_array_equal(checkpoint['quality'], [0, 0])
    return h, dict(errors=errors, formation=observed_formation, inheritance=inheritance,
        last_division=mechanical[-1]['time'], final_log_N_sd=h[-1]['log_N_sd'],
        final_axis=h[-1]['axis_ratio'], final_moran=h[-1]['moran'],
        final_moran_without_sisters=h[-1]['moran_without_sisters'])


def clock_pair(first, second, limits):
    errors = dict.fromkeys(('chemical_distribution_log', 'contrast_absolute', 'relative_axis',
        'relative_total_volume', 'relative_whole_amount', 'mean_polarity', 'relative_spectrum',
        'cell_count_difference', 'unmatched_observations'), 0.)
    homologous = 0.; labels_equal = True
    assert len(first) == len(second)
    for a, b in zip(first, second):
        assert a['time'] == b['time']
        x = np.array(a['paths']['2']['concentrations'])[0]; y = np.array(b['paths']['2']['concentrations'])[0]
        vals = dict(chemical_distribution_log=max(wasserstein_distance(np.log(u), np.log(v)) for u, v in zip(x, y)),
            contrast_absolute=abs(a['log_N_sd']-b['log_N_sd']), relative_axis=abs(a['axis_ratio']/b['axis_ratio']-1),
            relative_total_volume=abs(sum(a['volumes'])/sum(b['volumes'])-1),
            mean_polarity=float(abs(np.mean(a['polarity'], 0)-np.mean(b['polarity'], 0)).max()),
            cell_count_difference=abs(len(a['ids'])-len(b['ids'])))
        amounts = [np.array(z['paths']['2']['amounts'])[0].sum(-1) for z in (a, b)]
        vals['relative_whole_amount'] = float(abs(amounts[0]/amounts[1]-1).max())
        if len(a['ids']) == len(b['ids']):
            ea, eb = np.array(a['transport_spectrum']), np.array(b['transport_spectrum'])
            vals['relative_spectrum'] = float(abs(ea-eb).max()/max(1e-12, abs(eb).max()))
        else: errors['unmatched_observations'] += 1
        for key, value in vals.items(): errors[key] = max(errors[key], value)
        common = sorted(set(a['addresses']) & set(b['addresses']))
        if common:
            ia = [a['addresses'].index(k) for k in common]; ib = [b['addresses'].index(k) for k in common]
            homologous = max(homologous, R.logerr(x[:, ia], y[:, ib]))
            for threshold in a['profiles']:
                labels_equal &= np.array_equal(np.array(a['profiles'][threshold])[ia], np.array(b['profiles'][threshold])[ib])
    checks = {k: v <= limits[k] if k in ('unmatched_observations', 'cell_count_difference') else v < limits[k] for k, v in errors.items()}
    return dict(passed=all(checks.values()), checks=checks, errors=errors, homologous_log=homologous,
        cellwise_profile_agreement=bool(labels_equal), cell_specific_claims_qualified=bool(homologous < .01 and labels_equal))


def effects(history, baseline):
    rows = []
    for a, b in zip(history, baseline):
        assert a['time'] == b['time']
        x = np.array(a['paths']['2']['concentrations'])[0]; y = np.array(b['paths']['2']['concentrations'])[0]
        rows.append(dict(time=a['time'], log_N_sd=a['log_N_sd']-b['log_N_sd'],
            log_distribution=max(wasserstein_distance(np.log(u), np.log(v)) for u, v in zip(x, y)),
            axis_relative=a['axis_ratio']/b['axis_ratio']-1,
            conductance_sum_difference=float(np.sum(a['conductance'])-np.sum(b['conductance'])),
            moran=None if a['moran'] is None or b['moran'] is None else a['moran']-b['moran'],
            moran_without_sisters=None if a['moran_without_sisters'] is None or b['moran_without_sisters'] is None
                else a['moran_without_sisters']-b['moran_without_sisters']))
    return rows


def audit_native(file, geometry_file, events, samples, initial_ligand, chemistry, limits):
    """Reconstruct native output, budget and conservative birth-map evidence."""
    maximum = 0.; previous = None; seen = 0
    with np.load(file) as native, np.load(geometry_file) as geometry:
        assert len(native.files) == 3*(len(events)+1)
        for epoch in range(len(events)+1):
            t = native[f'times_{epoch}']; ids = native[f'ids_{epoch}']; n = len(ids)
            np.testing.assert_array_equal(t, geometry[f'times_{epoch}'])
            np.testing.assert_array_equal(ids, geometry[f'ids_{epoch}'])
            values = native[f'amount_states_{epoch}']
            assert values.shape == (len(t), 3*n+3) and np.isfinite(values).all()
            assert np.all(values[:, :-3] > 0)
            prod, bulk, uptake = values[:, -3:].T
            den = np.maximum(1., np.maximum(initial_ligand, np.maximum(abs(prod), abs(bulk)+abs(uptake))))
            maximum = max(maximum, float((abs(values[:, 2*n:3*n].sum(1)-initial_ligand-prod+bulk+uptake)/den).max()))
            if previous is not None:
                transfer = np.array(events[epoch-1]['transfer'])
                expected = previous[:-3].reshape(3, -1)@transfer.T
                np.testing.assert_array_equal(values[0, :-3].reshape(3, -1), expected)
                np.testing.assert_array_equal(values[0, -3:], previous[-3:])
            v = geometry[f'volumes_{epoch}']
            for sample in samples:
                if sample['ids'] != ids.tolist(): continue
                index = int(np.argmin(abs(t-sample['time'])))
                assert abs(t[index]-sample['time']) < 1e-9
                y = (values[index, :-3]/R.REF.scales(v[index], chemistry['eta'])).reshape(3, n)
                np.testing.assert_array_equal(y, sample['concentrations'])
                np.testing.assert_array_equal(values[index, -3:], sample['budget'])
                seen += 1
            previous = values[-1].copy()
    assert seen == len(samples) and maximum < limits['continuous_budget']
    return maximum


def review(branch):
    root = ROOT/branch; p = R.read(root/'protocol.json'); c = p['config']; pins = {}
    def verify(file, expected=None):
        actual = R.sha(file)
        if expected is not None: assert actual == expected, str(file)
        pins[str(file)] = actual
    R.verify(p)
    verify(ROOT/'protocol.json', R.read(ROOT/'launch.json')['protocol_sha256'])
    verify(root/'protocol.json'); verify(root/'references/protocol.json')
    histories = {}; paths = {}; refs = []; comparisons = []
    for job in p['jobs']:
        folder = root/job['key']
        h, result = audit_path(folder, c['chemistry'], c['limits'], verify)
        histories[job['clock']] = h; paths[job['clock']] = result
        assert initial_state(R.read(folder/'initial-signature.json')) == initial_state(
            R.read(BASE/f'h{HISTORY}_no_division_{job["clock"]}'/'initial-signature.json'))
        reference_set = [j for j in p['references'] if j['source'] == job['key']]
        assert len(reference_set) == 4
        for ref in reference_set:
            rf = root/'references'/ref['key']; rr = R.read(rf/'result.json'); verify(rf/'result.json')
            assert rr['complete'] and rr['passed'] and rr['job'] == ref
            for name, expected in rr['files'].items(): verify(rf/name, expected)
            stream = R.read(rf/'stream-audit.json'); assert len(stream['epochs']) == job['event_count']+1
            assert stream['minimum_internal_amount'] > 0 and stream['max_internal_budget'] < c['limits']['continuous_budget']
            for epoch in stream['epochs']:
                assert epoch['internal_states_checked'] == epoch['accepted_steps']+1
                witness = np.array(epoch['worst_budget_state']); n = (len(witness)-3)//3
                prod, bulk, uptake = witness[-3:]; initial = np.array(h[0]['paths']['2']['amounts'])[0, 2].sum()
                error = abs(witness[2*n:3*n].sum()-initial-prod+bulk+uptake)/max(1., initial, abs(prod), abs(bulk)+abs(uptake))
                assert abs(error-epoch['max_budget']) < 1e-18
            # Independently reconstruct reference-versus-online errors from
            # saved observations and both sides of every actual birth.
            samples = R.read(rf/'samples.json'); online = []
            native_budget = audit_native(rf/'native.npz', folder/'native-geometry.npz',
                R.read(folder/'events.json'), samples,
                float(np.array(h[0]['paths']['2']['amounts'])[0, 2].sum()), c['chemistry'], c['limits'])
            assert native_budget <= rr['errors']['budget']+1e-18
            for row in h: online.append((row['time'], row['ids'], np.array(row['paths']['2']['concentrations'])[0]))
            for event in R.read(folder/'events.json'):
                for side in ('before', 'after'):
                    values = np.array(event['paths']['2'][side])[0]/R.REF.scales(np.array(event['volumes_'+side]), c['chemistry']['eta']).reshape(3, -1)
                    online.append((event['time'], event['ids_'+side], values))
            assert len(samples) == len(online) == len(h)+2*len(R.read(folder/'events.json'))
            online_error = 0.
            for t, ids, values in online:
                matches = [s for s in samples if s['time'] == t and s['ids'] == ids]
                assert matches
                online_error = max(online_error, R.logerr(np.array(matches[0]['concentrations']), values))
            assert abs(online_error-rr['errors']['online']) < 1e-12
            assert online_error < c['limits']['online_reference_log']
            refs.append(dict(key=ref['key'], errors=rr['errors'], checked_states=stream['internal_states_checked'],
                             independently_recomputed_native_budget=native_budget))
        for a, b in combinations(reference_set, 2):
            error = R.compare(root/'references'/a['key']/'native.npz', root/'references'/b['key']/'native.npz')
            comparisons.append(dict(first=a['key'], second=b['key'], passed=error['max_log'] < c['limits']['solver_log'], **error))
    pair = clock_pair(histories['fine'], histories['refined'], c['limits'])
    folders = [root/j['key'] for j in p['jobs']]
    events = [{e['parent_address']: e for e in R.read(f/'mechanical-events.json')} for f in folders]
    same_tree = set(events[0]) == set(events[1])
    timing = max(abs(events[0][k]['time']-events[1][k]['time']) for k in events[0]) if same_tree else None
    with np.load(folders[0]/'endpoint-occupied.npz') as a, np.load(folders[1]/'endpoint-occupied.npz') as b:
        field = float(abs(a['occupied']-b['occupied']).max())
    pair.update(same_lineage_tree=same_tree, event_time_error=timing, endpoint_field_error=field)
    pair['passed'] = bool(pair['passed'] and same_tree and timing < c['limits']['event_time'] and field < c['limits']['endpoint_occupied_field'])
    R.write(root/'pairs/clock.json', pair)
    contrast = {clock: effects(h, R.read(BASE/f'h{HISTORY}_no_division_{clock}'/'history.json')) for clock, h in histories.items()}
    disagreement = {key: max((abs(a[key]-b[key]) for a, b in zip(contrast['fine'], contrast['refined'])
                    if a[key] is not None and b[key] is not None), default=None) for key in contrast['fine'][0] if key != 'time'}
    result = dict(reviewed_utc=R.now(), review_integrity_passed=True,
        aggregate_accepted=pair['passed'] and all(r['passed'] for r in comparisons), branch=branch,
        independent_histories=[HISTORY], paths=paths, timestep_pair=pair, references=refs,
        comparisons=comparisons, descriptive_effects=contrast, effect_clock_disagreement=disagreement,
        cell_specific_claims_qualified=pair['cell_specific_claims_qualified'],
        biological_identity_established=False, pinned_sha256=pins,
        protocol_sha256=R.sha(ROOT/'protocol.json'), script_sha256=R.sha(__file__))
    R.write(root/'review.json', result)
    print(dict(branch=branch, aggregate_accepted=result['aggregate_accepted'], paths=paths), flush=True)
    return result
