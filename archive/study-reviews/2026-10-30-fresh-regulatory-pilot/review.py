"""Read-only saved-data review; no GPU execution, integration or gate changes."""
from pathlib import Path
from datetime import datetime, timezone
from itertools import combinations
import hashlib
import json

import numpy as np
from scipy.optimize import brentq
from scipy.sparse.csgraph import connected_components
from scipy.stats import wasserstein_distance

REPO = Path(__file__).resolve().parents[3]
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-pilot')
OUT = Path(__file__).resolve().parent


def read(p):
    return json.loads(Path(p).read_text())


def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def log_error(a, b):
    return float(np.max(np.abs(np.log(a) - np.log(b))))


def review():
    p = read(ROOT/'protocol.json'); c = p['config']['chemistry']; lim = p['config']['limits']
    pins = {}
    def verify(file, expected=None):
        file = Path(file); actual = sha(file)
        if expected is not None:
            assert actual == expected, str(file)
        pins[str(file)] = actual
    for file, expected in p['pinned_sha256'].items():
        verify(file, expected)
    verify(ROOT/'protocol.json', read(ROOT/'launch.json')['protocol_sha256'])
    for name in ('status.json', 'pairs/control.json', 'launch.json'):
        verify(ROOT/name)
    nstar = brentq(lambda n: c['alpha']/(1+(n*n/(c['K']**2*(1+n*n)))**2)-n, 1e-12, c['alpha'])
    gstar = nstar/(1+nstar*nstar)
    nscale = c['alpha']/(1+(2*c['K'])**-4)
    def classify(y, threshold):
        low, high = map(float, threshold.split('/')); n, g, _ = y
        return np.where((n > high*nscale) & (g < gstar), 1,
                        np.where((n < low*nscale) & (g > gstar), -1, 0))
    histories = {}; paths = []; reference_comparisons = []
    for job in p['jobs']:
        folder = ROOT/job['key']; result = read(folder/'result.json')
        verify(folder/'result.json')
        for file, expected in result['files'].items():
            verify(folder/file, expected)
        for probe in result['probes']:
            verify(probe['checkpoint'], probe['checkpoint_sha256'])
        h = read(folder/'history.json'); events = read(folder/'events.json'); mechanical = read(folder/'mechanical-events.json')
        histories[job['clock']] = h
        assert len(h) == 161 and len(events) == len(mechanical) == 31
        assert len(h[0]['ids']) == 1 and len(h[-1]['ids']) == 32 and not h[-1]['dividing_ids']
        np.testing.assert_allclose([row['time'] for row in h], np.arange(161)*.15, rtol=0, atol=1e-12)
        initial_ligand = np.array(h[0]['paths']['2']['amounts'])[0, 2].sum()
        budget_error = substep_error = transport_residual = 0.
        for row in h:
            v = np.array(row['volumes']); g = np.array(row['conductance']); y = np.array(row['paths']['2']['concentrations'])[0]
            assert np.all(np.isfinite(y)) and np.all(y > 0) and np.all(v > 0)
            assert connected_components(g > 0, directed=False, return_labels=False) == 1
            assert all(x == 1 for x in row['nondividing_components']) and row['boundary_occupancy'] < .01
            delta = (g-np.diag(g.sum(1)))/v[:, None]
            np.testing.assert_allclose(delta, row['delta'], rtol=1e-12, atol=1e-12)
            eig = np.linalg.eigvalsh((np.diag(g.sum(1))-g)/np.sqrt(v[:, None]*v[None, :]))
            np.testing.assert_allclose(eig, row['transport_spectrum'], rtol=1e-10, atol=1e-12)
            transport_residual = max(transport_residual, float(abs(delta.sum(1)).max()), float(abs(v@delta).max()))
            assert abs(np.log(y[0]).std()-row['log_N_sd']) < 1e-12
            z = np.log(y[0]); z -= z.mean()
            for field, graph in [('moran', g), ('moran_without_sisters', g*(np.array(row['parents'])[:, None] != np.array(row['parents'])[None, :]))]:
                den = graph.sum()*(z@z)
                if den > 1e-24:
                    assert abs(len(z)*(z@graph@z)/den-row[field]) < 1e-11
                else:
                    assert row[field] is None
            for name, labels in row['profiles'].items():
                np.testing.assert_array_equal(classify(y, name), labels)
            for path in row['paths'].values():
                amounts = np.array(path['amounts'])[0]; values = np.array(path['concentrations'])[0]
                np.testing.assert_allclose(amounts/np.stack((v, v, c['eta']*v)), values, rtol=1e-13, atol=1e-13)
                production, bulk, uptake = np.array(path['budget'])[0]
                error = abs(amounts[2].sum()-initial_ligand-production+bulk+uptake)/max(1., initial_ligand, abs(production), abs(bulk)+abs(uptake))
                budget_error = max(budget_error, float(error))
            substep_error = max(substep_error, log_error(np.array(row['paths']['1']['concentrations']), np.array(row['paths']['2']['concentrations'])))
        event_error = 0.; capacity_error = 0.
        for event, m in zip(events, mechanical):
            assert event['time'] == m['time'] and event['parent'] == m['parent']
            T = np.array(event['transfer'])
            np.testing.assert_allclose(T.sum(0), 1., rtol=0, atol=1e-14)
            assert np.all(T >= 0) and m['daughter_components'] == [1, 1]
            assert m['neck'] <= .15 and m['overlap'] <= .002 and .1 < m['fraction'] < .9
            for key, bound in [('amount_relative_jump',2e-14), ('target_relative_jump',2e-14), ('volume_relative_jump',1e-6), ('effective_occupancy_absolute_jump',1e-14)]:
                assert m[key] <= bound
            for cap in ('q', 'u'):
                error = float(abs(T@np.array(event[cap+'_before'])-event[cap+'_after']).max())
                capacity_error = max(capacity_error, error); assert error < 1e-13
            for path in event['paths'].values():
                before, after = np.array(path['before'])[0], np.array(path['after'])[0]
                np.testing.assert_allclose(before@T.T, after, rtol=1e-13, atol=1e-13)
                event_error = max(event_error, float((abs(before.sum(1)-after.sum(1))/np.maximum(1., abs(before.sum(1)))).max()))
            for side in ('before', 'after'):
                substep_error = max(substep_error, log_error(np.array(event['paths']['1'][side]), np.array(event['paths']['2'][side])))
        assert substep_error < lim['chemistry_substep_log'] and budget_error < lim['continuous_budget'] and event_error < lim['event_budget']
        formations = {}; inheritance = {}
        for threshold in h[0]['profiles']:
            eligible = retained = 0; exclusions = dict(mother_intermediate=0, window_ended=0, daughter_redivided=0)
            for event in events:
                v = np.array(event['volumes_before']); values = np.array(event['paths']['2']['before'])[0]/np.stack((v,v,c['eta']*v))
                label = classify(values, threshold)[event['ids_before'].index(event['parent'])]
                after = next((row for row in h if row['time'] >= event['time']+1-1e-12), None)
                for child in set(event['ids_after'])-set(event['ids_before']):
                    reason = 'mother_intermediate' if label == 0 else 'window_ended' if after is None else 'daughter_redivided' if child not in after['ids'] else None
                    if reason:
                        exclusions[reason] += 1
                    else:
                        eligible += 1; retained += int(label == after['profiles'][threshold][after['ids'].index(child)])
            inheritance[threshold] = dict(eligible_daughters=eligible, retained=retained, excluded=exclusions)
            assert all(result['inheritance'][threshold][k] == v for k,v in inheritance[threshold].items())
            onset = confirmed = start = None
            for row in h:
                labels = row['profiles'][threshold]
                if 1 in labels and -1 in labels:
                    if start is None: start = row['time']
                    if onset is None and row['time']-start >= 1-1e-12: onset, confirmed = start, row['time']
                else: start = None
            formations[threshold] = dict(first_sustained_onset=onset, confirmed_at=confirmed,
                confirmed_before_final_division=bool(confirmed is not None and confirmed < mechanical[-1]['time']),
                final_counts={str(k):h[-1]['profiles'][threshold].count(k) for k in (-1,0,1)})
            assert formations[threshold] == result['formation'][threshold]
        with np.load(folder/'final.npz') as final:
            meta = json.loads(str(final['reg_metadata'])); assert np.array_equal(final['quality'], [0,0])
            np.testing.assert_array_equal(final['reg_amounts_2'], h[-1]['paths']['2']['amounts'])
            assert meta['time'] == 24 and meta['ids'] == h[-1]['ids']
            stats = meta['statistics']
        refs = {}
        for tolerance in ('original','tighter'):
            rr = read(folder/'reference'/tolerance/'result.json'); verify(folder/'reference'/tolerance/'result.json')
            for item in rr['results']:
                verify(item['file'], item['sha256'])
                refs[tolerance+'_'+item['method']] = Path(item['file'])
        comparisons = []
        for aa, bb in combinations(refs, 2):
            maximum = dict(max_log=-1.)
            with np.load(refs[aa]) as x, np.load(refs[bb]) as y:
                assert set(x.files) == set(y.files)
                for epoch in range(32):
                    times, ids = x[f'times_{epoch}'], x[f'ids_{epoch}']
                    np.testing.assert_array_equal(times, y[f'times_{epoch}']); np.testing.assert_array_equal(ids, y[f'ids_{epoch}'])
                    a = x[f'amount_states_{epoch}'][:,:-3]; b = y[f'amount_states_{epoch}'][:,:-3]
                    assert np.all(np.isfinite(a)) and np.all(a > 0) and np.all(np.isfinite(b)) and np.all(b > 0)
                    errors = abs(np.log(a)-np.log(b)); i,j = np.unravel_index(errors.argmax(), errors.shape)
                    if errors[i,j] > maximum['max_log']:
                        maximum = dict(max_log=float(errors[i,j]), time=float(times[i]), epoch=epoch,
                            species=('N','G','F')[j//len(ids)], cell_id=int(ids[j%len(ids)]))
            comparisons.append(dict(first=aa, second=bb, passed=maximum['max_log'] < lim['solver_log'], **maximum))
        for tolerance in ('original','tighter'):
            maximum = next(x['max_log'] for x in comparisons if x['first']==tolerance+'_Radau' and x['second']==tolerance+'_BDF')
            assert abs(maximum-read(folder/'reference'/tolerance/'result.json')['solver_log']) < 1e-12
        reference_comparisons.append(dict(clock=job['clock'], comparisons=comparisons))
        endpoint = h[-1]
        paths.append(dict(clock=job['clock'], seconds=result['seconds'], observations=len(h), divisions=len(events),
            last_division=mechanical[-1]['time'], final_time=endpoint['time'], final_cells=len(endpoint['ids']),
            final_log_N_sd=endpoint['log_N_sd'], final_axis=endpoint['axis_ratio'],
            final_moran=endpoint['moran'], final_moran_without_sisters=endpoint['moran_without_sisters'],
            max_boundary=max(x['boundary_occupancy'] for x in h), max_volume_error=result['max_volume_error'],
            min_radius_voxels=result['min_radius'], recomputed_budget_error=budget_error,
            recomputed_event_error=event_error, recomputed_capacity_error=capacity_error,
            recomputed_substep_error=substep_error, transport_residual=transport_residual,
            checkpoint_statistics=stats, recorded_probes=len(result['probes']),
            all_recorded_probes_passed=all(x['passed'] and x['restart_exact'] for x in result['probes']),
            formation=formations, inheritance=inheritance))
    first, second = histories['fine'], histories['refined']; differences=[]
    pair = read(ROOT/'pairs/control.json'); maxima = {k:0. for k in pair['errors']}
    homologous = 0.; categorical = True
    for a,b in zip(first,second):
        x=np.array(a['paths']['2']['concentrations'])[0]; y=np.array(b['paths']['2']['concentrations'])[0]
        maxima['chemical_distribution_log']=max(maxima['chemical_distribution_log'],*(wasserstein_distance(np.log(u),np.log(v)) for u,v in zip(x,y)))
        maxima['contrast_absolute']=max(maxima['contrast_absolute'],abs(a['log_N_sd']-b['log_N_sd']))
        maxima['relative_axis']=max(maxima['relative_axis'],abs(a['axis_ratio']/b['axis_ratio']-1))
        maxima['relative_total_volume']=max(maxima['relative_total_volume'],abs(sum(a['volumes'])/sum(b['volumes'])-1))
        amounts=[np.array(z['paths']['2']['amounts'])[0].sum(-1) for z in (a,b)]
        maxima['relative_whole_amount']=max(maxima['relative_whole_amount'],float(abs(amounts[0]/amounts[1]-1).max()))
        maxima['mean_polarity']=max(maxima['mean_polarity'],float(abs(np.mean(a['polarity'],0)-np.mean(b['polarity'],0)).max()))
        assert a['addresses']==b['addresses'] and a['ids']==b['ids']
        ea,eb=np.array(a['transport_spectrum']),np.array(b['transport_spectrum'])
        maxima['relative_spectrum']=max(maxima['relative_spectrum'],float(abs(ea-eb).max()/max(1e-12,abs(eb).max())))
        homologous=max(homologous,log_error(x,y))
        for name in a['profiles']:
            la,lb=np.array(a['profiles'][name]),np.array(b['profiles'][name]); bad=np.flatnonzero(la!=lb)
            if len(bad):
                categorical=False
                differences.append(dict(time=a['time'],threshold=name,ids=np.array(a['ids'])[bad].tolist(),
                    fine=la[bad].tolist(),refined=lb[bad].tolist()))
    for k,v in maxima.items(): assert abs(v-pair['errors'][k])<1e-12
    assert abs(homologous-pair['homologous_log'])<1e-12 and categorical==pair['cellwise_profile_agreement']
    with np.load(ROOT/p['jobs'][0]['key']/'endpoint-occupied.npz') as a, np.load(ROOT/p['jobs'][1]['key']/'endpoint-occupied.npz') as b:
        assert float(abs(a['occupied']-b['occupied']).max())==pair['endpoint_field_error']
    review_record=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),review_integrity_passed=True,
        scientific_acceptance=False,coordinator_state=read(ROOT/'status.json')['state'],
        reason='All four registered Radau/BDF comparisons fail 1e-5; no change to gates or scientific scope.',
        scope='Saved-file hashes, reported observations, birth maps/budgets and native reference comparisons independently checked; no new trajectory, force rerun or solver integration.',
        independent_histories=[1201],branch='control',paths=paths,timestep_pair=pair,
        threshold_disagreements=differences,reference_comparisons=reference_comparisons,
        protocol_pins_verified=len(p['pinned_sha256']),verified_files=len(pins),pinned_sha256=pins,
        script_sha256=sha(__file__))
    (OUT/'review.json').write_text(json.dumps(review_record,indent=2)+'\n')
    (REPO/'docs/fresh_regulatory_pilot_assessment.json').write_text(json.dumps(review_record,indent=2)+'\n')
    print(json.dumps(dict(review_integrity_passed=True,scientific_acceptance=False,verified_files=len(pins),
                         paths=paths,threshold_disagreements=differences,reference_comparisons=reference_comparisons),indent=2))


if __name__ == '__main__':
    review()
