"""Read-only review of the interrupted 32-to-64 pilot; no GPU or run writes.

Reconstruct partial observations separately from completed controls. Missing
trajectories, independent references and checkpoint replay remain missing gates.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
STAGE = REPO / 'archive/study-runs/2026-11-04-whole-generation'
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-formation-h1203')
sys.path[:0] = [str(STAGE), str(REPO)]
spec = importlib.util.spec_from_file_location('saved_audit', STAGE/'audit.py')
A = importlib.util.module_from_spec(spec)
spec.loader.exec_module(A)
from embryo.regulatory_checkpoint import unpack_regulation, unpack_native


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def scalar(value):
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


pins = {}


def verify(path, expected=None):
    path = str(path)
    actual = sha(path)
    if expected is not None:
        assert actual == expected, path
    pins[path] = actual


def partial_audit(folder, chemistry, limits):
    h = read(folder/'history.json')
    events = read(folder/'events.json')
    mechanical = read(folder/'mechanical-events.json')
    classify = A.classifier(chemistry)
    np.testing.assert_allclose([r['time'] for r in h], np.arange(len(h))*.15, rtol=0, atol=1e-12)
    assert len(h) == 136 and len(events) == len(mechanical) == 60
    ligand = np.array(h[0]['paths']['2']['amounts'])[0, 2].sum()
    errors = dict(budget=0., substep=0., event=0., transport=0.)
    for row in h:
        v = np.array(row['volumes']); g = np.array(row['conductance'])
        y = np.array(row['paths']['2']['concentrations'])[0]
        assert np.isfinite(y).all() and np.all(y > 0) and np.all(v > 0)
        np.testing.assert_array_equal(g, g.T)
        assert connected_components(g > 0, directed=False, return_labels=False) == 1
        assert all(n == 1 for n in row['nondividing_components']) and row['boundary_occupancy'] < .01
        delta = (g-np.diag(g.sum(1)))/v[:, None]
        np.testing.assert_allclose(delta, row['delta'], rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(np.linalg.eigvalsh(-delta*np.sqrt(v[:, None]/v[None, :])), row['transport_spectrum'], rtol=1e-10, atol=1e-12)
        errors['transport'] = max(errors['transport'], float(abs(delta.sum(1)).max()), float(abs(v@delta).max()))
        assert abs(np.log(y[0]).std()-row['log_N_sd']) < 1e-12
        z = np.log(y[0]); z -= z.mean(); parents = np.array(row['parents'])
        for key, graph in [('moran', g), ('moran_without_sisters', g*(parents[:, None] != parents[None, :]))]:
            den = graph.sum()*(z@z)
            if den > 1e-24:
                assert abs(len(z)*(z@graph@z)/den-row[key]) < 1e-11
            else:
                assert row[key] is None
        for threshold, labels in row['profiles'].items():
            np.testing.assert_array_equal(classify(y, threshold), labels)
        for path in row['paths'].values():
            amounts = np.array(path['amounts'])[0]
            np.testing.assert_allclose(amounts/np.stack((v, v, chemistry['eta']*v)), np.array(path['concentrations'])[0], rtol=1e-13, atol=1e-13)
            prod, bulk, uptake = np.array(path['budget'])[0]
            residual = abs(amounts[2].sum()-ligand-prod+bulk+uptake)/max(1., ligand, abs(prod), abs(bulk)+abs(uptake))
            errors['budget'] = max(errors['budget'], float(residual))
        errors['substep'] = max(errors['substep'], A.R.logerr(np.array(row['paths']['1']['concentrations'])[0], y))
    for event, m in zip(events, mechanical):
        assert event['time'] == m['time'] and event['parent'] == m['parent']
        transfer = np.array(event['transfer'])
        np.testing.assert_array_equal(transfer, A.R.REF.transfer(m))
        np.testing.assert_allclose(transfer.sum(0), 1., rtol=0, atol=1e-14)
        assert np.all(transfer >= 0) and m['daughter_components'] == [1, 1]
        assert m['neck'] <= .15 and m['overlap'] <= .002 and .1 < m['fraction'] < .9
        for name, bound in [('amount_relative_jump', 2e-14), ('target_relative_jump', 2e-14), ('volume_relative_jump', 1e-6), ('effective_occupancy_absolute_jump', 1e-14)]:
            assert m[name] <= bound
        for cap in ('q', 'u'):
            np.testing.assert_allclose(transfer@np.array(event[cap+'_before']), event[cap+'_after'], rtol=0, atol=1e-13)
        for path in event['paths'].values():
            before, after = np.array(path['before'])[0], np.array(path['after'])[0]
            np.testing.assert_allclose(before@transfer.T, after, rtol=1e-13, atol=1e-13)
            errors['event'] = max(errors['event'], float((abs(before.sum(1)-after.sum(1))/np.maximum(1., abs(before.sum(1)))).max()))
        for side in ('before', 'after'):
            errors['substep'] = max(errors['substep'], A.R.logerr(np.array(event['paths']['1'][side]), np.array(event['paths']['2'][side])))
    assert errors['budget'] < limits['continuous_budget'] and errors['event'] < limits['event_budget']
    assert errors['substep'] < limits['chemistry_substep_log'] and errors['transport'] < 1e-10
    new = [m for m in mechanical if m['time'] > 16.2]
    assert len(new) == 29 and len({m['parent_address'] for m in new}) == 29
    timing = A.formation(h, mechanical)
    for threshold, interval in timing.items():
        onset, confirmed = interval['first_sustained_onset'], interval['confirmed_at']
        start = next(row for row in h if row['time'] == onset)
        end = next(row for row in h if row['time'] == confirmed)
        interval['onset_during_cytokinesis'] = bool(start['dividing_ids'])
        interval['confirmation_during_cytokinesis'] = bool(end['dividing_ids'])
        interval['new_births_in_sustained_interval'] = sum(onset <= e['time'] <= confirmed for e in new)
    baseline = read(ROOT/'no_division/h1203_no_division_fine/history.json')
    matched = next(r for r in baseline if r['time'] == h[-1]['time'])
    return dict(saved_rows=len(h), last_observation=h[-1]['time'], completed_new_births=len(new),
        last_completed_birth=new[-1]['time'], cells=len(h[-1]['ids']), active_furrows=len(h[-1]['dividing_ids']),
        saved_observation_checks_passed=True, errors=errors, provisional_formation=timing,
        last_log_N_sd=h[-1]['log_N_sd'], last_axis=h[-1]['axis_ratio'],
        axis_relative_to_no_division=h[-1]['axis_ratio']/matched['axis_ratio']-1,
        last_moran_without_sisters=h[-1]['moran_without_sisters'],
        control_moran_without_sisters=matched['moran_without_sisters'],
        scientific_accepted=False, sorting_established=False, biological_identity_established=False)


def inspect_candidate(path):
    """CPU decode and live-fingerprint matching, explicitly not GPU restore/replay."""
    live = read(path.with_suffix('.live.json'))
    with np.load(path, allow_pickle=False) as z:
        r = unpack_regulation(z, 'cpu')
        epochs = unpack_native(z, int(z['native_epoch_count']), r)
        m = json.loads(str(z['metadata']))
        assert r.time == m['time'] == live['time'] and r.ids == z['ids'].tolist()
        assert m['step_number'] == live['step_number'] and m['config'] == live['config']
        for key, expected in live['arrays'].items():
            stored = key if key in z else 'reg_'+key
            x = z[stored]
            assert dict(shape=list(x.shape), dtype=str(x.dtype), sha256=hashlib.sha256(x.tobytes()).hexdigest()) == expected, key
        native = []
        for epoch in epochs:
            h = hashlib.sha256()
            for t, ids, v, g in epoch:
                h.update(np.float64(t).tobytes()); h.update(np.asarray(ids, dtype=np.int64).tobytes())
                h.update(v.tobytes()); h.update(g.tobytes())
            native.append(dict(length=len(epoch), sha256=h.hexdigest()))
        assert native == live['native']
        for key in ('addresses', 'fresh_spec', 'feedback_spec', 'recorded_divisions', 'event_audits'):
            assert json.loads(str(z[key])) == live[key]
        assert json.loads(str(z['proliferation_spec'])) == live['post_spec']
        assert {k:m[k] for k in live['host']} == live['host']
        assert {k:m[k] for k in live['random_states']} == live['random_states']
        rm = json.loads(str(z['reg_metadata']))
        assert dict(time=rm['time'], ids=rm['ids'], c=rm['config'], events=rm['events'], statistics=rm['statistics']) == live['regulation']
        d = json.loads(str(z['diagnostic_state']))
        assert d['dilution_error'] == live['tensor_dilution_error']
        assert {k:d[k] for k in live['diagnostics']} == live['diagnostics']
        verify(path); verify(path.with_suffix('.live.json'))
        return dict(file=str(path), time=m['time'], cells=len(r.ids), native_epochs=len(epochs),
            completed_total_births=len(r.events), active_furrows=len(m['divisions']),
            cpu_schema_and_full_live_fingerprint_match=True, gpu_restore_and_eight_step_probe_completed=False,
            original_force_probe_completed=False, qualified_recovery_checkpoint=False)


def main():
    status = read(ROOT/'status.json'); protocol = read(ROOT/'protocol.json')
    assert status['state'] == 'failed' and not status['passed']
    assert (status['completed_paths'], status['completed_references']) == (2, 8)
    verify(ROOT/'protocol.json', read(ROOT/'launch.json')['protocol_sha256'])
    for report in [protocol, read(ROOT/'source-validation.json'), read(ROOT/'no_division/review.json')]:
        for path, expected in report['pinned_sha256'].items(): verify(path, expected)
    for name in ('status.json', 'launch.json', 'source-validation.json', 'no_division/review.json', 'no_division/original-reproduction.json'):
        verify(ROOT/name)
    assert read(ROOT/'source-validation.json')['passed']
    original = read(ROOT/'no_division/original-reproduction.json'); assert original['passed']
    p = read(ROOT/'no_division/protocol.json'); c = p['config']
    controls = {}; histories = {}
    for job in p['jobs']:
        h, details = A.audit_path(ROOT/'no_division'/job['key'], c['chemistry'], c['limits'], verify)
        histories[job['clock']] = h; controls[job['clock']] = details
    pair = A.clock_pair(histories['fine'], histories['refined'], c['limits'])
    assert pair['passed'] and pair['cell_specific_claims_qualified']
    folder = ROOT/'division/h1203_division_fine'
    for name in ('history.json', 'events.json', 'mechanical-events.json', 'failure.json', 'progress.json'):
        verify(folder/name)
    partial = partial_audit(folder, c['chemistry'], c['limits'])
    candidate = inspect_candidate(folder/'count56.npz')
    assert not (folder/'result.json').exists() and not (folder/'final.npz').exists() and not (folder/'failure.npz').exists()
    assert not (ROOT/'division/h1203_division_refined/result.json').exists()
    assert 'torch.OutOfMemoryError' in read(folder/'failure.json')['error']
    assert 'Missing living addresses' in (STAGE/'run.log').read_text()
    verify(STAGE/'run.log')
    out = dict(reviewed_utc=A.R.now(), study_state='failed', review_integrity_passed=True,
        independent_histories=[1203], new_histories=0, overall_accepted=False, division_accepted=False,
        no_division_accepted=True, controls=controls, independently_recomputed_control_pair=pair,
        original_reproduction_record=original, partial_division=partial, checkpoint_candidate=candidate,
        failure_time=read(folder/'failure.json')['time'], primary_failure='CUDA allocation failure during attempted 61-to-62 birth',
        secondary_failure='Failed-state checkpoint rejected inconsistent living addresses after interrupted birth',
        missing=['completed fine division path', 'refined division path', '8 independent division chemistry references',
                 '12 division solver comparisons', 'serial division checkpoint/force probes', 'division branch audit',
                 'complete generation and delayed daughter outcomes'],
        recovery_launched=False, gpu_executed_by_this_review=False, production_outputs_modified=False,
        pins_verified=len(pins), pinned_bytes=sum(Path(p).stat().st_size for p in pins), pinned_sha256=pins,
        script_sha256=sha(__file__))
    (HERE/'review.json').write_text(json.dumps(out, indent=2, allow_nan=False, default=scalar)+'\n')
    print(json.dumps({k:out[k] for k in ('study_state','overall_accepted','no_division_accepted','pins_verified','pinned_bytes')}))
    print(json.dumps(partial, indent=2, default=scalar))
    print(json.dumps(candidate, indent=2))


if __name__ == '__main__':
    main()
