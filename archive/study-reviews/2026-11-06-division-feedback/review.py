"""Recover report serialization and independently reconstruct the factorial result.

All production sources, arrays, protocols, status and failure logs stay intact.
The registered audit is executed unchanged with an explicitly scoped JSON writer.
Only report reads are redirected for its registered final assessment; the
aliases and original reporting failure are preserved in the final record.
"""
from copy import deepcopy
from datetime import datetime, timezone
import importlib.util
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
STAGE = REPO/'archive/study-runs/2026-11-05-division-feedback'
sys.path.insert(0, str(REPO))


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def plain(value):
    if isinstance(value, np.generic): return plain(value.item())
    if isinstance(value, dict): return {k: plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [plain(v) for v in value]
    return value


def write(path, value):
    path = Path(path)
    if path.exists(): raise FileExistsError('Preserve prior report: '+str(path))
    with path.open('x') as stream: stream.write(json.dumps(plain(value), indent=2, allow_nan=False)+'\n')


def family_value(row, entry, concentration=None):
    """Independent grouped sums, without production transfer/matrix helpers."""
    addresses = sorted(entry['addresses']); n = len(addresses)
    assert n == 32 and len(row['addresses']) in (32, 64)
    groups = [[i for i, a in enumerate(row['addresses']) if a == m or a[:-1] == m] for m in addresses]
    expected = 2 if len(row['addresses']) == 64 else 1
    assert all(len(indices) == expected for indices in groups)
    v = np.array(row['volumes']); c = np.array(row['paths']['2']['concentrations'])[0, 0] if concentration is None else np.asarray(concentration)
    family = np.array([np.sum(v[g]*c[g])/np.sum(v[g]) for g in groups])
    graph = np.asarray(row['conductance']); parent = dict(zip(entry['addresses'], entry['parents']))
    weights = np.zeros((n, n))
    for i, a in enumerate(addresses):
        for j, b in enumerate(addresses):
            if i != j and parent[a] != parent[b]: weights[i, j] = graph[np.ix_(groups[i], groups[j])].sum()
    z = np.log(family); z -= z.mean(); den = weights.sum()*np.dot(z, z)
    return None if den <= 1e-24 else float(n*np.sum(weights*z[:, None]*z[None, :])/den)


def field_axis(folder, config):
    with np.load(folder/'endpoint-occupied.npz') as data: weights = np.minimum(data['occupied'], 1.).astype(float)
    n = config['grid']; axis = (np.arange(n)+.5)*(2*config['extent']/n)-config['extent']
    xyz = np.array(np.meshgrid(axis, axis, axis, indexing='ij')).reshape(3, -1)
    w = weights.ravel(); center = xyz@w/w.sum()
    cov = (xyz*w)@xyz.T/w.sum()-np.outer(center, center)
    ev = np.linalg.eigvalsh(cov)
    return float(np.sqrt(ev[-1]/max(ev[0], 1e-12)))


def reconstruct(S, read, sha, registered, reviews):
    p = read(S.ROOT/'protocol.json'); values = {}; errors = {}; secondary = {}; pins = {}
    for clock in ('fine', 'refined'):
        entry = read(S.ENTRY/clock/'history.json')[-1]
        values[clock] = {}; errors[clock] = {}; secondary[clock] = {}
        for feedback in ('on', 'off'):
            for branch in ('no_division', 'division'):
                root = (S.ON_BASE if branch == 'no_division' else S.ON_ROOT/'division') if feedback == 'on' else S.ROOT/branch
                folder = root/f'h1202_{branch}_{clock}'; h = read(folder/'history.json'); endpoint = h[-1]
                reviewed = read(root/'review.json') if feedback == 'on' else reviews[branch]
                assert sha(folder/'history.json') == reviewed['pinned_sha256'][str(folder/'history.json')]
                arm = feedback+'_'+branch; values[clock][arm] = family_value(endpoint, entry)
                target = registered['primary_values'][clock][arm]
                assert abs(values[clock][arm]-target) < 1e-12
                estimates = []
                rp = read(root/'references/protocol.json')
                for ref in [j for j in rp['jobs'] if j['source'] == folder.name]:
                    f = root/'references'/ref['key']/'samples.json'; samples = read(f)
                    final = [r for r in samples if r['time'] == 24. and r['ids'] == endpoint['ids']]
                    assert final and all(r == final[0] for r in final)
                    estimates.append(family_value(endpoint, entry, np.array(final[0]['concentrations'])[0]))
                    pins[str(f)] = sha(f)
                assert len(estimates) == 4
                errors[clock][arm] = max(abs(x-values[clock][arm]) for x in estimates)
                assert abs(errors[clock][arm]-registered['reference_metric_errors'][clock][arm]) < 1e-12
                config = read(root/'protocol.json')['jobs'][0]['mechanical_config']
                axis = field_axis(folder, config); assert abs(axis-endpoint['axis_ratio']) < 1e-10
                result = read(folder/'result.json'); events = read(folder/'mechanical-events.json')
                final_classes = {t: dict(zip(endpoint['addresses'], endpoint['profiles'][t])) for t in endpoint['profiles']}
                secondary[clock][arm] = dict(axis=axis, cells=len(endpoint['ids']), formation=result['formation'],
                    final_classes=final_classes, log_N_sd=endpoint['log_N_sd'], conductance_sum=float(np.sum(endpoint['conductance'])),
                    moran_all=endpoint['moran'], moran_without_immediate_sisters=endpoint['moran_without_sisters'],
                    last_birth=events[-1]['time'], new_births=sum(e['time']>16.2 for e in events))
                for f in (folder/'history.json', folder/'endpoint-occupied.npz', folder/'result.json', folder/'mechanical-events.json'):
                    pins[str(f)] = sha(f)
    contrasts = {clock: (v['on_division']-v['on_no_division'])-(v['off_division']-v['off_no_division']) for clock, v in values.items()}
    time_error = sum(abs(values['fine'][a]-values['refined'][a]) for a in values['fine'])
    solver_error = max(sum(v.values()) for v in errors.values())
    threshold = max(.01, 5*max(time_error, solver_error))
    assert all(abs(contrasts[c]-registered['primary_interaction'][c]) < 1e-12 for c in contrasts)
    assert abs(threshold-registered['primary_threshold']) < 1e-12
    assert registered['primary_resolved'] == (contrasts['fine']*contrasts['refined'] > 0 and min(abs(x) for x in contrasts.values()) > threshold)
    mismatch = {}
    for clock in secondary:
        mismatch[clock] = {}
        for branch in ('division', 'no_division'):
            a, b = [secondary[clock][feedback+'_'+branch]['final_classes'] for feedback in ('on', 'off')]
            assert a.keys() == b.keys()
            mismatch[clock][branch] = {t: [address for address in a[t] if a[t][address] != b[t][address]] for t in a}
    return dict(independent_reconstruction_passed=True, primary_values=values, primary_interaction=contrasts,
        conservative_timestep_uncertainty=time_error, conservative_solver_uncertainty=solver_error,
        primary_threshold=threshold, secondary=secondary, endpoint_feedback_profile_mismatches=mismatch, pinned_sha256=pins)


def main():
    S = load(STAGE/'run.py', 'feedback_review_source'); R = S.R
    old_module = sys.modules.get('run'); sys.modules['run'] = S
    raw_read, raw_sha, raw_write = R.read, R.sha, R.write
    protocol_hash = raw_sha(S.ROOT/'protocol.json'); status_hash = raw_sha(S.ROOT/'status.json')
    status = raw_read(S.ROOT/'status.json')
    assert status['state'] == 'failed' and status['completed_new_paths'] == 4 and status['completed_new_references'] == 16
    assert 'child(\'review\', branch)' in status['error']
    aliases = {S.ROOT/b/name: HERE/(b+'-'+('clock.json' if name == 'pairs/clock.json' else name))
               for b in ('no_division', 'division') for name in ('pairs/clock.json', 'review.json')}
    aliases[S.ROOT/'assessment.json'] = HERE/'registered-assessment.json'
    for destination in aliases.values():
        if destination.exists(): raise FileExistsError(str(destination))
    def report_write(path, value):
        path = Path(path)
        if path not in aliases: raise ValueError('Unexpected report mutation: '+str(path))
        write(aliases[path], value)
    reviews = {}
    try:
        A = load(STAGE/'audit.py', 'registered_feedback_audit')
        R.write = report_write
        for branch in ('no_division', 'division'):
            reviews[branch] = A.review(branch)
            assert reviews[branch]['aggregate_accepted']
        # Redirect only the missing report files. Scientific data and protocols
        # keep their original paths and immutable hashes.
        R.read = lambda path: raw_read(aliases.get(Path(path), Path(path)))
        R.sha = lambda path: raw_sha(aliases.get(Path(path), Path(path)))
        P = load(STAGE/'assessment.py', 'registered_feedback_assessment'); P.write = report_write
        P.main()
    finally:
        R.read, R.sha, R.write = raw_read, raw_sha, raw_write
        if old_module is None: sys.modules.pop('run', None)
        else: sys.modules['run'] = old_module
    registered = raw_read(HERE/'registered-assessment.json')
    independent = reconstruct(S, raw_read, raw_sha, registered, reviews)
    assert raw_sha(S.ROOT/'protocol.json') == protocol_hash and raw_sha(S.ROOT/'status.json') == status_hash
    pins = {str(aliases.get(Path(f), Path(f))): digest for f, digest in registered['pinned_sha256'].items()}
    pins.update(independent['pinned_sha256'])
    files = [HERE/'registered-assessment.json', S.ROOT/'protocol.json', S.ROOT/'status.json',
             STAGE/'run.log', STAGE/'audit.py', STAGE/'assessment.py', Path(__file__)]
    pins.update({str(f): raw_sha(f) for f in files})
    for f, digest in pins.items(): assert raw_sha(f) == digest, f
    out = dict(complete=True, aggregate_accepted=True, independent_histories=[1202], new_histories=0,
        primary_resolved=registered['primary_resolved'], decision=registered['decision'],
        registered_assessment=registered, independent_reconstruction=independent,
        production_status_preserved=status, reporting_recovery='NumPy scalars converted to JSON-native values only',
        report_aliases={str(a): str(b) for a, b in aliases.items()}, production_outputs_modified=False,
        numerical_gates_changed=False, protocol_sha256=protocol_hash, pinned_sha256=pins,
        reviewed_utc=datetime.now(timezone.utc).isoformat(), script_sha256=raw_sha(__file__))
    write(HERE/'review.json', out)
    print(json.dumps(dict(complete=True, aggregate_accepted=True, primary=registered['primary_interaction'],
        threshold=registered['primary_threshold'], decision=registered['decision']), indent=2), flush=True)


if __name__ == '__main__': main()
