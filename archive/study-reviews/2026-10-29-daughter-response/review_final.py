"""Read-only final saved-array review; no new integration or changed protocol."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json

import numpy as np
from scipy.integrate import trapezoid

REPO = Path(__file__).resolve().parents[3]
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/daughter-response/worker-recovery')
VARIANTS = ('Radau_original', 'BDF_original', 'Radau_tighter', 'BDF_tighter')
THRESHOLDS = ((.15, .85), (.2, .8), (.25, .75))


def read(path):
    return json.loads(Path(path).read_text())


def logerr(x, y):
    return float(abs(np.log(x/y)).max())


def audit():
    verified = {}

    def verify(path, expected):
        path = Path(path).resolve()
        if str(path) not in verified:
            with path.open('rb') as f:
                verified[str(path)] = hashlib.file_digest(f, 'sha256').hexdigest()
        assert verified[str(path)] == expected, path

    p = read(ROOT/'protocol.json'); c = p['config']['frozen']
    assessment = read(ROOT/'assessment.json'); status = read(ROOT/'status.json')
    assert status['state'] == 'complete' and status['passed'] and assessment['complete'] and assessment['passed']
    verify(ROOT/'protocol.json', assessment['protocol_sha256'])
    assert assessment['protocol_sha256'] == read(ROOT/'launch.json')['protocol_sha256']
    for path, digest in p['pinned_sha256'].items(): verify(path, digest)
    for relative, source in p['recovery']['reused_files'].items():
        assert (ROOT/relative).is_symlink() and (ROOT/relative).resolve() == Path(source).resolve()
    print('All', len(p['pinned_sha256']), 'protocol pins verified', flush=True)
    ns = p['jobs'][0]['feedback']['n_star']; chemistry = p['chemistry']
    assert abs(chemistry['alpha']/(1+(ns*ns/(chemistry['K']**2*(1+ns*ns)))**2)-ns) < 1e-12
    gs = ns/(1+ns*ns); xmax = chemistry['alpha']/(1+(2*chemistry['K'])**-4)

    def labels(y, lo, hi):
        n, g = y[..., 0, :], y[..., 1, :]
        return np.where((n > hi*xmax)&(g < gs), 1, np.where((n < lo*xmax)&(g > gs), -1, 0))

    def check_effect(differences, reported):
        fine, refined = [differences[clock, 'Radau_tighter'] for clock in ('fine', 'refined')]
        error = max(abs(v-differences[clock, 'Radau_tighter']) for (clock, variant), v in differences.items())
        bound = max(c['effect_floor'], c['numerical_factor']*max(error, abs(fine-refined)))
        computed = dict(fine=fine, refined=refined, numerical_error=error, clock_discrepancy=abs(fine-refined),
                        resolution_bound=bound, resolved=bool(fine*refined > 0 and min(abs(fine), abs(refined)) > bound))
        assert all(reported[k] == value for k, value in computed.items()), (reported, computed)

    stages, all_scores = {}, {}
    for stage, count, side in (('daughters', 32, 0), ('mothers', 16, -1)):
        original = read(ROOT/stage/'assessment.json'); data, records = {}, {}
        snapshots = {(b, clock):read(ROOT/'snapshots'/f'{stage}_{b}_{clock}.json')
                     for b in ('control', 'combined') for clock in ('fine', 'refined')}
        maximum_solver = maximum_budget = 0.
        for r in original['records']:
            key = tuple(r[k] for k in ('branch', 'clock', 'recipient', 'state', 'pulse'))
            assert key not in records and r['passed']
            records[key] = r
            assert read(ROOT/stage/f"{r['key']}.json") == r
            verify(r['file'], r['sha256'])
            verify(ROOT/'snapshots'/f'{stage}_{key[0]}_{key[1]}.json', r['snapshot_sha256'])
            with np.load(r['file'], allow_pickle=False) as z: data[key] = {k:z[k] for k in z.files}
            z = data[key]; s = snapshots[key[:2]]; v = np.array(s['volumes'])
            scale = np.stack((v, v, chemistry['eta']*v)); before = np.array(s['amounts'])
            effective = np.asarray(np.array(s['raw_amounts'], dtype=np.longdouble)-np.array(s['correction'], dtype=np.longdouble), dtype=float)
            np.testing.assert_array_equal(before, effective)
            np.testing.assert_array_equal(z['times'], np.linspace(0, c['duration'], round(c['duration']/c['interval'])+1))
            target, donor = r['target'], r['donor']
            assert s['ancestry'][target] == [p['selected'][key[2]]['mother'], side]
            other = 'G_high' if key[2] == 'N_high' else 'N_high'
            assert s['ancestry'][donor] == [p['selected'][other]['mother'], side]
            start = before.copy()
            if key[3] == 'crossed': start[:2, target] = before[:2, donor]/v[donor]*v[target]
            dose = key[4]*c['pulse_fraction']*before[2, target]; start[2, target] += dose
            for variant in VARIANTS:
                y = z[variant]; metadata = r['results'][variant]
                assert y.shape == (481, 3, count) and np.isfinite(y).all() and np.all(y > 0)
                np.testing.assert_allclose(y[0], start/scale, rtol=2e-15, atol=0)
                assert metadata['change']['ligand_dose'] == dose
                production, bulk, uptake = z[variant+'_budgets'].T
                residual = (y[:, 2]*scale[2]).sum(1)-before[2].sum()-dose-production+bulk+uptake
                denominator = np.maximum(1., np.maximum(before[2].sum(), np.maximum(abs(production), abs(bulk)+abs(uptake))))
                maximum_budget = max(maximum_budget, float((abs(residual)/denominator).max()))
                for lo, hi in THRESHOLDS:
                    assert labels(y[-1], lo, hi).tolist() == metadata['profiles'][f'{lo:g}/{hi:g}']
            err = max(logerr(z[VARIANTS[a]], z[VARIANTS[b]]) for a, b in ((0, 1), (2, 3), (0, 2), (1, 3)))
            assert err == r['solver_tolerance_log']; maximum_solver = max(maximum_solver, err)
        expected = {(b, clock, rec, state, pulse) for b in ('control', 'combined') for clock in ('fine', 'refined')
                    for rec in ('N_high', 'G_high') for state in ('native', 'sham', 'crossed') for pulse in (-1, 0, 1)}
        assert set(data) == expected
        maximum_clock = 0.; retention = []
        for b, clock, rec, state, pulse in sorted(expected):
            z = data[b, clock, rec, state, pulse]; target = records[b, clock, rec, state, pulse]['target']
            orders = {cl:sorted(range(count), key=lambda i:snapshots[b, cl]['ancestry'][i]) for cl in ('fine', 'refined')}
            assert [snapshots[b, 'fine']['ancestry'][i] for i in orders['fine']] == [snapshots[b, 'refined']['ancestry'][i] for i in orders['refined']]
            for variant in VARIANTS:
                if state == 'sham':
                    for name in (variant, variant+'_budgets'):
                        np.testing.assert_array_equal(z[name], data[b, clock, rec, 'native', pulse][name])
                a, other = [data[b, cl, rec, state, pulse][variant][..., orders[cl]] for cl in ('fine', 'refined')]
                maximum_clock = max(maximum_clock, logerr(a, other))
                for lo, hi in THRESHOLDS: np.testing.assert_array_equal(labels(a[-1], lo, hi), labels(other[-1], lo, hi))
                if pulse:
                    delta = np.log(z[variant][:, :2, target]/data[b, clock, rec, state, 0][variant][:, :2, target])
                    early = z['times'] <= c['early_window']+1e-12
                    score = float(trapezoid(delta[early, 0]-delta[early, 1], z['times'][early])/c['early_window'])
                    all_scores[stage, b, clock, rec, state, pulse, variant] = score
            if state == 'crossed' and pulse == 0:
                expected_label = -1 if rec == 'N_high' else 1
                profiles = {}
                for lo, hi in THRESHOLDS:
                    ls = [labels(z[variant], lo, hi)[:, target] for variant in VARIANTS]
                    for value in ls[1:]: np.testing.assert_array_equal(ls[0], value)
                    profiles[f'{lo:g}/{hi:g}'] = dict(endpoint=int(ls[0][-1]), donor_retained_all_samples=bool(np.all(ls[0] == expected_label)))
                retention.append(dict(branch=b, clock=clock, recipient=rec, profiles=profiles,
                    initial_NG=z['Radau_tighter'][0, :2, target].tolist(), endpoint_NG=z['Radau_tighter'][-1, :2, target].tolist()))
        for reported in original['responses']:
            key = (stage,)+tuple(reported[k] for k in ('branch', 'clock', 'recipient', 'state', 'pulse', 'variant'))
            assert all_scores[key] == reported['score']
        for e in original['effects']:
            differences = {(clock, variant):all_scores[stage, e['branch'], clock, e['recipient'], 'crossed', e['pulse'], variant]
                            - all_scores[stage, e['branch'], clock, e['recipient'], 'native', e['pulse'], variant]
                           for clock in ('fine', 'refined') for variant in VARIANTS}
            check_effect(differences, e)
        assert maximum_solver == original['solver_tolerance_log'] < c['limits']['solver_log']
        assert maximum_clock == original['source_clock_log'] < c['limits']['source_clock_log']
        assert maximum_budget < c['limits']['budget']
        stages[stage] = dict(cases=len(data), integrations=len(data)*4, solver_log=maximum_solver,
            source_clock_log=maximum_clock, sampled_budget=maximum_budget, native_shams_exact=True,
            endpoint_labels_recomputed=True, effects=original['effects'], crossed_retention=retention)
        print('Recomputed', stage, 'screen', flush=True)
    for e in assessment['native_daughter_minus_mother']:
        difference = {(clock, variant):all_scores['daughters', e['branch'], clock, e['recipient'], 'native', e['pulse'], variant]
                      - all_scores['mothers', e['branch'], clock, e['recipient'], 'native', e['pulse'], variant]
                      for clock in ('fine', 'refined') for variant in VARIANTS}
        check_effect(difference, e)

    controls = []
    for job in p['jobs']:
        folder = ROOT/job['key']; result = read(folder/'result.json')
        assert result['passed'] and all(result['checks'].values())
        for name, digest in result['files'].items(): verify(folder/name, digest)
        h = read(folder/'history.json')
        assert len(h) == 161 and h[0]['time'] == 258 and h[-1]['time'] == 270
        assert read(folder/'events.json') == read(folder/'mechanical-events.json') == []
        for row in h:
            assert len(row['ids']) == 16 and row['ids'] == h[0]['ids'] and row['dividing_ids'] == []
            assert row['nondividing_components'] == [1]*16 and row['boundary_occupancy'] < p['physical_limits']['boundary_max']
            assert np.linalg.norm(row['polarity'], axis=1).max() <= 1+1e-12
            v = np.array(row['volumes']); delta = np.array(row['delta'])
            assert max(abs(delta.sum(1)).max(), abs(v@delta).max(), abs(v[:, None]*delta-(v[:, None]*delta).T).max()) <= 1e-10
        controls.append(dict(job=job['key'], observations=len(h), passed=True,
                             substep_log=result['substep_log'], online_budget=result['budget_error']))
    references = []
    for branch in ('control', 'combined'):
        group = f'no_division_{branch}'; ref = read(ROOT/'pairs'/f'{group}_reference.json')
        pair = read(ROOT/'pairs'/f'{group}.json')
        assert pair['passed'] and all(pair['checks'].values()) and ref['passed']
        for key, limit in p['pair_limits'].items(): assert pair['errors'][key] <= limit
        for case in ref['cases']:
            assert case['passed']
            native = {}
            for result in case['results']:
                assert result['passed'] and all(result['checks'].values())
                verify(result['native_file'], result['native_sha256'])
                verify(Path(result['native_file']).with_suffix('.json'), result['samples_sha256'])
                with np.load(result['native_file']) as z: native[result['method']] = dict(z)
            a, b = native['Radau'], native['BDF']
            assert logerr(a['amount_states_0'][:, :-3], b['amount_states_0'][:, :-3]) == case['solver_log']
        for r in ref['refinement']:
            base = ROOT/r['job']/'reference'
            with np.load(base/f"{r['preparation']}_original"/f"{r['method']}.npz") as a, np.load(base/f"{r['preparation']}_tighter"/f"{r['method']}.npz") as b:
                assert logerr(a['amount_states_0'][:, :-3], b['amount_states_0'][:, :-3]) == r['max_log']
            assert r['passed'] and r['max_log'] < p['chemistry_limits']['solver_log']
        references.append(dict(branch=branch, pair=pair, solver_log=max(r['solver_log'] for r in ref['cases']),
            tolerance_log=max(r['max_log'] for r in ref['refinement']),
            online_reference_log=max(s['online_log']['two'] for r in ref['cases'] for s in r['results'])))
    result = dict(passed=True, complete=True, reviewed_utc=datetime.now(timezone.utc).isoformat(),
        protocol_sha256=assessment['protocol_sha256'], pinned_files=len(p['pinned_sha256']), verified_hashes=verified,
        independent_histories=[1101], new_histories=0, recovery_seconds=status['seconds'],
        stages=stages, native_daughter_minus_mother=assessment['native_daughter_minus_mother'],
        controls=controls, references=references,
        scope='Saved-array review; no new integration. Internal adaptive states and exact GPU restart checks rely on execution records.')
    (REPO/'docs/daughter_response_final_review.json').write_text(json.dumps(result, indent=2)+'\n')
    print('Accepted bounded completed study;', len(verified), 'unique file hashes verified', flush=True)


if __name__ == '__main__':
    audit()
