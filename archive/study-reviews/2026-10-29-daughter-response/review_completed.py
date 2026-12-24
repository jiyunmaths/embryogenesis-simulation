"""Read-only audit of completed daughter data from the stopped response study.

Recompute saved-array metrics without the production response/evaluation helpers.
Do not rerun integration, modify inputs, or accept the incomplete mother controls.
"""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json

import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[3]
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/daughter-response')
VARIANTS = ('Radau_original', 'BDF_original', 'Radau_tighter', 'BDF_tighter')
THRESHOLDS = ((.15, .85), (.2, .8), (.25, .75))


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def log_error(a, b):
    return float(np.max(np.abs(np.log(a / b))))


def review():
    protocol = read(ROOT / 'protocol.json')
    config = protocol['config']['frozen']
    assessment = read(ROOT / 'daughters/assessment.json')
    verified = {}

    def verify(path, expected):
        path = str(path)
        actual = verified.get(path)
        if actual is None:
            actual = digest(path)
            verified[path] = actual
        assert actual == expected, ('changed file', path)

    for path, expected in protocol['pinned_sha256'].items():
        verify(path, expected)
    verify(ROOT / 'protocol.json', read(ROOT / 'launch.json')['protocol_sha256'])
    print('Verified', len(protocol['pinned_sha256']), 'source/input pins', flush=True)
    snapshots = {(b, c): read(ROOT / 'snapshots' / f'daughters_{b}_{c}.json')
                 for b in ('control', 'combined') for c in ('fine', 'refined')}
    c = protocol['chemistry']
    uniform_n = brentq(lambda x: c['alpha'] / (1 + (x*x / (c['K']**2*(1+x*x)))**2) - x,
                      1e-12, c['alpha'])
    uniform_g = uniform_n / (1 + uniform_n**2)
    maximum_n = c['alpha'] / (1 + (2*c['K'])**-4)

    def classify(y, low, high):
        n, g = y[..., 0, :], y[..., 1, :]
        return np.where((n > high*maximum_n) & (g < uniform_g), 1,
                        np.where((n < low*maximum_n) & (g > uniform_g), -1, 0))

    data, records = {}, {}
    solver_max = budget_max = 0.
    expected_times = np.linspace(0, config['duration'], round(config['duration']/config['interval'])+1)
    for record in assessment['records']:
        key = tuple(record[k] for k in ('branch', 'clock', 'recipient', 'state', 'pulse'))
        assert key not in records
        records[key] = record
        assert read(ROOT/'daughters'/f"{record['key']}.json") == record
        verify(record['file'], record['sha256'])
        snapshot_path = ROOT/'snapshots'/f'daughters_{key[0]}_{key[1]}.json'
        verify(snapshot_path, record['snapshot_sha256'])
        with np.load(record['file'], allow_pickle=False) as z:
            arrays = {name: z[name] for name in z.files}
        data[key] = arrays
        assert np.array_equal(arrays['times'], expected_times)
        s = snapshots[key[:2]]
        volume = np.asarray(s['volumes'])
        original = np.asarray(s['amounts'])
        effective = np.asarray(np.asarray(s['raw_amounts'], dtype=np.longdouble)
                               - np.asarray(s['correction'], dtype=np.longdouble), dtype=float)
        assert np.array_equal(original, effective)
        ancestry = [tuple(x) for x in s['ancestry']]
        target, donor = record['target'], record['donor']
        assert ancestry[target] == (protocol['selected'][key[2]]['mother'], 0)
        other = 'G_high' if key[2] == 'N_high' else 'N_high'
        assert ancestry[donor] == (protocol['selected'][other]['mother'], 0)
        initial = original.copy()
        if key[3] == 'crossed':
            initial[:2, target] = original[:2, donor]/volume[donor]*volume[target]
        dose = key[4]*config['pulse_fraction']*original[2, target]
        initial[2, target] += dose
        scale = np.stack((volume, volume, c['eta']*volume))
        for variant in VARIANTS:
            y, budget = arrays[variant], arrays[variant+'_budgets']
            assert y.shape == (len(expected_times), 3, 32)
            assert np.isfinite(y).all() and (y > 0).all()
            np.testing.assert_allclose(y[0], initial/scale, rtol=2e-15, atol=0)
            metadata = record['results'][variant]
            assert metadata['change']['ligand_dose'] == dose
            ligand = (y[:, 2]*scale[2]).sum(1)
            production, bulk, uptake = budget.T
            residual = ligand-original[2].sum()-dose-production+bulk+uptake
            denominator = np.maximum(1., np.maximum(original[2].sum(),
                                     np.maximum(abs(production), abs(bulk)+abs(uptake))))
            error = float(np.max(abs(residual)/denominator))
            budget_max = max(budget_max, error)
            assert error < config['limits']['budget']
            for low, high in THRESHOLDS:
                assert classify(y[-1], low, high).tolist() == metadata['profiles'][f'{low:g}/{high:g}']
        pairs = ((0, 1), (2, 3), (0, 2), (1, 3))
        error = max(log_error(arrays[VARIANTS[a]], arrays[VARIANTS[b]]) for a, b in pairs)
        assert error == record['solver_tolerance_log']
        solver_max = max(solver_max, error)
    expected = {(b, clock, recipient, state, pulse)
                for b in ('control', 'combined') for clock in ('fine', 'refined')
                for recipient in ('N_high', 'G_high') for state in ('native', 'sham', 'crossed')
                for pulse in (-1, 0, 1)}
    assert set(data) == expected
    for b, clock, recipient, state, pulse in expected:
        if state == 'sham':
            for name, value in data[b, clock, recipient, state, pulse].items():
                assert np.array_equal(value, data[b, clock, recipient, 'native', pulse][name])

    clock_max = 0.
    retention = []
    for b in ('control', 'combined'):
        orders = {clock: sorted(range(32), key=lambda i: snapshots[b, clock]['ancestry'][i])
                  for clock in ('fine', 'refined')}
        assert [snapshots[b, 'fine']['ancestry'][i] for i in orders['fine']] == [
            snapshots[b, 'refined']['ancestry'][i] for i in orders['refined']]
        for recipient in ('N_high', 'G_high'):
            for state in ('native', 'sham', 'crossed'):
                for pulse in (-1, 0, 1):
                    for variant in VARIANTS:
                        fine = data[b, 'fine', recipient, state, pulse][variant][..., orders['fine']]
                        refined = data[b, 'refined', recipient, state, pulse][variant][..., orders['refined']]
                        clock_max = max(clock_max, log_error(fine, refined))
                        for low, high in THRESHOLDS:
                            np.testing.assert_array_equal(classify(fine[-1], low, high), classify(refined[-1], low, high))
            for clock in ('fine', 'refined'):
                key = b, clock, recipient, 'crossed', 0
                target = records[key]['target']
                donor_label = -1 if recipient == 'N_high' else 1
                retained = all(np.all(classify(data[key][variant], low, high)[:, target] == donor_label)
                               for variant in VARIANTS for low, high in THRESHOLDS)
                retention.append(dict(branch=b, clock=clock, recipient=recipient,
                                      donor_class_retained_all_saved_times=bool(retained)))
    assert solver_max == assessment['solver_tolerance_log']
    assert clock_max == assessment['source_clock_log']

    effects = []
    early = expected_times <= config['early_window']+1e-12
    for reported in assessment['effects']:
        b, recipient, pulse = (reported[k] for k in ('branch', 'recipient', 'pulse'))
        scores = {}
        for clock in ('fine', 'refined'):
            for state in ('native', 'crossed'):
                target = records[b, clock, recipient, state, pulse]['target']
                for variant in VARIANTS:
                    y = data[b, clock, recipient, state, pulse][variant]
                    baseline = data[b, clock, recipient, state, 0][variant]
                    delta = np.log(y[:, :2, target]/baseline[:, :2, target])
                    score = float(trapezoid(delta[early, 0]-delta[early, 1], expected_times[early]) / config['early_window'])
                    scores[clock, state, variant] = score
        differences = {(clock, variant): scores[clock, 'crossed', variant]-scores[clock, 'native', variant]
                       for clock in ('fine', 'refined') for variant in VARIANTS}
        fine, refined = (differences[clock, 'Radau_tighter'] for clock in ('fine', 'refined'))
        numerical = max(abs(value-differences[clock, 'Radau_tighter'])
                        for (clock, variant), value in differences.items())
        bound = max(config['effect_floor'], config['numerical_factor']*max(numerical, abs(fine-refined)))
        resolved = fine*refined > 0 and min(abs(fine), abs(refined)) > bound
        for name, value in dict(fine=fine, refined=refined, numerical_error=numerical,
                                clock_discrepancy=abs(fine-refined), resolution_bound=bound, resolved=resolved).items():
            assert value == reported[name], (name, value, reported[name])
        effects.append(reported)

    controls = []
    for job in protocol['jobs']:
        folder = ROOT/job['key']
        if not (folder/'result.json').exists():
            controls.append(dict(job=job['key'], status='not_started'))
            continue
        result = read(folder/'result.json')
        for name, expected_hash in result['files'].items():
            verify(folder/name, expected_hash)
        history = read(folder/'history.json')
        assert len(history) == 161 and history[0]['time'] == 258 and history[-1]['time'] == 270
        assert all(row['ids'] == history[0]['ids'] and len(row['ids']) == 16 for row in history)
        assert read(folder/'events.json') == read(folder/'mechanical-events.json') == []
        controls.append(dict(job=job['key'], status='simulation_complete_reference_pending',
                             recorded_checks=result['checks'], observations=len(history)))

    failure = read(ROOT/'failure.json')
    assert 'PicklingError' in failure['error'] and 'response_amount_audit' in failure['error']
    assert read(ROOT/'status.json')['state'] == 'failed'
    assert not (ROOT/'assessment.json').exists() and not (ROOT/'mothers').exists()
    output = dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),
        scope='Completed daughter screen and stored control outputs only; full experiment incomplete',
        data_review_passed=True, whole_experiment_accepted=False, run_status='failed',
        failure_utc=failure['updated_utc'], source_pins=len(protocol['pinned_sha256']),
        verified_hashes=verified, independent_histories=[1101], new_histories=0,
        daughter_cases=len(data), daughter_integrations=4*len(data),
        solver_tolerance_log=solver_max, source_clock_log=clock_max,
        recomputed_sampled_budget_residual=budget_max, native_shams_exact=True,
        endpoint_profiles_recomputed=True, effects=effects,
        crossed_unpulsed_retention=retention, controls=controls,
        limitations=['No mother response screen or completed mother/daughter comparison.',
                     'Control reference solvers did not run; combined no-division paths not started.',
                     'Saved-array review cannot recheck positivity at unsaved internal solver states.',
                     'Frozen geometry; evolving finite chemistry; one reused history and selected families.'])
    destination = REPO/'docs/daughter_response_review.json'
    destination.write_text(json.dumps(output, indent=2)+'\n')
    print(json.dumps({k: v for k, v in output.items() if k != 'verified_hashes'}, indent=2))


if __name__ == '__main__':
    review()
