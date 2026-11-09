"""Independent per-cell Radau audit of shared-optics synthetic inference.

No producer model or inference helper is imported. Every saved score is checked;
each oracle and candidate admitted to either prehistory tube is independently
integrated with separately written equations. This is a numerical/provenance
audit, not a certification that the bounded search finds every feasible state.
"""
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
import hashlib
import json

import numpy as np
from scipy.integrate import solve_ivp


BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
OUT = BASE / 'shared-optics-identifiability-v1'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def close(actual, expected, tolerance, label):
    actual, expected = np.asarray(actual, float), np.asarray(expected, float)
    assert actual.shape == expected.shape, (label, actual.shape, expected.shape)
    assert np.isfinite(actual).all() and np.isfinite(expected).all(), label
    error = float(np.max(np.abs(actual - expected))) if actual.size else 0.
    assert error <= tolerance, (label, error, tolerance)
    return error


def resolve(path):
    path = Path(path)
    return path if path.is_absolute() else OUT / path


def make_independent_path(cfg):
    """Return cached scalar-cell solver, using no producer implementation."""
    p = cfg['parameters']

    @lru_cache(maxsize=None)
    def cell_path(initial, clock, hours):
        def rhs(t, y):
            n, g, f = y
            dn = p['alpha'] / (1. + (f * g / p['K'] ** 2) ** 2) - n
            dg = (f / (1. + n * n) - g) / p['tau_g']
            df = (n - f) / p['tau_f']
            return clock * np.array([dn, dg, df])

        hours = np.asarray(hours, float)
        assert len(hours) and np.all(np.diff(hours) > 0)
        assert hours[0] >= cfg['initial_hour']
        solution = solve_ivp(rhs, (cfg['initial_hour'], float(hours[-1])), initial,
                             t_eval=hours, method='Radau',
                             rtol=cfg['rtol'] * .1, atol=cfg['atol'] * .1)
        assert solution.success, solution.message
        assert np.isfinite(solution.y).all() and np.all(solution.y > 0)
        return solution.y.T

    def path(candidate, hours):
        initial = np.asarray(candidate['initial_state'], float)
        gain = np.asarray(candidate['gain'], float)
        background = np.asarray(candidate['background'], float)
        clock = float(candidate['clock'])
        assert initial.ndim == 2 and initial.shape[1] == 3
        assert gain.shape == background.shape == (len(initial), 2)
        assert np.isfinite(initial).all() and np.all(initial > 0)
        assert np.isfinite(gain).all() and np.all(gain > 0)
        assert np.isfinite(background).all() and np.all(background >= 0)
        assert np.isfinite(clock) and clock > 0
        states = np.stack([cell_path(tuple(row), clock, tuple(hours)) for row in initial], axis=1)
        return states, states[:, :, :2] * gain[None, :, :] + background[None, :, :]

    return path, cell_path


def truth_candidate(cfg, n, diversity):
    if diversity == 'heterogeneous':
        states = np.asarray(cfg['truth_states'], float)[:n]
    else:
        assert diversity == 'repeated'
        states = np.tile(cfg['repeated_state'], (n, 1))
    assert states.shape == (n, 3)
    return dict(initial_state=states.tolist(), clock=cfg['clock'],
                gain=np.tile(cfg['gain'], (n, 1)).tolist(),
                background=np.tile(cfg['background'], (n, 1)).tolist())


def physical_fields_equal(left, right, tolerance=0.):
    for field in ('initial_state', 'clock', 'gain', 'background'):
        close(left[field], right[field], tolerance, 'embedded shared ' + field)


def main():
    registration, result = load(OUT / 'registration.json'), load(OUT / 'result.json')
    cfg = registration['config']
    assert result['status'] == 'complete'
    assert result.get('opened_experimental_arrays', []) == []
    assert registration.get('experimental_arrays_opened', []) == []
    assert cfg.get('experimental_arrays_permitted', False) is False
    assert registration['source_hashes']
    for path, expected in registration['source_hashes'].items():
        assert sha(path) == expected, ('changed source', path)
    assert str(Path(__file__).resolve()) in registration['source_hashes'], 'reviewer was not pinned'
    artifacts = result['artifacts']
    assert artifacts
    for path, expected in artifacts.items():
        assert sha(resolve(path)) == expected, ('changed artifact', path)
    artifact_paths = {resolve(path).resolve() for path in artifacts}
    freeze_path = OUT / 'fit_freeze.json'
    assert freeze_path.resolve() in artifact_paths
    freeze = load(freeze_path)
    frozen_fits = {resolve(path).resolve(): value for path, value in freeze['fit_artifacts'].items()}
    assert frozen_fits
    for path, expected in frozen_fits.items():
        assert sha(path) == expected, ('changed frozen fit', path)

    path, cell_path = make_independent_path(cfg)
    arithmetic_tolerance = 1e-12
    state_tolerance = cfg['audit_state_tolerance']
    observation_tolerance = cfg['audit_observation_tolerance']
    future_hours = np.asarray(cfg['forecast_hours'], float)
    assert np.all(future_hours > 0) and np.all(np.diff(future_hours) > 0)
    state_bounds = np.asarray(cfg['state_bounds'], float)
    clock_bounds = np.asarray(cfg['clock_bounds'], float)
    gain_bounds = np.asarray(cfg['gain_bounds'], float)
    background_caps = np.asarray(cfg['background_caps'], float)
    assert state_bounds.shape == (3, 2)
    assert gain_bounds.shape == clock_bounds.shape == background_caps.shape == (2,)
    assert np.all(background_caps >= 0)
    max_state_difference = max_observation_difference = max_arithmetic_difference = 0.
    integrated_candidates = stored_candidates = 0
    seen, pairs, reviewed = set(), {}, []
    for row in result['cases']:
        case_id = row['id']
        assert case_id not in seen
        seen.add(case_id)
        n, diversity, schedule, optics = row['n'], row['diversity'], row['schedule'], row['optics']
        assert n in cfg['cell_counts'] and diversity in cfg['diversity']
        assert schedule in cfg['schedules'] and optics in ('shared', 'unshared')
        fit_path, forecast_path = resolve(row['fit_file']), resolve(row['forecast_file'])
        assert fit_path.resolve() in artifact_paths and forecast_path.resolve() in artifact_paths
        assert fit_path.resolve() in frozen_fits and sha(fit_path) == frozen_fits[fit_path.resolve()]
        fit, forecast = load(fit_path), load(forecast_path)
        assert forecast['fit_sha256'] == sha(fit_path)
        assert fit['id'] == forecast['id'] == case_id
        for field in ('n', 'diversity', 'schedule', 'optics'):
            assert fit[field] == row[field]
        hours = np.asarray(fit['pre_hours'], float)
        assert np.array_equal(hours, cfg['schedules'][schedule]) and np.all(hours <= 0)
        observations, baseline = np.asarray(fit['observed'], float), np.asarray(fit['baseline'], float)
        assert observations.shape == (len(hours), n, 2) and baseline.shape == (n, 2)
        assert np.isfinite(observations).all() and np.all(baseline > 0)
        close(baseline, np.median(observations, axis=0), arithmetic_tolerance, 'baseline')
        close(fit['optical_scale'], np.median(baseline, axis=0), arithmetic_tolerance, 'optical scale')
        unknowns = 3 * n + 5 if optics == 'shared' else 7 * n + 1
        assert fit['unknown_parameters'] == unknowns
        rank_ceiling = min(observations.size, unknowns)
        singular_values = np.asarray(fit['singular_values'], float)
        assert singular_values.ndim == 1 and len(singular_values) == rank_ceiling
        assert np.isfinite(singular_values).all() and np.all(singular_values >= 0)
        assert np.all(np.diff(singular_values) <= 1e-12)
        for rank in fit['local_rank'].values():
            assert isinstance(rank, int) and 0 <= rank <= rank_ceiling

        truth = truth_candidate(cfg, n, diversity)
        _, independent_observed = path(truth, hours)
        _, independent_truth_future = path(truth, future_hours)
        max_observation_difference = max(max_observation_difference,
            close(independent_observed / baseline, observations / baseline, observation_tolerance, 'truth prehistory'),
            close(independent_truth_future / baseline, np.asarray(forecast['truth_prediction']) / baseline,
                  observation_tolerance, 'truth future'))
        close(forecast['constant_prediction'], np.tile(baseline, (len(future_hours), 1, 1)),
              arithmetic_tolerance, 'constant prediction')
        candidates = {c['id']: c for c in fit['candidates']}
        forecasts = {c['id']: c for c in forecast['candidates']}
        assert len(candidates) == len(fit['candidates']) == len(forecasts) == len(forecast['candidates'])
        assert candidates.keys() == forecasts.keys()
        oracle_ids, audited_ids = [], []
        for candidate_id, candidate in candidates.items():
            stored_candidates += 1
            initial = np.asarray(candidate['initial_state'], float)
            gain, background = np.asarray(candidate['gain'], float), np.asarray(candidate['background'], float)
            assert initial.shape == (n, 3) and gain.shape == background.shape == (n, 2)
            assert np.isfinite(initial).all() and np.isfinite(gain).all() and np.isfinite(background).all()
            assert np.all(initial >= state_bounds[:, 0] - 1e-12) and np.all(initial <= state_bounds[:, 1] + 1e-12)
            assert np.isscalar(candidate['clock']) and clock_bounds[0] <= candidate['clock'] <= clock_bounds[1]
            assert np.all(gain >= gain_bounds[0] - 1e-12) and np.all(gain <= gain_bounds[1] + 1e-12)
            assert np.all(background >= -1e-12) and np.all(background <= background_caps + 1e-12)
            if optics == 'shared':
                close(gain, np.tile(gain[0], (n, 1)), 0., 'shared gains')
                close(background, np.tile(background[0], (n, 1)), 0., 'shared backgrounds')
            prediction = np.asarray(candidate['training_prediction'], float)
            assert prediction.shape == observations.shape
            residual = (prediction - observations) / baseline
            maximum, rmse = float(np.max(abs(residual))), float(np.sqrt(np.mean(residual ** 2)))
            max_arithmetic_difference = max(max_arithmetic_difference,
                close(maximum, candidate['max_training_residual'], arithmetic_tolerance, 'training max'),
                close(rmse, candidate['rmse_training_residual'], arithmetic_tolerance, 'training RMS'))
            future = forecasts[candidate_id]
            assert np.asarray(future['state']).shape == (len(future_hours), n, 3)
            assert np.asarray(future['prediction']).shape == (len(future_hours), n, 2)
            assert np.isfinite(future['state']).all() and np.all(np.asarray(future['state']) > 0)
            assert np.isfinite(future['prediction']).all()
            is_oracle = candidate_id == 'oracle' or candidate['source'] == 'oracle'
            if is_oracle:
                oracle_ids.append(candidate_id)
                physical_fields_equal(candidate, truth, arithmetic_tolerance)
            if is_oracle or any(maximum <= budget for budget in cfg['tubes'].values()):
                integrated_candidates += 1
                audited_ids.append(candidate_id)
                states, independently_predicted = path(candidate, np.r_[hours, future_hours])
                split = len(hours)
                max_state_difference = max(max_state_difference,
                    close(states[split:], future['state'], state_tolerance, 'candidate future state'))
                max_observation_difference = max(max_observation_difference,
                    close(independently_predicted[:split] / baseline, prediction / baseline,
                          observation_tolerance, 'candidate prehistory fluorescence'),
                    close(independently_predicted[split:] / baseline,
                          np.asarray(future['prediction']) / baseline,
                          observation_tolerance, 'candidate future fluorescence'))
        assert oracle_ids == ['oracle'], (case_id, oracle_ids)
        tube_summaries = {}
        for tube_name, budget in cfg['tubes'].items():
            tube = forecast['tubes'][tube_name]
            accepted = [c['id'] for c in fit['candidates'] if c['max_training_residual'] <= budget]
            assert accepted and tube['candidate_ids'] == accepted
            stack = np.asarray([forecasts[cid]['prediction'] for cid in accepted], float)
            low, high = stack.min(axis=0), stack.max(axis=0)
            width = (high - low) / baseline
            spread, first_four = float(width.max()), float(width[:, :4, :].max())
            max_arithmetic_difference = max(max_arithmetic_difference,
                close(tube['min_prediction'], low, arithmetic_tolerance, 'tube minimum'),
                close(tube['max_prediction'], high, arithmetic_tolerance, 'tube maximum'),
                close(tube['maximum_pair_forecast_separation'], spread, arithmetic_tolerance, 'tube width'),
                close(tube['first_four_forecast_separation'], first_four, arithmetic_tolerance, 'first-four width'))
            assert tube['ambiguous'] == bool(spread > cfg['forecast_ambiguity_threshold'])
            assert tube['first_four_ambiguous'] == bool(first_four > cfg['forecast_ambiguity_threshold'])
            tube_summaries[tube_name] = dict(candidates=len(accepted),
                nonoracle_candidates=sum(cid != 'oracle' for cid in accepted),
                maximum_pair_forecast_separation=spread, first_four_forecast_separation=first_four,
                ambiguous=tube['ambiguous'])
        key = (n, diversity, schedule)
        assert optics not in pairs.setdefault(key, {})
        pairs[key][optics] = dict(fit=fit, forecast=forecast)
        reviewed.append(dict(id=case_id, observations=observations.size, unknown_parameters=unknowns,
            structural_rank_upper_bound=rank_ceiling, independently_integrated_candidate_ids=audited_ids,
            tubes=tube_summaries))

    expected = {(n, diversity, schedule) for n in cfg['cell_counts']
                for diversity in cfg['diversity'] for schedule in cfg['schedules']}
    assert set(pairs) == expected and len(seen) == len(expected) * 2
    embeddings = 0
    for key, pair in pairs.items():
        assert set(pair) == {'shared', 'unshared'}
        shared, unshared = pair['shared']['fit'], pair['unshared']['fit']
        close(shared['observed'], unshared['observed'], 0., 'paired observations')
        close(shared['baseline'], unshared['baseline'], 0., 'paired baseline')
        unshared_candidates = {c['id']: c for c in unshared['candidates']}
        unshared_forecasts = {c['id']: c for c in pair['unshared']['forecast']['candidates']}
        shared_forecasts = {c['id']: c for c in pair['shared']['forecast']['candidates']}
        embedding_map = unshared['shared_embedding_map']
        assert set(embedding_map) == {candidate['id'] for candidate in shared['candidates']}
        for candidate in shared['candidates']:
            embedded_id = embedding_map[candidate['id']]
            assert embedded_id == ('oracle' if candidate['id'] == 'oracle' else 'shared::' + candidate['id'])
            assert embedded_id in unshared_candidates
            embedded = unshared_candidates[embedded_id]
            assert embedded['source'] == ('oracle' if candidate['id'] == 'oracle' else 'shared_embedding')
            physical_fields_equal(candidate, embedded)
            close(candidate['training_prediction'], embedded['training_prediction'], 0., 'embedded prehistory')
            close(shared_forecasts[candidate['id']]['prediction'],
                  unshared_forecasts[embedded_id]['prediction'], observation_tolerance, 'embedded future')
            embeddings += 1
        for tube_name in cfg['tubes']:
            shared_tube = pair['shared']['forecast']['tubes'][tube_name]
            unshared_tube = pair['unshared']['forecast']['tubes'][tube_name]
            assert unshared_tube['maximum_pair_forecast_separation'] + arithmetic_tolerance >= shared_tube['maximum_pair_forecast_separation']
            assert unshared_tube['first_four_forecast_separation'] + arithmetic_tolerance >= shared_tube['first_four_forecast_separation']

    review = dict(status='pass', reviewed_utc=datetime.now(timezone.utc).isoformat(),
        result_sha256=sha(OUT / 'result.json'), reviewer_sha256=sha(__file__),
        cases=len(reviewed), stored_candidates=stored_candidates,
        independently_integrated_candidates=integrated_candidates,
        unique_independently_integrated_cell_paths=cell_path.cache_info().misses,
        shared_candidates_verified_in_unshared=embeddings,
        maximum_state_difference=max_state_difference,
        maximum_normalized_observation_difference=max_observation_difference,
        maximum_arithmetic_difference=max_arithmetic_difference,
        solver='independent scalar-cell RHS / Radau', experimental_arrays_opened=[],
        scope='all saved candidate arithmetic; independent integration of oracle and candidates admitted to either prehistory tube; nested shared/unshared search witnesses and common physical domains',
        optimizer_global_optimality_audited=False, local_rank_independently_recomputed=False,
        empirical_identifiability_claimed=False, reviewed_cases=reviewed)
    with (OUT / 'review.json').open('x') as stream:
        json.dump(review, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps({key: value for key, value in review.items() if key != 'reviewed_cases'}, indent=2))


if __name__ == '__main__':
    main()
