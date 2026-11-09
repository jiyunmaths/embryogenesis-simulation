"""Independent scalar-Radau audit of synthetic prehistory identifiability.

This reviewer neither imports the producer's model/helpers nor fits parameters.
It checks stored fit arithmetic for every candidate and independently integrates
each oracle and every candidate inside the illustrative one-percent fit tube.
No experimental observations are read.
"""
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json

import numpy as np
from scipy.integrate import solve_ivp


BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response')
OUT = BASE / 'synthetic-identifiability-v1'


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def require_close(actual, expected, tolerance, label):
    actual, expected = np.asarray(actual, float), np.asarray(expected, float)
    assert actual.shape == expected.shape, (label, actual.shape, expected.shape)
    assert np.isfinite(actual).all() and np.isfinite(expected).all(), label
    error = float(np.max(np.abs(actual - expected))) if actual.size else 0.
    assert error <= tolerance, (label, error, tolerance)
    return error


def independent_path(theta, hours, cfg):
    """Physical state and affine optical signal, using separately written RHS."""
    theta = np.asarray(theta, float)
    assert theta.shape == (8,) and np.isfinite(theta).all()
    assert np.all(theta[:6] > 0) and np.all(theta[6:] >= 0)
    n0, g0, f0, clock, gain_n, gain_g, bg_n, bg_g = theta
    p = cfg['parameters']

    def scalar_rhs(t, y):
        n, g, f = y
        dn = p['alpha'] / (1. + (f * g / (p['K'] * p['K'])) ** 2) - n
        dg = (f / (1. + n * n) - g) / p['tau_g']
        df = (n - f) / p['tau_f']
        return clock * np.array([dn, dg, df])

    hours = np.asarray(hours, float)
    assert hours.ndim == 1 and len(hours) and np.all(np.diff(hours) > 0)
    assert hours[0] >= cfg['initial_hour']
    # cfg has top-level solver tolerances; this audit deliberately tightens them.
    rtol = cfg.get('rtol', cfg.get('solver', {}).get('rtol', 1e-10)) * .1
    atol = cfg.get('atol', cfg.get('solver', {}).get('atol', 1e-12)) * .1
    sol = solve_ivp(scalar_rhs, (cfg['initial_hour'], float(hours[-1])),
                    [n0, g0, f0], t_eval=hours, method='Radau', rtol=rtol, atol=atol)
    assert sol.success and np.isfinite(sol.y).all() and np.all(sol.y > 0), sol.message
    states = sol.y.T
    observation = states[:, :2] * [gain_n, gain_g] + [bg_n, bg_g]
    return states, observation


def resolve_artifact(path):
    path = Path(path)
    return path if path.is_absolute() else OUT / path


def main():
    registration = load(OUT / 'registration.json')
    result = load(OUT / 'result.json')
    cfg = registration['config']
    pins = registration['source_hashes']
    assert pins
    for path, expected in pins.items():
        assert sha(path) == expected, ('changed source', path)
    assert result['status'] == 'complete'
    assert result.get('opened_experimental_arrays', []) == []
    artifacts = result['artifacts']
    assert artifacts
    for path, expected in artifacts.items():
        assert sha(resolve_artifact(path)) == expected, ('changed artifact', path)
    artifact_paths = {resolve_artifact(path).resolve() for path in artifacts}

    max_state_difference = max_observation_difference = max_score_difference = 0.
    independently_integrated = stored_candidates = 0
    audited_cases = []
    state_tolerance = cfg.get('audit_state_tolerance', 1e-7)
    observation_tolerance = cfg.get('audit_observation_tolerance', 1e-7)
    arithmetic_tolerance = 1e-12
    forecast_hours = np.asarray(cfg['forecast_hours'], float)
    truth_specs = cfg['truths']
    seen_case_ids = set()
    for row in result['cases']:
        assert row['id'] not in seen_case_ids
        seen_case_ids.add(row['id'])
        fit_path = resolve_artifact(row['fit_file'])
        forecast_path = resolve_artifact(row['forecast_file'])
        assert fit_path.resolve() in artifact_paths and forecast_path.resolve() in artifact_paths
        fit, forecast = load(fit_path), load(forecast_path)
        assert fit['id'] == forecast['id'] == row['id']
        assert forecast['fit_sha256'] == sha(fit_path)
        assert fit['truth'] == row['truth'] and fit['schedule'] == row['schedule']
        assert fit['optics'] == row['optics']
        hours = np.asarray(fit['pre_hours'], float)
        assert np.all(hours <= 0) and hours[0] >= cfg['initial_hour']
        assert np.array_equal(hours, np.asarray(cfg['schedules'][row['schedule']], float))
        observations = np.asarray(fit['observed'], float)
        baseline = np.asarray(fit['baseline'], float)
        assert observations.shape == (len(hours), 2)
        assert baseline.shape == (2,) and np.all(baseline > 0)
        require_close(baseline, np.median(observations, axis=0), arithmetic_tolerance, 'baseline')
        physical_lower = np.asarray(fit['lower_bounds'], float)
        physical_upper = np.asarray(fit['upper_bounds'], float)
        assert physical_lower.shape == physical_upper.shape == (8,)
        assert np.all(physical_lower <= physical_upper)
        unknowns = int(fit['unknown_parameters'])
        assert unknowns in (4, 8)
        rank_ceiling = min(2 * len(hours), unknowns)
        singular_values = np.asarray(fit['singular_values'], float)
        assert singular_values.ndim == 1 and len(singular_values) <= rank_ceiling
        assert np.all(singular_values >= 0) and np.isfinite(singular_values).all()
        for rank in fit['local_rank'].values():
            assert isinstance(rank, int) and 0 <= rank <= rank_ceiling

        truth = truth_specs[row['truth']]
        truth_theta = truth['state'] + [truth['clock']] + truth['gain'] + truth['background']
        _, independently_observed = independent_path(truth_theta, hours, cfg)
        max_observation_difference = max(max_observation_difference, require_close(
            independently_observed / baseline, observations / baseline,
            observation_tolerance, 'synthetic truth prehistory'))
        _, truth_future = independent_path(truth_theta, forecast_hours, cfg)
        max_observation_difference = max(max_observation_difference, require_close(
            truth_future / baseline, np.asarray(forecast['truth_prediction']) / baseline,
            observation_tolerance, 'synthetic truth future'))
        require_close(forecast['constant_prediction'], np.tile(baseline, (len(forecast_hours), 1)),
                      arithmetic_tolerance, 'constant prediction')
        forecasts = {c['id']: c for c in forecast['candidates']}
        candidates = {c['id']: c for c in fit['candidates']}
        assert len(candidates) == len(fit['candidates']) == len(forecasts) == len(forecast['candidates'])
        assert candidates.keys() == forecasts.keys()
        audited_ids = []
        oracle_ids = []
        for candidate_id, candidate in candidates.items():
            stored_candidates += 1
            theta = np.asarray(candidate['theta'], float)
            assert theta.shape == (8,) and np.isfinite(theta).all()
            assert np.all(theta >= physical_lower - 1e-12) and np.all(theta <= physical_upper + 1e-12)
            if unknowns == 4:
                require_close(theta[4:], np.asarray(truth_theta)[4:], arithmetic_tolerance,
                              'known optics fixed')
            prediction = np.asarray(candidate['training_prediction'], float)
            assert prediction.shape == observations.shape
            residual = (prediction - observations) / baseline
            maximum = float(np.max(np.abs(residual)))
            rmse = float(np.sqrt(np.mean(residual * residual)))
            max_score_difference = max(max_score_difference,
                require_close(maximum, candidate['max_training_residual'], arithmetic_tolerance, 'training max residual'),
                require_close(rmse, candidate['rmse_training_residual'], arithmetic_tolerance, 'training RMSE'))
            saved_future = forecasts[candidate_id]
            assert np.asarray(saved_future['state']).shape == (len(forecast_hours), 3)
            assert np.asarray(saved_future['prediction']).shape == (len(forecast_hours), 2)
            assert np.isfinite(saved_future['state']).all() and np.all(np.asarray(saved_future['state']) > 0)
            assert np.isfinite(saved_future['prediction']).all()
            is_oracle = candidate.get('source') == 'oracle' or candidate_id == 'oracle'
            if is_oracle:
                oracle_ids.append(candidate_id)
                require_close(theta, truth_theta, arithmetic_tolerance, 'oracle parameters')
            if is_oracle or maximum <= cfg['tubes']['one_percent']:
                independently_integrated += 1
                audited_ids.append(candidate_id)
                joined = np.r_[hours, forecast_hours]
                states, predictions = independent_path(theta, joined, cfg)
                split = len(hours)
                max_state_difference = max(max_state_difference, require_close(
                    states[split:], saved_future['state'], state_tolerance, 'candidate future state'))
                max_observation_difference = max(max_observation_difference,
                    require_close(predictions[:split] / baseline, prediction / baseline,
                                  observation_tolerance, 'candidate prehistory fluorescence'),
                    require_close(predictions[split:] / baseline,
                                  np.asarray(saved_future['prediction']) / baseline,
                                  observation_tolerance, 'candidate future fluorescence'))
        assert len(oracle_ids) == 1, ('exactly one oracle required', row['id'], oracle_ids)
        oracle_prediction = np.asarray(forecasts[oracle_ids[0]]['prediction'])
        truth_prediction = np.asarray(forecast['truth_prediction'])
        max_score_difference = max(max_score_difference, require_close(
            np.mean(np.abs((oracle_prediction - truth_prediction) / baseline)),
            forecast['oracle_forecast_mae'], arithmetic_tolerance, 'oracle future MAE'), require_close(
            np.mean(np.abs((np.asarray(forecast['constant_prediction']) - truth_prediction) / baseline)),
            forecast['constant_forecast_mae'], arithmetic_tolerance, 'constant future MAE'))
        tube_summary = {}
        for tube_name, tolerance in cfg['tubes'].items():
            tube = forecast['tubes'][tube_name]
            accepted = [c['id'] for c in fit['candidates'] if c['max_training_residual'] <= tolerance]
            assert tube['candidate_ids'] == accepted, (row['id'], tube_name, 'fit tube membership')
            assert accepted
            stack = np.asarray([forecasts[cid]['prediction'] for cid in accepted], float)
            low, high = np.min(stack, axis=0), np.max(stack, axis=0)
            # Envelope width equals maximum pairwise separation in max norm.
            separation = float(np.max((high - low) / baseline))
            require_close(tube['minimum_prediction'], low, arithmetic_tolerance, 'tube minimum')
            require_close(tube['maximum_prediction'], high, arithmetic_tolerance, 'tube maximum')
            max_score_difference = max(max_score_difference, require_close(
                separation, tube['maximum_pair_forecast_separation'], arithmetic_tolerance, 'tube separation'))
            assert tube['ambiguous'] == bool(separation > cfg['forecast_ambiguity_threshold'])
            tube_summary[tube_name] = dict(candidates=len(accepted),
                candidates_excluding_oracle=sum(cid not in oracle_ids for cid in accepted),
                maximum_pair_forecast_separation=separation, ambiguous=tube['ambiguous'])
        audited_cases.append(dict(id=row['id'], observation_count=2 * len(hours),
            parameter_count=unknowns, structural_rank_upper_bound=rank_ceiling,
            independently_integrated_candidate_ids=audited_ids, tubes=tube_summary))

    expected_cases = {
        f'{truth}__{schedule}__{optics}'
        for truth in cfg['truths'] for schedule in cfg['schedules'] for optics in cfg['optics']
        if not (cfg.get('dense_diagnostic_known_only') and schedule == 'dense_diagnostic' and optics != 'known')
    }
    assert seen_case_ids == expected_cases, ('case coverage', seen_case_ids ^ expected_cases)
    equilibrium = result['equilibrium']
    eq_state = np.asarray(equilibrium['state'], float)
    eq_spec = cfg['equilibrium']
    assert eq_state.shape == (3,) and np.all(eq_state > 0)
    assert equilibrium['clock_values'] == eq_spec['clock_values']
    p = cfg['parameters']
    n, g, f = eq_state
    equilibrium_residual = np.array([
        p['alpha'] / (1 + (f * g / p['K'] ** 2) ** 2) - n,
        (f / (1 + n * n) - g) / p['tau_g'], (n - f) / p['tau_f']])
    assert float(np.max(np.abs(equilibrium_residual))) <= 1e-10
    eq_baseline = np.asarray(eq_spec['background']) + np.asarray(eq_spec['gain']) * eq_state[:2]
    eq_predictions = np.asarray(equilibrium['prediction'], float)
    assert eq_predictions.shape == (len(eq_spec['clock_values']), len(forecast_hours), 2)
    for index, clock in enumerate(eq_spec['clock_values']):
        theta = eq_state.tolist() + [clock] + eq_spec['gain'] + eq_spec['background']
        eq_states, eq_observations = independent_path(theta, forecast_hours, cfg)
        max_state_difference = max(max_state_difference, require_close(
            eq_states, np.tile(eq_state, (len(forecast_hours), 1)), state_tolerance,
            'equilibrium remains stationary'))
        max_observation_difference = max(max_observation_difference, require_close(
            eq_observations / eq_baseline, eq_predictions[index] / eq_baseline,
            observation_tolerance, 'equilibrium observations'))
    eq_separation = float(np.max((np.max(eq_predictions, axis=0) - np.min(eq_predictions, axis=0)) / eq_baseline))
    require_close(eq_separation, equilibrium['maximum_forecast_separation'], arithmetic_tolerance,
                  'equilibrium forecast separation')

    review = dict(status='pass', reviewed_utc=datetime.now(timezone.utc).isoformat(),
        result_sha256=sha(OUT / 'result.json'), reviewer_sha256=sha(__file__),
        cases=len(audited_cases), stored_candidates=stored_candidates,
        independently_integrated_candidates=independently_integrated,
        maximum_state_difference=max_state_difference,
        maximum_normalized_observation_difference=max_observation_difference,
        maximum_arithmetic_difference=max_score_difference,
        solver='independent scalar RHS / Radau',
        experimental_arrays_opened=[],
        scope='all saved candidate arithmetic; independent integration of oracle and <=1% training-residual candidates',
        optimizer_global_optimality_audited=False,
        local_rank_independently_recomputed=False,
        equilibrium_residual=float(np.max(np.abs(equilibrium_residual))),
        equilibrium_maximum_forecast_separation=eq_separation,
        interpretation='rank ceiling is necessary only; parameter agreement and future agreement are separate tests',
        case_reviews=audited_cases)
    with (OUT / 'review.json').open('x') as handle:
        json.dump(review, handle, indent=2, allow_nan=False)
        handle.write('\n')
    print(json.dumps({key: value for key, value in review.items() if key != 'case_reviews'}, indent=2))


if __name__ == '__main__':
    main()
