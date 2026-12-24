"""Freeze all forecasts together before loading any late Saiz outcomes."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from benchmarks.stage_response import benchmark


PROTOCOL = benchmark.REPO / 'docs/late_meki_contest_protocol.md'
DESTINATION = benchmark.REPO / 'output/late-meki-contest-v1'
MODELS = dict(baseline='exposure_duration', core='core_circuit', full='full_model')


def save_once(path, payload):
    """Publish privately assembled bytes without replacing existing evidence."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
        temporary.write(payload)
        temporary.flush()
        os.fsync(temporary.fileno())
        name = Path(temporary.name)
    try:
        try:
            os.link(name, path)
        except FileExistsError:
            if path.read_bytes() != payload:
                raise ValueError(f'Preserve the existing artifact at {path}') from None
    finally:
        name.unlink()


def json_bytes(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + '\n').encode()


def metadata():
    config = benchmark.read(benchmark.PROTOCOL)
    prepared = Path(config['root']) / 'prepared'
    manifest_path = prepared / 'preparation.json'
    split = prepared / 'split.json'
    upstream = benchmark.read(manifest_path)
    pins = {
        'contest_protocol': benchmark.digest(PROTOCOL),
        'contest_code': benchmark.digest(__file__),
        'source_reader_and_metrics': benchmark.digest(benchmark.__file__),
        'split_protocol': benchmark.digest(benchmark.PROTOCOL),
        'split_manifest': benchmark.digest(manifest_path),
        'split': benchmark.digest(split),
        'source_commit': config['source_commit'],
        'source_sha256': config['source_sha256'],
    }
    if (upstream['protocol_sha256'] != pins['split_protocol']
            or upstream['source_sha256'] != pins['source_sha256']
            or upstream['artifacts']['split.json'] != pins['split']):
        raise ValueError('Unverified outcome-free split')
    records = [r for r in benchmark.read(split)['records'] if r['split'] == 'evaluation']
    return config, records, pins


def values(candidate, model, records, pins):
    if candidate['model'] != model:
        raise ValueError(f'Invalid model label for {model}')
    if (candidate['protocol_sha256'] != pins['split_protocol']
            or candidate['source_sha256'] != pins['source_sha256']):
        raise ValueError(f'{model} forecast used a different data declaration')
    entries = candidate['predictions']
    result = {entry['Embryo_ID']: float(entry['p_epi']) for entry in entries}
    if len(result) != len(entries) or set(result) != {r['Embryo_ID'] for r in records}:
        raise ValueError(f'{model} must forecast each evaluation embryo exactly once')
    if not all(math.isfinite(p) and 0 <= p <= 1 for p in result.values()):
        raise ValueError(f'Invalid forecast for {model}')
    return result


def verify_lock(destination, records, pins):
    path = destination / 'prediction_lock.json'
    seal = destination / 'prediction_lock.sha256'
    lock = benchmark.read(path)
    if seal.read_text().strip() != benchmark.digest(path):
        raise ValueError('Prediction lock digest mismatch')
    if lock['pins'] != pins or lock['evaluation_metadata'] != records or set(lock['models']) != set(MODELS):
        raise ValueError('Locked contest inputs changed')
    for name, model in MODELS.items():
        item = lock['models'][name]
        candidate_path = destination / 'frozen' / f'{name}.json'
        if item['candidate_sha256'] != benchmark.digest(candidate_path):
            raise ValueError(f'Frozen {model} forecast has changed')
        if item['candidate'] != benchmark.read(candidate_path):
            raise ValueError(f'Frozen {model} does not match lock contents')
        values(item['candidate'], model, records, pins)
    return lock


def freeze(destination, records, pins):
    if (destination / 'prediction_lock.sha256').exists():
        return verify_lock(destination, records, pins)
    missing = [name for name in MODELS if not (destination / 'work' / f'{name}.json').is_file()]
    if missing:
        raise ValueError(f'Missing complete pre-outcome forecasts: {", ".join(missing)}')
    if benchmark.read(destination / 'registration.json') != dict(pins=pins, evaluation_metadata=records):
        raise ValueError('Scoring rules differ from the pre-run registration')
    payloads, models = {}, {}
    for name, model in MODELS.items():
        payload = (destination / 'work' / f'{name}.json').read_bytes()
        candidate = json.loads(payload)
        values(candidate, model, records, pins)
        code = Path(__file__).with_name(f'late_meki_contest_{name}.py')
        if candidate['code_sha256'] != benchmark.digest(code):
            raise ValueError(f'Forecast generator changed: {name}')
        models[name] = dict(candidate_sha256=hashlib.sha256(payload).hexdigest(), candidate=candidate)
        payloads[name] = payload
    path = destination / 'prediction_lock.json'
    lock = dict(pins=pins, evaluation_metadata=records, models=models,
                locked_at_utc=datetime.now(timezone.utc).isoformat(), outcomes_read_by_contest=False)
    if path.exists():
        lock['locked_at_utc'] = benchmark.read(path)['locked_at_utc']
    for name, payload in payloads.items():
        save_once(destination / 'frozen' / f'{name}.json', payload)
    save_once(path, json_bytes(lock))
    save_once(destination / 'prediction_lock.sha256', (benchmark.digest(path) + '\n').encode())
    return verify_lock(destination, records, pins)


def comparisons(config, observed, predicted):
    key = lambda row: (row['regime'], row['experiment'], row['date'])
    predictions = {key(row): row for row in predicted}
    rows, summaries = [], []
    for obs in observed:
        pred = predictions[key(obs)]
        rows.append(dict(**obs, predicted_control=pred['control'], predicted_treated=pred['treated'],
                         predicted_effect=pred['effect'], error=pred['effect'] - obs['effect']))
    for regime in config['evaluation_regimes']:
        subset = [r for r in rows if r['regime'] == regime]
        keys = ['control', 'treated', 'effect', 'predicted_control', 'predicted_treated', 'predicted_effect', 'error']
        means = {k: float(np.mean([r[k] for r in subset])) for k in keys}
        arm_errors = {arm: means[f'predicted_{arm}'] - means[arm] for arm in ('control', 'treated')}
        intervals = {cluster: benchmark.bootstrap_discrepancy(subset, cluster, config['bootstrap_replicates'],
                                                           config['bootstrap_seed']) for cluster in ('experiment', 'date')}
        summaries.append(dict(regime=regime, litters=len(subset), **means, arm_errors=arm_errors,
                              discrepancy_intervals=intervals,
                              within_margin=max(abs(e) for e in [means['error'], *arm_errors.values()])
                              <= config['equivalence_margin']))
    return dict(litters=rows, regimes=summaries,
                effect_mae=float(np.mean([abs(r['error']) for r in summaries])),
                arm_mae=float(np.mean([abs(e) for r in summaries for e in r['arm_errors'].values()])))


def score(destination, config, records, pins):
    lock = verify_lock(destination, records, pins)
    lock_sha = benchmark.digest(destination / 'prediction_lock.json')
    save_once(destination / 'evaluation_authorized_by_lock.sha256', (lock_sha + '\n').encode())

    # The joint lock has been validated on disk before this first outcome read.
    raw, references = benchmark.load_source(config)
    selected, _, _ = benchmark.select(raw, references, config)
    if [r for r in selected if r['split'] == 'evaluation'] != records:
        raise ValueError('Source does not reproduce the registered embryo split')
    measurements = benchmark.embryo_fractions(raw, [r['Embryo_ID'] for r in records])

    def grouped(fractions):
        return benchmark.effects(records, fractions, config['control'], config['intervention'])

    observed = grouped({k: v['p_epi'] for k, v in measurements.items()})
    dedup = grouped({k: v['p_epi_unique'] for k, v in measurements.items()})
    results = {}
    for name, model in MODELS.items():
        predicted = grouped(values(lock['models'][name]['candidate'], model, records, pins))
        result = comparisons(config, observed, predicted)
        result['deduplicated'] = comparisons(config, dedup, predicted)
        results[name] = result
    minimum = config['baseline_improvement_margin']
    comparisons_to_baselines = {name: {reference: dict(
        effect_mae_improvement=results[reference]['effect_mae'] - results[name]['effect_mae'],
        clears_margin=results[reference]['effect_mae'] - results[name]['effect_mae'] >= minimum)
        for reference in MODELS if reference != name} for name in ('core', 'full')}
    result = dict(prediction_lock_sha256=lock_sha, primary_regime=config['primary_regime'],
                  secondary_regime=config['secondary_regime'],
                  duplicate_rows=sum(v['exact_duplicate_rows'] for v in measurements.values()), models=results,
                  absolute_effect_mae_comparisons=comparisons_to_baselines)
    save_once(destination / 'score.json', json_bytes(result))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('register', 'freeze', 'verify', 'score'))
    parser.add_argument('--output', type=Path, default=DESTINATION)
    args = parser.parse_args()
    config, records, pins = metadata()
    if args.command == 'register':
        save_once(args.output / 'registration.json', json_bytes(dict(pins=pins, evaluation_metadata=records)))
        return
    if args.command == 'score':
        result = score(args.output, config, records, pins)
        print(json.dumps({name: {key: result['models'][name][key] for key in ('effect_mae', 'arm_mae')}
                          for name in MODELS}, indent=2))
        return
    lock = freeze(args.output, records, pins) if args.command == 'freeze' else verify_lock(args.output, records, pins)
    print(json.dumps(dict(locked_at_utc=lock['locked_at_utc'], forecasts=len(records) * len(MODELS),
                          sha256=benchmark.digest(args.output / 'prediction_lock.json')), indent=2))


if __name__ == '__main__':
    main()
