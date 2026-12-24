"""Threshold-free early marker response; fail closed before circuit fitting.

Only the prepared calibration export is opened. No circuit/solver is imported.
Exact rational weights keep ties and nested sampling explicit.
"""
from __future__ import annotations

import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import shutil
import time


REPO = Path(__file__).resolve().parents[2]
PROTOCOL = REPO / 'docs/identity_observation_protocol.json'
VERSION = 'identity-ordinal-observation-v1'
AUTHOR_DIR = Path('/tmp/identity-observation-sources-20261111')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_new(path, value):
    with Path(path).open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def exact_record(value):
    return dict(value=float(value), numerator=value.numerator, denominator=value.denominator)


def superiority(treated, control, orientation=1):
    """Probability of an oriented win plus half ties, for one embryo pair."""
    require(orientation in (-1, 1), 'Orientation must be +1 or -1')
    require(bool(len(treated)) and bool(len(control)), 'Nonempty samples required')
    require(all(math.isfinite(x) for x in list(treated)+list(control)), 'Nonfinite readout')
    ordered = sorted(orientation*x for x in control)
    twice_credit = 0
    for value in treated:
        x = orientation*value
        lo, hi = bisect_left(ordered, x), bisect_right(ordered, x)
        twice_credit += 2*lo+hi-lo
    return Fraction(twice_credit, 2*len(treated)*len(control))


def half_mass_interval(weighted_values):
    """Exact-weight median set [lower, upper]; do not interpolate a margin."""
    require(bool(weighted_values), 'Empty difference distribution')
    masses = defaultdict(Fraction)
    for value, weight in weighted_values:
        require(math.isfinite(value) and weight > 0, 'Invalid weighted difference')
        masses[value] += weight
    require(sum(masses.values()) == 1, 'Difference weights must sum exactly to one')
    cumulative = Fraction(0)
    lower = None
    for value, mass in sorted(masses.items()):
        cumulative += mass
        if lower is None and cumulative >= Fraction(1, 2):
            lower = value
        if cumulative > Fraction(1, 2):
            return [lower, value]
    raise ValueError('Unreachable median interval')


def validate_rows(rows, cfg, expected_counts=True):
    spec = cfg['input']
    require(isinstance(rows, list) and len(rows) <= spec['maximum_input_rows'], 'Input row budget exceeded')
    require(all(r['Experiment'] in spec['allowed_experiments'] for r in rows), 'Noncalibration litter')
    selected, seen, unique = [], {}, []
    embryo_metadata = {}
    arms = {cfg['selection']['control'], cfg['selection']['treated']}
    for row in rows:
        if row['Xpoint'] != 'ep' or row['TE_ICM'] != 'ICM':
            continue
        require(row['Treatment'] in arms, 'Unexpected endpoint arm')
        require(row['Regime'] in spec['allowed_regimes'], 'Noncalibration stage')
        require(row['Markers'] == 'C2G6NG', 'Unexpected marker panel')
        for marker in ('N', 'G'):
            item = cfg['observable'][marker]
            require(math.isfinite(float(row[item['corrected']])), 'Nonfinite corrected marker')
            raw = float(row[item['raw']])
            require(math.isfinite(raw) and raw >= 0, 'Invalid raw marker')
        key = (row['Embryo_ID'], row['Cell_ID'])
        metadata = tuple(row[k] for k in ('Experiment', 'Treatment', 'Regime', 'Tt_length'))
        require(row['Embryo_ID'] not in embryo_metadata or embryo_metadata[row['Embryo_ID']] == metadata,
                'Inconsistent embryo metadata')
        embryo_metadata[row['Embryo_ID']] = metadata
        if key in seen:
            require(row == seen[key], 'Conflicting duplicate cell')
        else:
            seen[key] = row
            unique.append(row)
        selected.append(row)
    require(bool(selected), 'No eligible endpoint rows')
    require({(r['Experiment'], r['Treatment']) for r in selected} ==
            {(e, a) for e in spec['allowed_experiments'] for a in arms}, 'Missing matched litter arm')
    if expected_counts:
        require(len(selected) == spec['expected_endpoint_icm_rows'], 'Endpoint cell inventory changed')
        require(len(embryo_metadata) == spec['expected_endpoint_embryos'], 'Endpoint embryo inventory changed')
        require(len(selected)-len(unique) == spec['expected_exact_duplicate_rows'], 'Duplicate inventory changed')
    return selected, unique


def summarize(rows, cfg, representation='corrected'):
    require(representation in ('corrected', 'raw'), 'Unknown representation')
    grouped = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for row in rows:
        grouped[row['Experiment']][row['Treatment']][row['Embryo_ID']].append(row)
    litter_results = []
    probabilities = defaultdict(list)
    for experiment, arms in sorted(grouped.items()):
        control = arms[cfg['selection']['control']]
        treated = arms[cfg['selection']['treated']]
        require(bool(control) and bool(treated), 'Both arms are required')
        pair_count = len(control)*len(treated)
        components = {}
        for marker, orientation in (('N', 1), ('G', -1)):
            channel = cfg['observable'][marker][representation]
            values, pair_records, differences = [], [], []
            for t_name, t_rows in sorted(treated.items()):
                t = [float(r[channel]) for r in t_rows]
                for c_name, c_rows in sorted(control.items()):
                    c = [float(r[channel]) for r in c_rows]
                    probability = superiority(t, c, orientation)
                    values.append(probability)
                    pair_records.append(dict(treated_embryo=t_name, control_embryo=c_name,
                        treated_cells=len(t), control_cells=len(c), probability=exact_record(probability)))
                    if representation == 'corrected':
                        weight = Fraction(1, pair_count*len(t)*len(c))
                        differences.extend((orientation*(x-y), weight) for x in t for y in c)
            probability = sum(values, Fraction(0))/pair_count
            probabilities[marker].append((experiment, probability))
            components[marker] = dict(probability=exact_record(probability),
                direction=('hypothesized' if probability > Fraction(1, 2) else
                           'opposite' if probability < Fraction(1, 2) else 'no_ordinal_shift'),
                embryo_pairs=pair_records)
            if representation == 'corrected':
                components[marker]['oriented_difference_half_mass_interval_log_units'] = half_mass_interval(differences)
        litter_results.append(dict(experiment=experiment, control_embryos=len(control),
            treated_embryos=len(treated), components=components))
    overall = {}
    for marker, values in probabilities.items():
        n = len(values)
        mean = sum((v for _, v in values), Fraction(0))/n
        leave_out = [dict(omitted_litter=e, probability=exact_record(
            sum((other for name, other in values if name != e), Fraction(0))/(n-1)))
            for e, _ in values] if n > 1 else []
        overall[marker] = dict(equal_litter_mean=exact_record(mean),
            litter_range=[float(min(v for _, v in values)), float(max(v for _, v in values))],
            leave_one_litter_out=leave_out,
            hypothesized_direction_litters=sum(v > Fraction(1, 2) for _, v in values),
            opposite_direction_litters=sum(v < Fraction(1, 2) for _, v in values),
            zero_shift_litters=sum(v == Fraction(1, 2) for _, v in values))
    return dict(representation=representation, experimental_litters=len(litter_results),
                litters=litter_results, overall=overall)


def comparison_readiness(cfg):
    missing = [name for name, value in cfg['comparison']['prerequisites'].items() if value is None]
    # This executable deliberately cannot promote arbitrary strings to calibrated
    # inputs. A concrete new protocol is needed if these dependencies are supplied.
    return dict(ready=False, missing_inputs=missing,
        status='blocked_observation_and_initialization' if missing else 'requires_concrete_comparison_registration',
        empirical_circuit_scoring_permitted=False, new_integrations=0,
        required_action=cfg['comparison']['missing_prerequisite_action'])


def run(output, author_dir=AUTHOR_DIR):
    started = time.perf_counter()
    cfg = read(PROTOCOL)
    require(cfg['version'] == VERSION, 'Unknown protocol')
    require(cfg['execution']['maximum_new_integrations_in_this_analysis'] == 0 and
            cfg['execution']['new_fits'] == 0, 'Dynamics/fitting are outside this analysis')
    output, author_dir = Path(output), Path(author_dir)
    require(not output.exists(), 'Preserve existing output; overwrite forbidden')
    paths = [PROTOCOL, Path(__file__).resolve(), REPO/'docs/identity_observation.md',
             REPO/'tests/test_identity_observation.py', REPO/'benchmarks/stage_response/audit_identity_observation.py',
             REPO/'embryo/regulation.py', REPO/'embryo/tristable.py',
             REPO/'embryo/spatial_ligand.py', REPO/'docs/endogenous_pair_config.json',
             Path(cfg['input']['path'])]
    for name, expected in cfg['author_sources'].items():
        if name == 'commit':
            continue
        path = author_dir/name
        require(digest(path) == expected, 'Changed pinned author source: '+name)
        paths.append(path)
    pins = {str(path):digest(path) for path in paths}
    require(pins[cfg['input']['path']] == cfg['input']['sha256'], 'Changed calibration export')
    output.mkdir(parents=True)
    sources = output/'source'
    sources.mkdir()
    for index, path in enumerate(paths):
        shutil.copyfile(path, sources/f'{index:02d}-{path.name}')
    write_new(output/'registration.json', dict(version=VERSION,
        registered_at_utc=datetime.now(timezone.utc).isoformat(), sources_sha256=pins,
        prior_exposure=cfg['prior_exposure'], scientific_acceptance_added=False))
    # Registration and copies precede parsing/scoring measurements.
    selected, unique = validate_rows(read(cfg['input']['path']), cfg)
    analyses = {name:summarize(data, cfg, representation) for name, data, representation in (
        ('primary_corrected', selected, 'corrected'), ('raw_sensitivity', selected, 'raw'),
        ('deduplicated_corrected', unique, 'corrected'), ('deduplicated_raw', unique, 'raw'))}
    require(all(digest(path) == pins[str(path)] for path in paths), 'Pinned source changed during analysis')
    result = dict(analysis_complete=True, version=VERSION,
        endpoint_embryos=len({r['Embryo_ID'] for r in selected}), endpoint_icm_rows=len(selected),
        exact_duplicates_removed=len(selected)-len(unique), analyses=analyses,
        observation_scope='Measured ordinal marker response; biological readout/error law remains conditional.',
        comparison=comparison_readiness(cfg), late_outcomes_opened=False,
        reserved_reporter_outcomes_opened=False, new_parameter_fits=0, new_simulated_histories=0,
        source_hashes_verified=True, elapsed_seconds=time.perf_counter()-started)
    write_new(output/'result.json', result)
    write_new(output/'completion.json', dict(result_sha256=digest(output/'result.json'),
        registration_sha256=digest(output/'registration.json'),
        completed_at_utc=datetime.now(timezone.utc).isoformat()))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--author-source-dir', type=Path, default=AUTHOR_DIR)
    parser.add_argument('--execute', action='store_true')
    args = parser.parse_args()
    require(args.execute, 'Use --execute only after reading the registered design')
    result = run(args.output, args.author_source_dir)
    print(json.dumps(dict(analysis_complete=result['analysis_complete'],
        comparison=result['comparison'], output=str(args.output)), indent=2))
