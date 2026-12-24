"""One exact four-class observation audit; no fitting or model integration."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import resource
import shutil
import sys
import time

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO/'benchmarks/stage_response'))
from quadrant_feasibility import (CLASSES, classify_quadrants, cut_feasibility,
                                  enumerate_quadrants, reanchored_sigmoid_map)

PROTOCOL = REPO/'docs/four_class_attainability_protocol.json'
BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
CALIBRATION = BASE/'saiz2016-stage-response/prepared/calibration_cells.json'
PUBLISHED = BASE/'published-circuit-v1/analysis/summary.json'
REVIEW = BASE/'published-circuit-v1/analysis/independent_review.json'
ALLOWED_INPUTS = {str(p) for p in (CALIBRATION, PUBLISHED, REVIEW)}


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def write(path, value):
    with Path(path).open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def validate_protocol(cfg):
    require(cfg['version'] == 'four-class-attainability-v1', 'Unknown protocol')
    require(set(cfg['inputs_sha256']) == ALLOWED_INPUTS, 'Only the three allowed inputs may be read')
    require(tuple(cfg['calibration']['classes']) == CLASSES, 'All four classes required')
    require(cfg['quadrant_rule']['high'] == 'x > cut' and cfg['quadrant_rule']['low'] == 'x <= cut', 'Changed boundary convention')
    execution = cfg['execution']
    require(execution['maximum_input_rows'] <= 5000 and execution['maximum_cut_regions_per_model'] <= 100, 'Budget enlarged')
    for name in ('new_integrations', 'new_roots', 'new_kinetic_or_observation_parameter_fits'):
        require(execution[name] == 0, 'Dynamics and fitting are outside scope')
    for name in ('late_Saiz_opened', 'reserved_NG_opened', 'overwrite', 'automatic_retry', 'new_classifier_training_or_selection'):
        require(execution[name] is False, 'Protected scope changed')
    require('blocked_measurement_map' in cfg['decision']['all_outcomes'], 'Observation block must remain')


def validate_rows(rows, cfg):
    require(isinstance(rows, list) and len(rows) <= cfg['execution']['maximum_input_rows'], 'Invalid calibration shape/budget')
    selected = [r for r in rows if r['TE_ICM'] == 'ICM']
    c = cfg['calibration']
    require({r['Experiment'] for r in selected} == set(c['allowed_experiments']), 'Unexpected litter')
    require({r['Regime'] for r in selected} <= set(c['allowed_regimes']), 'Unexpected stage')
    expected_groups = {(experiment,point,arm) for experiment in c['allowed_experiments']
                       for point,arm in [('sp','Littermate'),('ep','Control'),('ep','PD03_1')]}
    require({(r['Experiment'],r['Xpoint'],r['Treatment']) for r in selected} == expected_groups,
            'Missing or unexpected litter/point/arm')
    seen = {}
    unique = []
    for row in selected:
        require(row['Identity.km'] in CLASSES, 'Missing or unknown class')
        require((row['Xpoint'], row['Treatment']) in {('sp','Littermate'), ('ep','Control'), ('ep','PD03_1')}, 'Unexpected point/arm')
        require(all(math.isfinite(float(row[channel])) for channel in (c['N_channel'], c['G_channel'])), 'Nonfinite marker')
        key = (row['Embryo_ID'], row['Cell_ID'])
        if key in seen:
            require(row == seen[key], 'Conflicting duplicate cell')
        else:
            seen[key] = row
            unique.append(row)
    require(len(selected)-len(unique) == c['expected_exact_duplicate_rows'], 'Duplicate inventory changed')
    for point, prefix in [('sp','starting'), ('ep','endpoint')]:
        subset = [r for r in selected if r['Xpoint'] == point]
        require(len(subset) == c[f'expected_{prefix}_icm_rows'], 'Cell inventory changed')
        require(len({r['Embryo_ID'] for r in subset}) == c[f'expected_{prefix}_embryos'], 'Embryo inventory changed')
    return selected, unique


def audit_groups(rows, cfg):
    groups = defaultdict(list)
    for index, row in enumerate(rows):
        groups[('embryo', row['Xpoint'], row['Treatment'], row['Experiment'], row['Embryo_ID'])].append(index)
        groups[('litter_arm', row['Xpoint'], row['Treatment'], row['Experiment'])].append(index)
        groups[('pooled_point', row['Xpoint'])].append(index)
    out = []
    c = cfg['calibration']
    for key, indices in sorted(groups.items()):
        subset = [rows[i] for i in indices]
        points = [[float(r[c['N_channel']]), float(r[c['G_channel']])] for r in subset]
        labels = [r['Identity.km'] for r in subset]
        constraints = cut_feasibility(points, labels)
        for channel in constraints['channels']:
            if channel['conflict_witness'] is not None:
                witness = channel['conflict_witness']
                witness['low_record'] = {k:subset[witness['low_row']][k] for k in ('Embryo_ID','Cell_ID','Identity.km')}
                witness['high_record'] = {k:subset[witness['high_row']][k] for k in ('Embryo_ID','Cell_ID','Identity.km')}
        counts = {name:labels.count(name) for name in CLASSES}
        out.append(dict(group=list(key), rows=len(subset), classes=counts,
            missing_classes=[name for name in CLASSES if not counts[name]],
            dp_dn_coexist=bool(counts['DP'] and counts['DN']), constraints=constraints))
    return out


def summarize_groups(groups):
    summary = []
    for kind, point in sorted({(r['group'][0], r['group'][1]) for r in groups}):
        subset = [r for r in groups if r['group'][:2] == [kind, point]]
        summary.append(dict(kind=kind, point=point, groups=len(subset),
            exactly_rectangular=sum(r['constraints']['feasible'] for r in subset),
            dp_dn_coexist=sum(r['dp_dn_coexist'] for r in subset),
            one_sided_channels=sum(c['lower_inclusive'] is None or c['upper_exclusive'] is None
                                   for r in subset for c in r['constraints']['channels'])))
    return summary


def check_duplicate_invariance(primary, unique):
    require([r['group'] for r in primary] == [r['group'] for r in unique], 'Duplicate removal changed groups')
    for a,b in zip(primary,unique):
        require(a['missing_classes'] == b['missing_classes'] and a['dp_dn_coexist'] == b['dp_dn_coexist'],
                'Duplicate removal changed support')
        for ca,cb in zip(a['constraints']['channels'],b['constraints']['channels']):
            require(all(ca[k] == cb[k] for k in ('channel','feasible','lower_inclusive','upper_exclusive','signed_margin')),
                    'Duplicate removal changed cut constraints')


def stationary_sets(cfg):
    summary, review = read(PUBLISHED), read(REVIEW)
    require(summary['numerical_checks_passed'] and review['passed'], 'Published source not accepted')
    require(review['summary_sha256'] == sha(PUBLISHED), 'Published review/summary mismatch')
    c = cfg['stationary_comparison']
    rows = [r for r in summary['cases'] if r['arm'] == 'published' and r['variant'] == 'Radau_tighter']
    require(len(rows) == cfg['execution']['expected_published_roots'], 'Wrong root count')
    require({r['start'] for r in rows} == set(c['published_starts']), 'Unexpected source starts')
    require(all(r['root']['accepted'] and r['root']['verified'] for r in rows), 'Unaccepted saved root')
    published = [[r['root']['state'][1], r['root']['state'][0]] for r in rows]
    alpha, K = c['current_alpha'], c['current_K']
    current = [[alpha*f, K*(1/f-1)**.25/math.sqrt(1+(alpha*f)**2)]
               for f in c['current_N_illustration_fractions']]
    output = {}
    for name, points in [('current_locus_illustration',current), ('three_found_published_roots',published)]:
        ordered = sorted(points)
        require(all(a[0] < b[0] and a[1] > b[1] for a,b in zip(ordered,ordered[1:])), 'Points not strictly inverse ordered')
        enumeration = enumerate_quadrants(points)
        require(enumeration['cut_placement_count'] <= cfg['execution']['maximum_cut_regions_per_model'], 'Cut budget exceeded')
        require(not enumeration['dp_dn_coexistence'], 'Antitone theorem check failed')
        output[name] = dict(points_N_G=points, enumeration=enumeration)
    output['count_vectors_equal'] = [x['counts'] for x in output['current_locus_illustration']['enumeration']['combinations']] == [x['counts'] for x in output['three_found_published_roots']['enumeration']['combinations']]
    return output


def synthetic_witness(cfg):
    w = cfg['synthetic_identifiability_witness']
    observed = classify_quadrants(w['raw_points'], w['raw_thresholds'])
    maps = []
    for cuts in w['latent_cuts']:
        mapped = reanchored_sigmoid_map(w['raw_points'], w['raw_thresholds'], cuts, w['positive_widths'], w['alpha'])
        labels = classify_quadrants(mapped, cuts)
        require(labels == observed, 'Manufactured observed labels changed')
        maps.append(dict(latent_cuts=cuts, mapped_points=mapped.tolist(), observed_labels=labels,
                         fixed_latent_label=classify_quadrants([w['unchanged_latent_point']],cuts)[0]))
    require([r['fixed_latent_label'] for r in maps] == ['DP','DN'], 'Missing ambiguity witness')
    return dict(observed_points=w['raw_points'], observed_labels=observed,
                fixed_latent_point=w['unchanged_latent_point'], maps=maps,
                interpretation='Synthetic non-identification witness, not calibrated uncertainty or a circuit prediction')


def make_report(result):
    lines = ['# Four-class attainability: complete; model comparison blocked', '',
        'Both inverse-ordered three-point sets permit DP alone and DN alone, but never both together under a common noiseless quadrant rule. Their attainable count vectors are identical. The current curve points are synthetic illustrations; the comparator points are its three previously found roots, not a population or complete attractor survey.', '',
        '| Reconstruction grouping | Sample point | Groups | Exactly rectangular | DP and DN present | One-sided channel intervals |',
        '| --- | --- | ---: | ---: | ---: | ---: |']
    for row in result['primary']['summary']:
        lines.append(f"| {row['kind']} | {row['point']} | {row['groups']} | {row['exactly_rectangular']} | {row['dp_dn_coexist']} | {row['one_sided_channels']} |")
    lines += ['', 'Exact rectangular feasibility only asks whether fixed author labels can be reconstructed. Failure does not reject a biological mechanism; success does not identify activity units. Starting and endpoint samples are separate scales and different embryos. Four reused experimental litters are the replication units.', '',
        f"Removing the one exact duplicate changes {result['deduplication']['feasibility_changes']} group feasibility decisions. No labels, thresholds, kinetics or noise amplitudes were trained or selected.", '',
        'A manufactured re-anchored mapping preserves all four observed labels while one unchanged latent point changes DP to DN. This demonstrates an ambiguity in the model-to-marker interpretation; it is not an estimated error model.', '',
        '**Decision: blocked_measurement_map.** Do not fit a response clock or score either circuit from these results. A justified joint-classifier/unit map, separate starting initialization and independent observation uncertainty remain missing. No new dynamics, roots, histories, late Saiz data or reserved NG outcomes were used. Earlier failures remain unchanged.', '',
        'Protocol, executable/test copies and input hashes precede scoring in registration.json. Full per-group intervals and contradictory source-row witnesses are retained in result.json. Close this audit without a rescue classifier, cut/noise sweep or new mechanics run.', '']
    return '\n'.join(lines)


def run(output):
    cfg = read(PROTOCOL)
    validate_protocol(cfg)
    require(not output.exists(), 'Refuse output overwrite')
    for path, expected in cfg['inputs_sha256'].items():
        require(sha(path) == expected, 'Changed allowed input: '+path)
    sources = [Path(__file__).resolve(), REPO/'benchmarks/stage_response/quadrant_feasibility.py',
               REPO/'tests/test_quadrant_feasibility.py', REPO/'tests/test_four_class_attainability.py',
               PROTOCOL, REPO/'docs/four_class_attainability.md']
    pins = {str(p.relative_to(REPO)):sha(p) for p in sources}
    output.mkdir(parents=True, exist_ok=False)
    for source in sources:
        dest = output/'source'/source.relative_to(REPO)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, dest)
    write(output/'registration.json', dict(created_utc=datetime.now(timezone.utc).isoformat(),
        registered_before_new_reconstruction=True, prior_exploration=cfg['prior_knowledge'],
        source_sha256=pins, inputs_sha256=cfg['inputs_sha256']))
    try:
        begin = time.monotonic()
        primary_rows, unique_rows = validate_rows(read(CALIBRATION),cfg)
        primary = audit_groups(primary_rows,cfg)
        unique = audit_groups(unique_rows,cfg)
        require(Counter(r['group'][1] for r in primary) == cfg['calibration']['expected_reconstruction_groups'],
                'Reconstruction group inventory changed')
        check_duplicate_invariance(primary,unique)
        result = dict(complete=True, numerical_checks_passed=True,
            model_comparison_status='blocked_measurement_map',
            primary=dict(groups=primary, summary=summarize_groups(primary)),
            deduplicated=dict(groups=unique, summary=summarize_groups(unique)),
            deduplication=dict(removed_rows=len(primary_rows)-len(unique_rows),
                feasibility_changes=sum(a['constraints']['feasible'] != b['constraints']['feasible'] for a,b in zip(primary,unique))),
            stationary_sets=stationary_sets(cfg), synthetic_witness=synthetic_witness(cfg),
            experimental_litters=4, new_histories=0, new_dynamics=0, new_roots=0,
            new_parameter_fits=0, classifier_trained=False, late_Saiz_opened=False, reserved_NG_opened=False)
        require(result['stationary_sets']['count_vectors_equal'], 'Inverse three-point sets disagree')
        require(all(sha(REPO/p) == pin for p,pin in pins.items()), 'Executing source changed')
        require(all(sha(p) == pin for p,pin in cfg['inputs_sha256'].items()), 'Input changed during analysis')
        result.update(seconds=time.monotonic()-begin,
                      peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
        write(output/'result.json', result)
        with (output/'report.md').open('x') as stream:
            stream.write(make_report(result))
        write(output/'completion.json', dict(complete=True, numerical_checks_passed=True,
            model_comparison_status='blocked_measurement_map', result_sha256=sha(output/'result.json'),
            report_sha256=sha(output/'report.md'), registration_sha256=sha(output/'registration.json')))
        return result
    except Exception as error:
        write(output/'failure.json',dict(error_type=type(error).__name__,message=str(error),automatic_retry=False))
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--execute',action='store_true',required=True)
    args = parser.parse_args()
    result = run(args.output)
    print(json.dumps({k:v for k,v in result.items() if k not in ('primary','deduplicated','stationary_sets','synthetic_witness')},indent=2))


if __name__ == '__main__':
    main()
