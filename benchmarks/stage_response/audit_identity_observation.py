"""Independent saved-data reader for the ordinal marker assay; no solver imports."""
import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def direct_probability(treated, control, orientation):
    # Direct pair enumeration, independent of the runner's sorted-rank method.
    credit = sum(2 if orientation*(x-y) > 0 else 1 if x == y else 0
                 for x in treated for y in control)
    return Fraction(credit, 2*len(treated)*len(control))


def audit(root):
    root = Path(root)
    load = lambda p: json.loads(Path(p).read_text())
    registration = load(root/'registration.json')
    result = load(root/'result.json')
    completion = load(root/'completion.json')
    checks = 0

    def check(ok, label):
        nonlocal checks
        checks += 1
        if not ok:
            raise ValueError(label)

    check(sha(root/'result.json') == completion['result_sha256'], 'Result integrity')
    check(sha(root/'registration.json') == completion['registration_sha256'], 'Registration integrity')
    snapshots = {}
    for index, (original, expected) in enumerate(registration['sources_sha256'].items()):
        path = root/'source'/f'{index:02d}-{Path(original).name}'
        check(sha(path) == expected, 'Source snapshot integrity: '+original)
        snapshots[Path(original).name] = path
    cfg = load(snapshots['identity_observation_protocol.json'])
    rows = [r for r in load(snapshots['calibration_cells.json']) if r['Xpoint'] == 'ep' and r['TE_ICM'] == 'ICM']
    unique = list({(r['Embryo_ID'], r['Cell_ID']):r for r in rows}.values())
    check(len(rows) == 941 and len(unique) == 940, 'Row/duplicate inventory')
    for name, summary in result['analyses'].items():
        data = unique if name.startswith('deduplicated') else rows
        raw = name.endswith('raw') or name == 'raw_sensitivity'
        groups = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
        for row in data:
            groups[row['Experiment']][row['Treatment']][row['Embryo_ID']].append(row)
        totals = defaultdict(list)
        check(len(summary['litters']) == 4, name+' litter count')
        for litter in summary['litters']:
            e = litter['experiment']
            control, treated = groups[e]['Control'], groups[e]['PD03_1']
            for marker, orientation in (('N', 1), ('G', -1)):
                channel = cfg['observable'][marker]['raw' if raw else 'corrected']
                total = Fraction(0)
                difference_mass = defaultdict(Fraction)
                for t in treated.values():
                    x = [float(r[channel]) for r in t]
                    for c in control.values():
                        y = [float(r[channel]) for r in c]
                        total += direct_probability(x, y, orientation)/(len(treated)*len(control))
                        if not raw:
                            w = Fraction(1, len(treated)*len(control)*len(x)*len(y))
                            for xv in x:
                                for yv in y:
                                    difference_mass[orientation*(xv-yv)] += w
                saved = litter['components'][marker]
                p = saved['probability']
                check(total == Fraction(p['numerator'], p['denominator']), name+' exact probability')
                check(float(total) == p['value'], name+' float probability')
                expected_direction = 'hypothesized' if total > Fraction(1,2) else 'opposite' if total < Fraction(1,2) else 'no_ordinal_shift'
                check(saved['direction'] == expected_direction, name+' direction')
                if not raw:
                    lo, hi = saved['oriented_difference_half_mass_interval_log_units']
                    check(sum(difference_mass.values()) == 1, name+' exact total difference mass')
                    check(sum(w for x,w in difference_mass.items() if x < lo) < Fraction(1,2) <=
                          sum(w for x,w in difference_mass.items() if x <= lo), name+' lower half-mass boundary')
                    check(sum(w for x,w in difference_mass.items() if x < hi) <= Fraction(1,2) <
                          sum(w for x,w in difference_mass.items() if x <= hi), name+' upper half-mass boundary')
                totals[marker].append((e,total))
        for marker, values in totals.items():
            overall = summary['overall'][marker]
            mean = sum((v for _,v in values), Fraction(0))/4
            p = overall['equal_litter_mean']
            check(mean == Fraction(p['numerator'],p['denominator']), name+' equal-litter mean')
            check(overall['litter_range'] == [float(min(v for _,v in values)),float(max(v for _,v in values))], name+' range')
            for item in overall['leave_one_litter_out']:
                expected = sum((v for e,v in values if e != item['omitted_litter']),Fraction(0))/3
                p = item['probability']
                check(expected == Fraction(p['numerator'],p['denominator']), name+' omitted-litter mean')
    check(result['comparison']['ready'] is False and result['comparison']['new_integrations'] == 0,
          'No unqualified circuit comparison')
    check(not result['late_outcomes_opened'] and not result['reserved_reporter_outcomes_opened'], 'Protected outcomes')
    return dict(passed=True, checks=checks, result_sha256=sha(root/'result.json'),
                integrations=0, fits=0, method='Independent direct cell-pair enumeration with exact nested rational weights')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--write-report', action='store_true')
    args = parser.parse_args()
    report = audit(args.root)
    if args.write_report:
        with (args.root/'independent_audit.json').open('x') as stream:
            json.dump(report,stream,indent=2)
            stream.write('\n')
    print(json.dumps(report,indent=2))
