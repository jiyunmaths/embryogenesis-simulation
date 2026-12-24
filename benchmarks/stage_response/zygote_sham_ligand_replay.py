"""Replay untreated local ligand in a previously pulsed mother and her daughters."""
import argparse
from collections import Counter
from pathlib import Path

import numpy as np

from embryo.reporting import write_json
from . import zygote_single_cell_pulse as S


OUTPUT = S.OUTPUT.parent / 'zygote-single-cell-sham-ligand-v1'
PROTOCOL = S.B.REPO / 'docs/zygote_sham_ligand_replay_protocol.md'


def add_arms(initial, levels, names, targets):
    old = [arm for arm, *_ in targets]
    new = [(len(names)+i, *target[1:]) for i, target in enumerate(targets)]
    return (np.concatenate((initial, initial[old])), np.column_stack((levels, levels[:, old])),
            names + ['sham_ligand_' + names[k] for k in old], new)


def donor_indices(addresses, targets):
    """Row-matched sham for each live target, changing membership at its own division."""
    by_address = {address:i for i,address in enumerate(addresses)}
    triples = []
    for arm, _, parent, _, sham in targets:
        if parent in by_address:
            live = [parent]
            if any(parent + suffix in by_address for suffix in '01'):
                raise ValueError('Mother and daughter both present')
        else:
            live = [parent+'0', parent+'1']
        triples.extend((by_address[addr], arm, sham) for addr in live)
    return np.array(triples, dtype=int).T


def audit_ordinary(case, variant, ordinary, concentrations):
    path = S.OUTPUT / case
    previous = S.B.read(path/f'{variant}.json')
    checks = S.compare(ordinary, previous)
    checks['source_sha256'] = S.B.sha(path/f'{variant}.json')
    if variant == 'primary':
        with np.load(path/'primary-trajectories.npz') as z:
            old = z['concentrations']
        now = concentrations[:, :old.shape[1]]
        if not np.array_equal(np.isfinite(now), np.isfinite(old)):
            raise ValueError('Changed cell availability in the native-sensing control')
        mask = np.isfinite(old)
        checks['max_log_all_ordinary_and_sham'] = S.maxlog(now[mask], old[mask])
    return checks


def summarize(report, times, values, targets, replays, born, c):
    native = audit_ordinary(report['case'], report['variant'], report, values)
    families, totals = S.score(times, values, replays, born, c)
    labs = S.categories(values, c)
    withdrawal = int(np.flatnonzero(times == S.WITHDRAW)[0])
    end = -1
    exposure = {}
    paired_withdrawal = 0.
    for target, replay in zip(targets, replays, strict=True):
        arm, side, address, origin, sham = target
        new = replay[0]
        label = f'{side}_{address}'
        f = families[label]
        mom = S.address_slot(address)
        children = [S.address_slot(address+s) for s in '01']
        active = np.isfinite(values[withdrawal, arm, 0])
        paired_withdrawal = max(paired_withdrawal, S.maxlog(values[withdrawal, new][:, active],
                                                            values[withdrawal, arm][:, active]))
        max_exposure = 0.
        daughter_labels = []
        for cell in (mom, *children):
            active = (times >= S.WITHDRAW) & np.isfinite(values[:, arm, 0, cell])
            if not active.any():
                raise ValueError('No post-withdrawal exposure for target')
            sham_f = values[active, sham, 2, cell]
            usual_f = values[active, arm, 2, cell]
            max_exposure = max(max_exposure, S.maxlog(sham_f, usual_f))
            if cell != mom:
                daughter_labels.append(labs[active, new, cell])
        # Include exact newborn profiles in addition to the regular observations.
        retained = [x == -origin and np.all(series == -origin)
                    for x, series in zip(f['newborn'], daughter_labels, strict=True)]
        original_ever = [x == origin or np.any(series == origin)
                         for x, series in zip(f['newborn'], daughter_labels, strict=True)]
        readings = [len(series) for series in daughter_labels]
        other = [i for i in range(32, 96) if i not in children]
        if f['withdrawal'] != -origin:
            raise ValueError('Precondition failed: ordinary pulse did not switch the target')
        f.update(daughter_retained_every_reading=retained, daughter_ever_original=original_ever,
                 regular_daughter_readings=readings, max_log_sham_vs_ordinary_ligand=max_exposure,
                 max_log_end_marker_change_vs_ordinary=S.maxlog(values[end, new, :2][:, children],
                                                               values[end, arm, :2][:, children]))
        key = f"{side}_{'N_to_G' if origin == 1 else 'G_to_N'}"
        count = totals[key]
        count['families_'+('neither','one','both')[sum(retained)]+'_always_switched'] += 1
        count['daughters_ever_original'] += sum(original_ever)
        count['daughters_intermediate_at_end'] += int(np.sum(labs[end, new, children] == 0))
        count['regular_daughter_readings'] += sum(readings)
        count['untreated_different_from_ordinary_at_end'] += int(np.sum(labs[end,new,other] != labs[end,arm,other]))
        exposure.setdefault(key, []).append(max_exposure)
    report.update(families=families, counts=totals, ordinary_control=native,
                  input_log_difference_at_withdrawal=paired_withdrawal,
                  range_of_target_max_log_exposure_change={k:[min(v),max(v)] for k,v in exposure.items()},
                  protocol_sha256=S.B.sha(PROTOCOL), driver_sha256=S.B.sha(Path(__file__)))


def assess(root):
    runs = {case:{v:S.B.read(root/case/f'{v}.json') for v in S.VARIANTS} for case in S.CASES}
    checks = {}
    for case, variants in runs.items():
        for kind in ('half_step','thin_geometry'):
            checks[f'{case}_{kind}'] = compare(variants['primary'], variants[kind])
    checks['mechanical_clocks'] = compare(*(runs[k]['primary'] for k in S.CASES))
    controls = {}
    for case, variants in runs.items():
        for kind, r in variants.items():
            a, b = r['audit'], r['ordinary_control']
            controls[f'{case}_{kind}'] = (
                all(v == 0 for k,v in a.items() if k.endswith('disagreements'))
                and max(v for k,v in a.items() if k.endswith('max_log')) < .01
                and a['ligand_budget'] < 1e-8
                and not any(b['disagreements'].values()) and b['max_daughter_log'] < 1e-10
                and b.get('max_log_all_ordinary_and_sham', 0.) < 1e-10
                and r['input_log_difference_at_withdrawal'] < 1e-10
                and all(v[0] > 1e-8 for v in r['range_of_target_max_log_exposure_change'].values()))
    passed = all(controls.values()) and all(
        not any(x['disagreements'].values()) and x['max_daughter_log'] < .01 for x in checks.values())
    result = dict(passed=passed, controls=controls, checks=checks,
                  counts={case:v['primary']['counts'] for case,v in runs.items()},
                  exposure={case:v['primary']['range_of_target_max_log_exposure_change']
                            for case,v in runs.items()})
    write_json(root/'comparison.json', result)
    print('All acceptance checks passed:', passed, flush=True)
    if not passed:
        raise ValueError('See comparison.json for failing checks')


def compare(a, b):
    result = S.compare(a, b)
    for k, row in a['families'].items():
        for field in ('daughter_retained_every_reading', 'daughter_ever_original'):
            result['disagreements'][field] += int(np.sum(np.asarray(row[field]) != b['families'][k][field]))
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=[*S.CASES, 'assess'])
    p.add_argument('--output', type=Path, default=OUTPUT)
    args = p.parse_args()
    if args.case == 'assess':
        assess(args.output)
    else:
        for variant in S.VARIANTS:
            S.replay(args.case, variant, args.output/args.case, sham_replay=True)
