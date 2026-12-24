"""Block receptor input in individual pulse-selected families after withdrawal."""
import argparse
import json
from pathlib import Path

import numpy as np

from embryo.reporting import write_json
from . import zygote_single_cell_pulse as S
from .zygote_sham_ligand_replay import audit_ordinary


OUTPUT = S.OUTPUT.parent / 'zygote-single-cell-sensing-off-v1'
PROTOCOL = S.B.REPO / 'docs/zygote_ligand_sensing_off_protocol.md'


def add_arms(initial, levels, names, targets):
    copies, arms, input_levels = [], list(names), [levels]
    for prefix, pulsed in (('pulsed_off', True), ('sham_off', False)):
        offset = len(arms)
        copies.append([(offset+i, *target[1:]) for i, target in enumerate(targets)])
        indices = [t[0] if pulsed else t[4] for t in targets]
        input_levels.append(levels[:, indices])
        arms.extend(f'{prefix}_{t[1]}_{t[2]}' for t in targets)
    # All cells of a given cue sign have the same initial preparation.
    origins = [t[0] for t in targets]
    return (np.concatenate((initial, initial[origins], initial[origins])),
            np.column_stack(input_levels), arms, *copies)


def exact_marker_audit(case, samples, values, target_groups, c):
    """Independent closed-form amount solution on each linear-volume segment."""
    by_family = [{t[2]:t[0] for t in targets if t[1] == sign}
                 for targets in target_groups for sign in ('plus','minus')]
    addresses = {i:a for s in samples for i,a in zip(s['ids'], s['addresses'], strict=True)}
    errors = np.zeros(2)
    n = g = None
    with np.load(S.ROOT/case/'moving-latest.npz') as z:
        events = json.loads(str(z['reg_metadata']))['events']
        for j in range(len(events)+1):
            ids = z[f'native_ids_{j}'].tolist()
            slots = np.array([S.address_slot(addresses[i]) for i in ids])[:,None]
            arms = np.array([[group[addresses[i][:5]] for group in by_family] for i in ids])
            rows = {round(s['time'],12):k for k,s in enumerate(samples)
                    if s['time'] >= S.WITHDRAW and s['ids'] == ids}
            volumes = {t:np.array(samples[k]['volumes']) for t,k in rows.items()}
            volumes.update({round(t,12):v for t,v in zip(z[f'native_times_{j}'],z[f'native_v_{j}'],strict=True)
                            if t >= S.WITHDRAW})
            last_t = None
            for t, v in sorted(volumes.items()):
                v = v[:,None]
                if n is None:
                    if t != S.WITHDRAW:
                        raise ValueError('Missing withdrawal state')
                    n = values[rows[t], arms, 0, slots]*v
                    g = values[rows[t], arms, 1, slots]*v
                elif last_t is not None:
                    h = t-last_t
                    weight = -np.expm1(-h)
                    n = np.exp(-h)*n + c['alpha']*(weight*last_v + (1-weight/h)*(v-last_v))
                    g *= np.exp(-h / c['tau_g'])
                if t in rows:
                    k = rows[t]
                    for marker, amount in enumerate((n,g)):
                        errors[marker] = max(errors[marker], S.maxlog(amount/v, values[k,arms,marker,slots]))
                last_t, last_v = t, v
            if j < len(events):
                transfer = np.array(events[j]['transfer'])
                n, g = transfer@n, transfer@g
    return dict(N_max_log=errors[0], G_max_log=errors[1])


def summarize(report, samples, values, ordinary, pulse_off, sham_off, born, c):
    case, variant = report['case'], report['variant']
    control = audit_ordinary(case, variant, report, values)
    times = np.array([s['time'] for s in samples])
    families, counts = S.score(times, values, pulse_off, born, c)
    labels = S.categories(values, c)
    k0 = int(np.flatnonzero(times == S.WITHDRAW)[0])
    paired_error = 0.
    for native, treated, unpulsed in zip(ordinary, pulse_off, sham_off, strict=True):
        src, side, addr, origin, sham = native
        arm, untreated_arm = treated[0], unpulsed[0]
        mom = S.address_slot(addr)
        children = [S.address_slot(addr+s) for s in '01']
        active = np.isfinite(values[k0,arm,0])
        for a,b in ((arm,src), (untreated_arm,sham)):
            paired_error = max(paired_error, S.maxlog(values[k0,a][:,active],values[k0,b][:,active]))
        row = families[f'{side}_{addr}']
        if row['withdrawal'] != -origin or labels[k0,untreated_arm,mom] != origin:
            raise ValueError('Pulse or sham state differs at withdrawal')
        mother = (times >= S.WITHDRAW) & np.isfinite(values[:,arm,0,mom])
        mother_times = np.r_[times[mother], row['birth_time']]
        mother_labels = np.r_[labels[mother,arm,mom], row['before_division']]
        for key, criterion in (('first_maternal_loss',mother_labels != -origin),
                               ('first_maternal_return',mother_labels == origin)):
            row[key] = float(mother_times[criterion][0]) if criterion.any() else None
        retained, restored, reads = [], [], []
        for slot, newborn in zip(children,row['newborn'],strict=True):
            present = np.isfinite(values[:,arm,0,slot])
            course = np.r_[newborn,labels[present,arm,slot]]
            retained.append(bool(np.all(course == -origin)))
            restored.append(bool(np.any(course == origin)))
            reads.append(int(present.sum()))
        row.update(daughter_retained_every_reading=retained, daughter_ever_original=restored,
                   daughter_readings=reads, sham_off_end=labels[-1,untreated_arm,children],
                   ordinary_end=labels[-1,src,children], end=labels[-1,arm,children])
        key = f"{side}_{'N_to_G' if origin == 1 else 'G_to_N'}"
        count = counts[key]
        count['families_'+('neither','one','both')[sum(retained)]+'_always_switched'] += 1
        count['daughters_ever_original'] += sum(restored)
        count['daughters_intermediate_at_end'] += int(np.sum(row['end'] == 0))
        count['end_sisters_disagree'] += int(row['end'][0] != row['end'][1])
        count['sham_off_end_N_high'] += int(np.sum(row['sham_off_end'] == 1))
        count['daughter_readings'] += sum(reads)
    report.update(families=families, counts=counts, ordinary_control=control,
                  max_log_at_withdrawal=paired_error, protocol_sha256=S.B.sha(PROTOCOL),
                  driver_sha256=S.B.sha(Path(__file__)))
    if variant in ('primary','half_step'):
        report['exact_markers'] = exact_marker_audit(case, samples, values, [pulse_off,sham_off], c)


def compare(a,b):
    difference = S.compare(a,b)
    for key,row in a['families'].items():
        for field in ('daughter_retained_every_reading','daughter_ever_original','sham_off_end','ordinary_end'):
            difference['disagreements'][field] += int(np.sum(np.array(row[field]) != b['families'][key][field]))
    return difference


def assess(root):
    runs = {case:{v:S.B.read(root/case/f'{v}.json') for v in S.VARIANTS} for case in S.CASES}
    checks = {f'{case}_{v}':compare(group['primary'],group[v]) for case,group in runs.items()
              for v in ('half_step','thin_geometry')}
    checks['mechanical_clocks'] = compare(*(runs[case]['primary'] for case in S.CASES))
    controls = {}
    for case,group in runs.items():
        for name,r in group.items():
            a,b = r['audit'],r['ordinary_control']
            controls[f'{case}_{name}'] = (
                max(v for k,v in a.items() if k.endswith('max_log')) < .01
                and all(v == 0 for k,v in a.items() if k.endswith('disagreements'))
                and a['ligand_budget'] < 1e-8 and not any(b['disagreements'].values())
                and b['max_daughter_log'] < 1e-10 and b.get('max_log_all_ordinary_and_sham',0.) < 1e-10
                and r['max_log_at_withdrawal'] < 1e-10
                and all(e < 1e-4 for e in r.get('exact_markers',{}).values()))
    passed = all(controls.values()) and all(not any(x['disagreements'].values()) and
                                             x['max_daughter_log'] < .01 for x in checks.values())
    write_json(root/'comparison.json', dict(passed=passed, controls=controls, checks=checks,
               counts={case:g['primary']['counts'] for case,g in runs.items()},
               exact_markers={case:g['primary']['exact_markers'] for case,g in runs.items()}))
    print('Acceptance checks passed:',passed,flush=True)
    if not passed:
        raise ValueError('See comparison.json for numerical checks')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', choices=[*S.CASES,'assess'])
    p.add_argument('--output', type=Path, default=OUTPUT)
    args = p.parse_args()
    if args.case == 'assess':
        assess(args.output)
    else:
        for v in S.VARIANTS:
            S.replay(args.case,v,args.output/args.case,sensing_off=True)
