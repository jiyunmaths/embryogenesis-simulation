"""Track observed pulse switches and recovery in individually matched families."""
import numpy as np

from .zygote_profile_persistence import ARMS, END, WITHDRAW, categories


def trace(case, records, births, chemistry, *, parts=2):
    times = np.array([row['time'] for row in records])
    if (len(times) != 161 or not np.allclose(times, np.linspace(24., END, 161), atol=1e-10, rtol=0)
            or set(births) != set(records[0]['addresses']) or len(set(records[-1]['addresses'])) != 64):
        raise ValueError('Incomplete registered observation times, births or descendants')
    sign = categories(np.array(records[0][f'y{parts}']), chemistry)
    labels = [categories(np.array(r[f'y{parts}']), chemistry) for r in records]
    address_indices = [{a: i for i, a in enumerate(r['addresses'])} for r in records]
    pulse_index = int(np.argmin(abs(times - WITHDRAW)))
    families = {}
    totals = {}
    for k, (side, arm) in enumerate(ARMS):
        key = f'{side}_{arm}'
        families[key] = {}
        totals[key] = {}
        for origin, name in ((1, 'N'), (-1, 'G')):
            count = dict(mothers=0, switched_at_withdrawal=0, original_at_withdrawal=0,
                         intermediate_at_withdrawal=0, ever_opposite_during_pulse=0,
                         maternal_recovery_before_division=0, both_daughters=0, one_daughter=0,
                         neither_daughter=0, censored_families=0, sham_both_retain=0)
            for i, address in enumerate(records[0]['addresses']):
                if sign[k, i] != origin:
                    continue
                entry = births[address]
                w = int(labels[pulse_index][k, address_indices[pulse_index][address]])
                switched = w == -origin
                before = int(entry[f'labels{parts}'][k])
                reached = any(row[k, mapping[address]] == -origin for row, mapping in
                              zip(labels[:pulse_index+1], address_indices[:pulse_index+1]))
                daughter_profiles = {}
                observed = []
                for suffix in '01':
                    child = address + suffix
                    observations = []
                    for moment in (entry['time']+1, entry['time']+3, END):
                        j = int(np.searchsorted(times, moment - 1e-10))
                        if j == len(times) or child not in address_indices[j]:
                            observations.append(None)
                        else:
                            idx = address_indices[j][child]
                            observations.append(dict(time=float(times[j]), label=int(labels[j][k, idx]),
                                                     NGF=np.asarray(records[j][f'y{parts}'])[k, :, idx].tolist()))
                    daughter_profiles[child] = observations
                    observed.append(None if any(v is None for v in observations) else
                                    all(v['label'] == origin for v in observations))
                category = 'censored' if None in observed else ('neither', 'one', 'both')[sum(observed)]
                families[key][address] = dict(origin=origin, withdrawal=w, ever_opposite=bool(reached),
                    birth_time=entry['time'], before_division=before, daughters=daughter_profiles,
                    daughters_sustaining_origin=category, recovery_eligible=switched)
                count['mothers'] += 1
                count['switched_at_withdrawal'] += switched
                count['original_at_withdrawal'] += w == origin
                count['intermediate_at_withdrawal'] += w == 0
                count['ever_opposite_during_pulse'] += bool(reached)
                count['maternal_recovery_before_division'] += switched and before == origin
                if switched:
                    field = {'both':'both_daughters','one':'one_daughter','neither':'neither_daughter',
                             'censored':'censored_families'}[category]
                    count[field] += 1
                count['sham_both_retain'] += arm == 'sham' and category == 'both'
            totals[key][name] = count
    return dict(case=case, families=families, counts=totals)


def compare(first, second):
    counts = dict(withdrawal=0, before_division=0, daughter_labels=0, daughter_presence=0,
                  family_category=0, eligible=0)
    max_log = 0.
    for arm, families in first['families'].items():
        for address, a in families.items():
            b = second['families'][arm][address]
            if a['origin'] != b['origin']:
                raise ValueError('Timestep pair has different starting assignments')
            for name in ('withdrawal', 'before_division'):
                counts[name] += a[name] != b[name]
            counts['family_category'] += a['daughters_sustaining_origin'] != b['daughters_sustaining_origin']
            counts['eligible'] += a['recovery_eligible'] != b['recovery_eligible']
            for child, course in a['daughters'].items():
                for obs, ref in zip(course, b['daughters'][child], strict=True):
                    if obs is None or ref is None:
                        counts['daughter_presence'] += obs != ref
                    else:
                        counts['daughter_labels'] += obs['label'] != ref['label']
                        max_log = max(max_log, float(np.max(abs(np.log(np.array(obs['NGF']) / ref['NGF'])))))
    return dict(disagreements=counts, max_daughter_log=max_log)
