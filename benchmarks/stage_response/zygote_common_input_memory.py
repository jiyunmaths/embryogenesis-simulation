"""Replay common-input pulse recovery across two archived 3D division waves."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
import time

import numpy as np
from scipy.integrate import solve_ivp

from . import entry_cue as E, entry_cue_native_check as native
from .zygote_single_cell_pulse import advance


ROOT = E.STUDIES.parent / 'benchmarks/zygote-common-input-memory-v2'
PROTOCOL = E.REPO / 'docs/zygote_common_input_memory_protocol.md'
STUDIES = {1202: 'whole-generation-feedback-h1202',
           1203: 'whole-generation-feedback-h1203-optimized-resume'}
START, PULSE, WITHDRAW, END = 16.2, 16.8, 17.3, 24.
COMMON = 4.5


@dataclass(frozen=True)
class Study:
    output: Path
    protocol: Path
    pulses: tuple[float, float]
    hold: float = 0.
    continuous: bool = False

    @property
    def withdrawal(self):
        return WITHDRAW+2.5 if self.continuous else WITHDRAW

    @property
    def end(self):
        return END+2.5 if self.continuous else END


MEMORY = Study(ROOT, PROTOCOL, (2., 5.8))
SWITCH = Study(ROOT.with_name('zygote-common-input-switch-v1'),
               PROTOCOL.with_name('zygote_common_input_switch_protocol.md'),
               (.25, 8.), 2.5)
CONTINUOUS = Study(ROOT.with_name('zygote-common-input-continuous-v1'),
                   PROTOCOL.with_name('zygote_common_input_continuous_protocol.md'),
                   SWITCH.pulses, continuous=True)


def archived_folder(h, clock):
    return E.STUDIES / STUDIES[h] / 'division' / f'h{h}_division_{clock}'


def advance_reference(state, geo, left, right, levels, c, *, fixed_volume=None):
    """Independently integrate N/G amounts. A clamp removes F from this subsystem."""
    def rhs(t, y):
        v = fixed_volume
        if v is None:
            i = np.searchsorted(geo.t, t, side='right')-1
            i = min(max(0,i),len(geo.t)-2)
            frac = (t-geo.t[i])/(geo.t[i+1]-geo.t[i])
            v = (1-frac)*geo.v[i]+frac*geo.v[i+1]
        v = v[:,None]
        a, b = y.reshape(state.shape)
        n, g = a/v, b/v
        return np.array([v*c['alpha']/(1+(levels*g/c['K']**2)**2)-a,
                         (v*levels/(1+n*n)-b)/c['tau_g']]).ravel()

    sol = solve_ivp(rhs, (left, right), state.ravel(), method='DOP853',
                    rtol=5e-10, atol=5e-13, max_step=.0125)
    if not sol.success or (sol.y <= 0).any():
        raise ValueError('Adaptive marker calculation failed')
    return sol.y[:, -1].reshape(state.shape)


def prepare_prefix(folder, history, events, mechanics, archive, c):
    initial = history[0]
    y = np.repeat(np.asarray(initial['paths']['2']['amounts'])[0, :, :, None], 3, axis=2)
    q, u = np.array(initial['q']), np.array(initial['u'])
    params = np.array([c[k] for k in ('eta', 'theta', 'alpha', 'K', 'tau_g', 'tau_f', 'length_squared')])
    peak_error = 0.
    count = 0
    for i in range(32):
        geo = E.R.REF.Geometry(archive, i)
        last = int(np.searchsorted(geo.t, START+1e-11, side='right'))
        rows = [r for r in history if r['ids'] == geo.ids and r['time'] <= START+1e-11]
        ix = np.array([np.argmin(abs(geo.t[:last]-r['time'])) for r in rows], dtype=np.int64)
        if any(abs(geo.t[k]-r['time']) > 1e-9 for r,k in zip(rows,ix,strict=True)):
            raise ValueError('Missing native prefix observations')
        y, saved = native.epoch(np.ascontiguousarray(y), geo.t[:last], geo.v[:last], geo.g[:last],
                                q, u, params, ix)
        for k, values, row in zip(ix, saved, rows, strict=True):
            measured = values[...,0]/E.R.REF.scales(geo.v[k], c['eta']).reshape(3,-1)
            expected = np.asarray(row['paths']['2']['concentrations'])[0]
            peak_error = max(peak_error, float(abs(np.log(measured/expected)).max()))
            count += 1
        if i == 31:
            if abs(geo.t[last-1]-START) > 1e-10 or peak_error >= .001:
                raise ValueError(f'Common-entry time or native anchor failed: {folder}, {peak_error}')
            return y[...,1:], q, u, peak_error, count
        event = events[i]
        T = np.asarray(event['transfer'])
        if (event['ids_before'] != geo.ids or event['time'] != geo.t[-1]
                or event['ids_after'] != archive[f'ids_{i+1}'].tolist()):
            raise ValueError('Prefix division order mismatch')
        np.testing.assert_allclose(T.sum(0), 1, rtol=0, atol=1e-12)
        y, q, u = np.ascontiguousarray(T@y), T@q, T@u
        if i == 0:
            for k, side in enumerate((1,-1), 1):
                aug = np.r_[y[:,:,k].ravel(), np.zeros(3)]
                aug, _ = E.apply_cue(aug, event['ids_after'], mechanics[i]['children'], .1, side)
                y[:,:,k] = aug[:-3].reshape(3,2)


def collect(store, key, y, v, ids, addresses):
    store[key] = {addresses[cell]:(y[:2,i]/v[i]).T.copy() for i,cell in enumerate(ids)}


def score(saved, events, study):
    """Apply each gate at the predeclared times, with all starting addresses."""
    model = E.network(1)

    def classify(ng):
        return int(model.classify(np.r_[ng,0.], E.PRIMARY)[0])

    families = []
    for event in events:
        parent, children = event['parent_address'], event['child_addresses']
        t = event['time']
        for j, sign in enumerate((1,-1)):
            origin = sign if parent[0] == '0' else -sign
            for index, level in enumerate(study.pulses,1):
                sham, arm = 3*j, 3*j+index
                labels = {}
                for key in ('entry','before_pulse','withdraw'):
                    values = saved[key][parent]
                    labels[key] = classify(values[arm])
                labels['mother_before_birth'] = classify(saved[(parent,'before')][parent][arm])
                times = ((parent,'after'), round(t+1,11), round(t+3,11), study.end)
                both = [[classify(saved[key][a][arm]) for a in children] for key in times]
                labels['both_daughters'] = both
                displacement = float(np.max(abs(np.log(saved['withdraw'][parent][arm]/
                                                       saved['withdraw'][parent][sham]))))
                end_error = float(max(np.max(abs(np.log(saved[study.end][a][arm]/
                                                        saved[study.end][a][sham]))) for a in children))
                sham_labels = [classify(saved[key][parent][sham])
                               for key in ('entry','before_pulse','withdraw',(parent,'before'))]
                sham_labels.extend(classify(saved[key][a][sham]) for key in times for a in children)
                sham_kept = bool(np.all(np.asarray(sham_labels) == origin))
                mother = labels['mother_before_birth'] == origin
                retained = bool(np.all(np.asarray(both)==origin))
                entered = labels['entry']==origin and labels['before_pulse']==origin
                family = dict(address=parent, sign=sign, origin=origin, input=float(level),
                    birth=t+study.hold, labels=labels, displacement=displacement, end_log_error=end_error,
                    entered=entered, sham_kept=sham_kept, effective=displacement>=.1,
                    mother_recovered=mother, daughters_retained=retained,
                    passed=entered and sham_kept and displacement>=.1 and mother and retained and end_error<.05)
                if study != MEMORY:
                    other_sham = 3*(1-j)
                    reciprocal_error = max(np.max(abs(np.log(saved[study.end][a][arm]/
                                                               saved[study.end][a][other_sham]))) for a in children)
                    family.update(switched_at_withdrawal=labels['withdraw']==-origin,
                                  mother_kept_switch=labels['mother_before_birth']==-origin,
                                  daughters_kept_switch=bool(np.all(np.asarray(both)==-origin)),
                                  reciprocal_sham_end_log_error=float(reciprocal_error))
                families.append(family)
    return families


def run(case, study=MEMORY):
    h, clock = case
    folder = archived_folder(h,clock)
    if study.continuous:
        folder = study.output/'geometry'/f'h{h}-{clock}'
        if not (folder/'complete.json').exists():
            raise ValueError('Continuous geometry has not passed its mechanical checks')
    c = E.chemistry()
    history, events, mechanics = (E.R.read(folder/name) for name in
                                   ('history.json','events.json','mechanical-events.json'))
    addresses = {history[0]['ids'][0]: ''}
    for m in mechanics:
        parent = addresses[m['parent']]
        if m['parent_address'] != parent or m['child_addresses'] != [parent+'0',parent+'1']:
            raise ValueError('Archived lineage addresses disagree with ancestry')
        addresses.update(zip(m['children'], m['child_addresses'], strict=True))
    if len(events) != 63 or len(mechanics)!=63 or len({m['parent_address'] for m in mechanics[31:]}) != 32:
        raise ValueError('Incomplete archived division wave')
    if min(e['time'] for e in events[31:]) <= study.withdrawal:
        raise ValueError('A mother divided before the pulse was withdrawn')
    clock_step = .001875 if clock == 'fine' else .0009375
    pulse_levels = np.tile([COMMON, *study.pulses], 2)
    saved, independent = {}, {}
    with np.load(folder/'native-geometry.npz') as archive:
        y, q, u, prefix, observations = prepare_prefix(folder, history, events, mechanics, archive, c)
        print(f'{h} {clock}: validated {observations} prefix samples, maximum log error {prefix:.3g}', flush=True)
        y = np.repeat(y,3,axis=2).copy()
        ref = y[:2].copy()
        initial = y[2].sum(0)
        budget = np.zeros_like(initial)
        worst_budget, worst_ref, worst_time = 0., 0., START
        special = {PULSE:'before_pulse',study.withdrawal:'withdraw',study.end:study.end}
        for e in events[31:]:
            for lag in (1.,3.):
                t = round(e['time']+lag,11)
                special[t] = t

        for i in range(31,64):
            geo = E.R.REF.Geometry(archive, i)
            left = max(START, geo.t[0])
            right = min(study.end, geo.t[-1])
            if i == 63 and right != study.end:
                raise ValueError('Final geometry does not bracket the scored endpoint')
            knots = sorted({left,right} | {t for t in special if left<t<right} |
                           {float(t) for t in np.arange(START,study.end,.009375) if left+1e-10<t<right-1e-10
                            and all(abs(t-k)>1e-10 for k in special)})
            v, g = geo.sample(left)
            if i == 31:
                collect(saved,'entry',y,v,geo.ids,addresses)
                collect(independent,'entry',ref,v,geo.ids,addresses)
            else:
                key = (mechanics[i-1]['parent_address'],'after')
                collect(saved,key,y,v,geo.ids,addresses)
                collect(independent,key,ref,v,geo.ids,addresses)
            for a,b in zip(knots,knots[1:]):
                vb,gb = geo.sample(b)
                levels = pulse_levels if PULSE <= a and b <= study.withdrawal else np.full(6,COMMON)
                budget += advance(y,v,vb,g,gb,q,u,c,np.broadcast_to(levels,y[0].shape),b-a,clock_step)
                ref = advance_reference(ref,geo,a,b,levels,c)
                v,g = vb,gb
                if (y <= 0).any() or not np.isfinite(y).all():
                    raise FloatingPointError('Invalid replay amounts')
                worst_budget = max(worst_budget,float(abs(y[2].sum(0)-initial-budget).max()))
                deviation = float(abs(np.log(y[:2]/ref)).max())
                if deviation > worst_ref:
                    worst_ref, worst_time = deviation, b+(study.hold if b>PULSE else 0.)
                if b in special:
                    collect(saved,special[b],y,v,geo.ids,addresses)
                    collect(independent,special[b],ref,v,geo.ids,addresses)
                if b == PULSE and study.hold:
                    budget += advance(y,v,v,g,g,q,u,c,np.broadcast_to(pulse_levels,y[0].shape),
                                      study.hold,clock_step)
                    ref = advance_reference(ref,None,0.,study.hold,pulse_levels,c,fixed_volume=v)
                    if (y <= 0).any() or not np.isfinite(y).all():
                        raise FloatingPointError('Invalid amounts after the geometry hold')
                    worst_budget = max(worst_budget,float(abs(y[2].sum(0)-initial-budget).max()))
                    deviation = float(abs(np.log(y[:2]/ref)).max())
                    if deviation > worst_ref:
                        worst_ref, worst_time = deviation, PULSE+study.hold
            if i == 63:
                break
            event, m = events[i], mechanics[i]
            if (event['ids_before'] != geo.ids or event['time'] != right
                    or event['ids_after'] != archive[f'ids_{i+1}'].tolist()
                    or event['time'] != archive[f'times_{i+1}'][0]):
                raise ValueError('Misaligned abscission')
            if m['daughter_components'] != [1,1]:
                raise ValueError('Unresolved daughter at abscission')
            key = (m['parent_address'],'before')
            collect(saved,key,y,v,geo.ids,addresses)
            collect(independent,key,ref,v,geo.ids,addresses)
            T = np.array(event['transfer'])
            np.testing.assert_allclose(T.sum(0), 1., rtol=0, atol=1e-12)
            np.testing.assert_allclose(T@q,event['q_after'],rtol=0,atol=1e-12)
            np.testing.assert_allclose(T@u,event['u_after'],rtol=0,atol=1e-12)
            y, ref, q, u = np.ascontiguousarray(T@y), np.ascontiguousarray(T@ref), T@q, T@u
    families = score(saved,mechanics[31:],study)
    reference = score(independent,mechanics[31:],study)
    delta = sum(a['passed']!=b['passed'] or a['labels']!=b['labels']
                for a,b in zip(families,reference,strict=True))
    result = dict(history=h, clock=clock, source=str(folder), preclamp_max_log=prefix,
                  preclamp_records=observations, max_marker_reference_log=worst_ref,
                  max_marker_reference_log_time=worst_time, max_ligand_budget=worst_budget,
                  reference_disagreements=delta, families=families)
    if study != MEMORY:
        result.update(pulse_window=[PULSE, study.withdrawal+study.hold], endpoint=study.end+study.hold)
    E.write_json(study.output / f'h{h}-{clock}.json',result)
    if worst_ref>=.001 or worst_budget>=1e-8 or delta:
        raise ValueError(f'Replay gate failed: {h} {clock} {worst_ref} at {worst_time}, {worst_budget}, {delta}')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    variant = parser.add_mutually_exclusive_group()
    variant.add_argument('--switch', action='store_true', help='Run the stronger switching pulses')
    variant.add_argument('--continuous', action='store_true', help='Replay the continuous-motion wave')
    parser.add_argument('--summarize', action='store_true', help='Check and summarize completed replays')
    parser.add_argument('--wait-for-geometry', action='store_true',
                        help='Start scoring after the continuous mechanics finish')
    args = parser.parse_args()
    study = CONTINUOUS if args.continuous else SWITCH if args.switch else MEMORY
    cases = [(h,c) for h in STUDIES for c in E.CLOCKS]
    if args.wait_for_geometry:
        if not study.continuous or args.summarize:
            parser.error('--wait-for-geometry requires a new --continuous replay')
        sources = [study.output/'geometry'/f'h{h}-{clock}' for h,clock in cases]
        while not all((source/'complete.json').is_file() for source in sources):
            failed = [source for source in sources if (source/'failure.json').is_file()]
            if failed:
                raise RuntimeError(f'Continuous geometry failed in {failed}')
            time.sleep(30)
    if args.summarize:
        compare([E.R.read(study.output/f'h{h}-{c}.json') for h,c in cases],study)
        return
    study.output.mkdir(exist_ok=True)
    E.write_json(study.output/'registration.json',dict(protocol_sha256=E.sha(study.protocol),
                code_sha256=E.sha(Path(__file__)),histories=list(STUDIES), ligand=COMMON,
                pulse_levels=study.pulses, clock=list(E.CLOCKS), geometry_hold=study.hold,
                pulse_window=[PULSE,study.withdrawal+study.hold], endpoint=study.end+study.hold))
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(run,cases,[study]*len(cases)))
    compare(results,study)


def compare(results,study):
    counts = {}
    disagreements = []
    fields = ('entered','sham_kept','effective','mother_recovered','daughters_retained','passed')
    if study != MEMORY:
        fields += ('switched_at_withdrawal','mother_kept_switch','daughters_kept_switch')
    for a,b in zip(results[::2],results[1::2],strict=True):
        if (a['history'] != b['history'] or (a['clock'],b['clock']) != E.CLOCKS
                or any(row['max_marker_reference_log']>=.001 or row['max_ligand_budget']>=1e-8
                       or row['preclamp_max_log']>=.001 or row['reference_disagreements']
                       or len(row['families'])!=128 for row in (a,b))):
            raise ValueError('Incomplete or unqualified common-input history')
        history_counts = counts[str(a['history'])] = {}
        for level in study.pulses:
            pulse_counts = history_counts[str(level)] = {}
            for o in (1,-1):
                rows = [r for r in a['families'] if r['origin']==o and r['input']==level]
                row_counts = dict(total=len(rows), **{key:sum(row[key] for row in rows) for key in fields})
                if study != MEMORY:
                    row_counts['kept_switch_jointly'] = sum(all(r[k] for k in (
                        'entered','sham_kept','switched_at_withdrawal','mother_kept_switch',
                        'daughters_kept_switch')) for r in rows)
                    row_counts['regained_original_jointly'] = sum(r['entered'] and r['sham_kept']
                        and r['switched_at_withdrawal'] and r['mother_recovered']
                        and r['daughters_retained'] for r in rows)
                pulse_counts['N' if o==1 else 'G'] = row_counts
        for x,y in zip(a['families'],b['families'],strict=True):
            if any(x[k]!=y[k] for k in ('address','sign','origin','input')):
                raise ValueError('Unmatched families in paired geometry replays')
            if (x['labels'] != y['labels'] or any(x[k]!=y[k] for k in fields)):
                disagreements.append(dict(history=a['history'],address=x['address'],
                                          sign=x['sign'],input=x['input']))
    E.write_json(study.output/'comparison.json',dict(counts=counts,clock_disagreements=disagreements,
                 history_count=len(STUDIES), protocol_sha256=E.sha(study.protocol)))
    if disagreements:
        raise ValueError('Mechanical clocks disagree on the family readouts')


if __name__ == '__main__':
    main()
