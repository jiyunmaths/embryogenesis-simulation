"""Check mixed-cue endpoints with adaptive BDF and compare saved labels across clocks."""
import argparse
import time
import numpy as np
from scipy.integrate import solve_ivp

from embryo.reference_streaming import reference_equations
from embryo.reporting import write_json
from . import entry_cue_part_b as B
from . import entry_cue_origin as origin
from .zygote_cue_mixing import RATES, rate_name, replay
from .zygote_cue_mixing_fields import OUTPUT


def bdf(case, arm):
    folder = OUTPUT/case
    src = B.OUT/case
    forecast = B.read(folder/'forecast.json')
    anchors = B.read(folder/'result.json')['anchors']
    first, lineage, events = origin.source_case(src)
    chemistry = B.read(B.REG)['chemistry']
    equations = reference_equations(B.A.R)
    ref = B.A.R.REF
    state = np.r_[np.asarray(first['paths']['2']['amounts'])[0].ravel(), np.zeros(3)]
    q, u = np.array(first['q']), np.array(first['u'])
    results = {}

    def compare(anchor, volumes, ids):
        values = (state[:-3]/ref.scales(volumes,chemistry['eta'])).reshape(3,-1)
        values = values[:,np.argsort([lineage[i] for i in ids])]
        row = anchors[anchor]
        j = row['arm_index'][arm]
        err = float(np.max(abs(np.log(values/row['concentrations'][j]))))
        agreed = np.array_equal(B.A.profiles(values),row['labels'][j])
        if err>1e-5 or not agreed:
            raise ValueError(f'BDF discrepancy at {anchor}: {err}, {agreed}')
        return dict(max_log_error=err,all_labels_match=agreed)

    with np.load(src/'native-geometry.npz') as data:
        for generation,i in enumerate(origin.GENERATIONS):
            geo = ref.Geometry(data,i)
            if generation==5:
                results['last_cleavage']=compare('last_cleavage',geo.v[0],geo.ids)
            rhs,jac = equations(geo,q,u,chemistry)
            scales=np.r_[ref.scales(geo.v.min(axis=0),chemistry['eta']),np.ones(3)]
            sol=solve_ivp(rhs,(geo.t[0],geo.t[-1]),state,method='BDF',jac=jac,rtol=1e-11,
                          atol=1e-13*scales,max_step=.0046875,t_eval=[geo.t[-1]])
            if not sol.success or np.min(sol.y[:-3,-1])<=0:
                raise RuntimeError(sol.message)
            state=sol.y[:,-1].copy()
            if generation==5:
                results['t24']=compare('t24',geo.v[-1],geo.ids)
                break
            nxt=origin.GENERATIONS[generation+1]
            ids=data[f'ids_{nxt}']
            transfer=origin.wave(events[i:nxt],np.asarray(geo.ids),ids,geo.t[-1],True)
            amounts=state[:-3].reshape(3,-1)@transfer.T
            q,u=transfer@q,transfer@u
            if generation==0:
                delta=forecast['arms'][arm]['delta']
                amounts[0]+=np.array([delta if lineage[c]=='0' else -delta for c in ids])
            state=np.r_[amounts.ravel(),state[-3:]]
            del geo
    return results


def clocks():
    results={}
    for orientation in ('aligned','oblique'):
        pairs=[]
        for clock in ('fine','refined'):
            folder=OUTPUT/f'{orientation}_{clock}'
            file=next((folder/n for n in ('result.json','cleavage.json') if (folder/n).exists()),None)
            if file:
                pairs.append(B.read(file)['anchors'])
        if len(pairs)!=2:
            continue
        fine, refined=pairs
        for anchor in B.ANCHORS:
            if anchor not in fine or anchor not in refined:
                continue
            a,b=fine[anchor],refined[anchor]
            if a['addresses']!=b['addresses'] or a['arm_index'].keys()!=b['arm_index'].keys():
                raise ValueError('Unmatched addresses or arms across clocks')
            differences={}
            for name,idx in a['arm_index'].items():
                j=b['arm_index'][name]
                mismatch=np.flatnonzero(np.asarray(a['labels'][idx])!=b['labels'][j])
                if len(mismatch):
                    differences[name]=[a['addresses'][k] for k in mismatch]
            results[f'{orientation}_{anchor}']=dict(arms=len(a['arm_index']),mismatches=differences)
    return results


def summary():
    """Write a compact human-readable result as each registered anchor becomes available."""
    lines = [
        '# Effect of mixing a localized zygote cue',
        '',
        'The table shows the strongest tested mixing index giving a direct reversal at all '
        '32 lineage addresses, with the receiving lineage N-high in both cue orientations. '
        'Each timestep repeats the same deterministic frame.',
        '',
        '| Geometry | Observation | Weaker patch | Stronger patch |',
        '|---|---|---:|---:|',
    ]
    completed = 0
    cases = [task['name'] for task in B.read(B.REG)['tasks']]
    for case in cases:
        folder = OUTPUT / case
        result = next((folder / name for name in ('result.json', 'cleavage.json')
                       if (folder / name).exists()), None)
        anchors = B.read(result)['anchors'] if result else {}
        for anchor in B.ANCHORS:
            if anchor not in anchors:
                levels = ['pending', 'pending']
            else:
                completed += 1
                rows = anchors[anchor]['rows']
                levels = []
                for amp in ('0.05', '0.5'):
                    successes = [rate_name(r) for r in RATES if rows[amp][rate_name(r)]['full_directional']]
                    levels.append(successes[-1].removeprefix('m') if successes else 'none')
            lines.append(f"| {case} | {anchor.replace('_', ' ')} | {levels[0]} | {levels[1]} |")
    lines.extend(['', '## Timestep agreement', ''])
    comparisons = clocks()
    for key, result in comparisons.items():
        differences = sum(len(addresses) for addresses in result['mismatches'].values())
        lines.append(f"- {key.replace('_', ' ')}. {differences} discordant lineage labels "
                     f"among {result['arms']} conditions × 32 matched addresses.")
    timing_complete = 0
    lines.extend(['', '## First sampled full reversal sustained through t = 24', ''])
    for case in cases:
        path = OUTPUT / case / 'timing.json'
        if path.exists():
            timing_complete += 1
            for condition, data in B.read(path)['conditions'].items():
                first = data['first_full_through_t24']
                outcome = f't = {first:.2f}' if first is not None else 'no full reversal at t = 24'
                lines.append(f"- {case}, {condition}. {outcome}.")
    lines.extend(['', f'{completed} of {2 * len(cases)} anchor results saved. '
                  f'{timing_complete} of {len(cases)} timing reconstructions saved.', ''])
    target = OUTPUT / 'summary.md'
    report = '\n'.join(lines)
    if not target.exists() or target.read_text() != report:
        tmp = target.with_suffix('.md.tmp')
        tmp.write_text(report)
        tmp.replace(target)
    return completed == 2 * len(cases) and timing_complete == len(cases)


def swap_doses():
    reg=B.read(B.REG)
    selected=(('m1',.05),('m6',.5))
    rows={}
    for case,donor in [('aligned_fine','oblique_fine'),('oblique_fine','aligned_fine')]:
        forecast=B.read(OUTPUT/case/'forecast.json')
        other=B.read(OUTPUT/donor/'forecast.json')
        native=B.read(OUTPUT/case/'result.json')['anchors']
        with np.load(OUTPUT/case/'slices.npz') as fields:
            mean_n=float(fields['daughter_mean_N'])
        for rate,amp in selected:
            for side in ('plus','minus'):
                key=f'{rate}_pole_{side}_{amp}'
                dose=other['arms'][key]['dose']
                forecast['arms'][key]=dict(dose=dose,delta=mean_n*dose)
        swap=replay(case,forecast,reg)
        for anchor,scored in swap.items():
            for rate,amp in selected:
                keys=[f'{rate}_pole_{side}_{amp}' for side in ('plus','minus')]
                native_row=native[anchor]
                rows[f'{case}_{anchor}_{rate}_{amp}']=dict(
                    native_direct=native_row['rows'][str(amp)][rate]['direct'],
                    crossed_direct=scored['rows'][str(amp)][rate]['direct'],
                    address_changes_by_sign=[int(np.count_nonzero(
                        np.asarray(scored['labels'][scored['arm_index'][k]])!=
                        native_row['labels'][native_row['arm_index'][k]])) for k in keys])
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bdf',action='store_true')
    parser.add_argument('--swap-doses',action='store_true',help='Run the two registered fine-geometry crossovers.')
    parser.add_argument('--follow',action='store_true',help='Refresh the saved clock comparison until both endpoint pairs exist.')
    parser.add_argument('--summary',action='store_true',help='Write the human-readable results table; combine with --follow for pending runs.')
    args=parser.parse_args()
    if args.summary:
        while not summary() and args.follow:
            if (B.OUT/'failure.json').exists():
                raise RuntimeError('Developmental source failed')
            time.sleep(30)
        raise SystemExit(0)
    solver={}
    if args.bdf:
        for key in ('m6_pole_plus_0.05','m4_pole_plus_0.5'):
            solver[key]=bdf('aligned_fine',key)
            print(key,solver[key],flush=True)
    if args.swap_doses:
        rows=swap_doses()
        write_json(OUTPUT/'dose-crossover.json',dict(updated=B.now(),rows=rows))
        print('crossed doses',rows,flush=True)
    previous=None
    while True:
        agreements=clocks()
        if agreements!=previous:
            if args.follow:
                write_json(OUTPUT/'clock-audit.json',dict(updated=B.now(),comparisons=agreements,bdf=solver))
            print('clock comparisons',agreements,flush=True)
            previous=agreements
        if not args.follow or len(agreements)==4:
            break
        if (B.OUT/'failure.json').exists():
            raise RuntimeError('Developmental source failed')
        time.sleep(30)
