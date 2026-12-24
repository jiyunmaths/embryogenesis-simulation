"""Replay partial reception through the archived fine moving run's last sample and birth."""
import argparse
from pathlib import Path

import numpy as np

from embryo.reporting import write_json
from . import zygote_granddaughter_assay as A

S = A.S
CASE = 'oblique_fine'
TICKS = (456, 457)
OUTPUT = A.ROOT.parent / 'zygote-granddaughter-saved-window-v1'
LAST_SAMPLE = 'sample-033.npz'
LAST_BIRTH = 'birth-101011-1.npz'
BIRTHS = ('110101', '010100', '100010', '111001', '111000', '011001', '101011')


def records(folder):
    """Pin the original, interrupted window even if the source run later resumes."""
    names = [f'sample-{i:03}.npz' for i in range(34)]
    names.extend(f'birth-{parent}-{side}.npz' for parent in BIRTHS for side in (0, 1))
    rows = read_rows(folder, names)
    if (rows[-3]['name'], rows[-1]['name']) != (LAST_SAMPLE, LAST_BIRTH):
        raise ValueError('Unexpected end of the saved window')
    np.testing.assert_allclose(rows[-1]['time'], 38.500078125, rtol=0, atol=1e-10)
    return rows


def read_rows(folder, names):
    rows = []
    for name in names:
        path = folder / name
        with np.load(path) as z:
            row = dict(name=name, sha256=S.B.sha(path), time=float(z['time']),
                       live=z['addresses'].tolist(), **{k: z[k] for k in ('v','g','q','u')})
            if name.startswith('sample'):
                index = int(name[7:10])
                np.testing.assert_allclose(row['time'], 36 + .075*index, rtol=0, atol=1e-10)
                row['sham'] = z['sham_NGF']
            elif name.endswith('-1.npz'):
                row['transfer'] = z['transfer']
            rows.append(row)
    rows.sort(key=lambda row: (row['time'], len(row['live']), 'sham' in row))
    return rows


def score(study, live, ticks=TICKS):
    results = {}
    for tick in ticks:
        families = {}
        for i in np.flatnonzero(study.ticks == tick):
            root = study.addresses[i]
            seen = study.seen[i] > 0
            active = np.array([root + suffix in live for suffix in A.SUFFIX])
            if not seen[:3].all() or not np.array_equal(seen[3:], active[3:]):
                raise ValueError('Missing lifetime or scoring a granddaughter before birth')
            if not active.any() or not np.isclose(sum(2.**-len(s) for s, on in zip(A.SUFFIX,active) if on), 1.):
                raise ValueError('Incomplete live family')
            n, g = study.last[i, active].T
            families[study.families[i]] = dict(
                retained=bool(np.all(study.minimum[i,seen] > 0)),
                live_G_high=bool(np.all((n < study.n_cut) & (g > study.g_cut))),
                live_addresses=[root+s for s,on in zip(A.SUFFIX,active) if on],
                members={root+s: dict(min_margin=study.minimum[i,j], last_NG=study.last[i,j],
                            first_exit=None if np.isinf(study.first_loss[i,j]) else study.first_loss[i,j])
                         for j,s in enumerate(A.SUFFIX) if seen[j]})
        if len(families)!=32 or sorted(a for fam in families.values() for a in fam['live_addresses'])!=sorted(live):
            raise ValueError('Missing or duplicated tracked address')
        results[str(tick)] = dict(retained=sum(f['retained'] for f in families.values()),
            endpoint_all_G_high=sum(f['live_G_high'] for f in families.values()),
            failed=[k for k,f in families.items() if not f['retained']], families=families)
    return results


def run(variant, output):
    source = A.ROOT/CASE/'geometry'
    rows = records(source)
    return replay_rows(variant, output, source, rows, ticks=TICKS, moments_to_score=(LAST_SAMPLE,LAST_BIRTH),
                       births_expected=BIRTHS, regular_count=34, protocol=A.PROTOCOL)


def replay_rows(variant, output, source, rows, *, ticks, moments_to_score, births_expected,
                regular_count, protocol, transferred_entry=False):
    keys = [f'{side}_{addr}' for _,side,addr,origin,_ in S.preparations(CASE)[-1] if origin==1]
    study = A.FamilyStudy(dict.fromkeys(keys,ticks))
    anchor = S.replay(CASE,variant,output,dose_study=study)
    y = study.entry_amounts
    initial_ligand = y[2].sum(0)
    budget = np.zeros_like(initial_ligand)
    study.extend()
    t,live,v,g,q,u = A.initial(CASE)
    entry = rows[0]
    if entry['time']!=t or entry['live']!=live:
        raise ValueError('Changed starting time or addresses')
    for key,value in (('q',q),('u',u)):
        np.testing.assert_allclose(entry[key],value,rtol=0,atol=1e-12)
    if transferred_entry:
        np.testing.assert_allclose(entry['v'],v,rtol=1e-6,atol=0)
        v,g=entry['v'],entry['g']
    else:
        np.testing.assert_allclose(entry['v'],v,rtol=0,atol=1e-12)
        np.testing.assert_allclose(entry['g'],g,rtol=0,atol=1e-12)
    routes = study.route_next(live)
    study.record_next(y,v,t)
    shams = []
    births = []
    moments = {}
    budget_error = 0.
    prior_name = None
    for row in rows:
        name = row['name']
        now, current, nv, ng = row['time'], row['live'], row['v'], row['g']
        if len(set(current))!=len(current) or not np.all(nv>0):
            raise ValueError(f'Invalid geometry in {name}')
        if 'transfer' in row:
            parent = name.split('-')[1]
            if (prior_name!=f'birth-{parent}-0.npz' or now!=t or
                    set(live)-set(current)!={parent} or set(current)-set(live)!={parent+'0',parent+'1'}):
                raise ValueError(f'Missing matched birth for {name}')
            transfer = row['transfer']
            np.testing.assert_allclose(transfer.sum(0),1,rtol=0,atol=1e-13)
            np.testing.assert_allclose(transfer@q,row['q'],rtol=0,atol=1e-13)
            np.testing.assert_allclose(transfer@u,row['u'],rtol=0,atol=1e-13)
            y = np.ascontiguousarray(transfer @ y)
            routes = study.route_next(current)
            study.record_next(y,nv,now)
            births.append(parent)
        else:
            if live!=current or now<t:
                raise ValueError(f'Identity discontinuity in {name}')
            np.testing.assert_allclose(row['q'],q,rtol=0,atol=1e-14)
            np.testing.assert_allclose(row['u'],u,rtol=0,atol=1e-14)
            if now>t:
                budget += S.advance(y,v,nv,g,ng,q,u,study.c,None,now-t,S.VARIANTS[variant][0],
                            replay_indices=routes,dose_observer=study.record_next,start_time=t)
        if not np.all(np.isfinite(y)) or y.min()<=0:
            raise FloatingPointError(f'Invalid chemistry in {name}')
        budget_error = max(budget_error, float(abs(y[2].sum(0)-initial_ligand-budget).max()))
        if 'sham' in row:
            sham = y[:,:,[0,4]].transpose(2,0,1)/(np.array([1.,1.,study.c['eta']])[:,None]*nv)
            disagreements = int(np.sum(S.categories(sham,study.c)!=S.categories(row['sham'],study.c)))
            shams.append(dict(time=now,cells=len(current),max_log=S.maxlog(sham,row['sham']),
                              disagreements=disagreements))
        if name in moments_to_score:
            moments[name] = dict(time=now,cells=len(current),births=len(births),
                               daughters=sum(len(a)==6 for a in current),
                               granddaughters=sum(len(a)==7 for a in current), doses=score(study,current,ticks))
        prior_name = name
        t,live,v,g,q,u = now,current,nv,ng,row['q'],row['u']
    if (tuple(births)!=tuple(births_expected) or len(shams)!=regular_count or budget_error>1e-8
            or set(moments)!=set(moments_to_score)):
        raise ValueError('Missing observations or invalid ligand budget')
    if any(s['max_log']>=.01 or s['disagreements'] for s in shams):
        raise ValueError('Sham mismatch against native moving observations')
    output.mkdir(parents=True,exist_ok=True)
    write_json(output/f'{variant}.json',dict(case=CASE,variant=variant,
        step=S.VARIANTS[variant][0],moments=moments,births=births,shams=shams,
        max_budget_error=budget_error,entry=anchor,source=str(source),
        records={r['name']:r['sha256'] for r in rows},
        code_sha256=S.B.sha(Path(__file__)),solver_sha256=S.B.sha(Path(S.__file__)),
        family_scoring_sha256=S.B.sha(Path(A.D.__file__)),family_routing_sha256=S.B.sha(Path(A.__file__)),
        protocol_sha256=S.B.sha(protocol)))
    print(variant,{k:{d:o['retained'] for d,o in v['doses'].items()} for k,v in moments.items()},flush=True)


def compare(output):
    a,b = [S.B.read(output/f'{v}.json') for v in ('primary','half_step')]
    if a['records'] != b['records']:
        raise ValueError('Changing source between clocks')
    summary = {}
    for name, moment in a['moments'].items():
        half = b['moments'][name]
        row = {k:v for k,v in moment.items() if k!='doses'}
        scales = {}
        for dose, full in moment['doses'].items():
            errors, first_exits, differences = [], [], []
            for family,m in full['families'].items():
                other=half['doses'][dose]['families'][family]
                if sorted(m['members'])!=sorted(other['members']) or m['live_addresses']!=other['live_addresses']:
                    raise ValueError('Different lineage coverage across chemistry clocks')
                for address,member in m['members'].items():
                    r=other['members'][address]
                    errors.append(S.maxlog(np.asarray(member['last_NG']),np.asarray(r['last_NG'])))
                    left,right=member['first_exit'],r['first_exit']
                    if (left is None)!=(right is None):
                        differences.append([family,address])
                    elif left is not None:
                        first_exits.append(abs(left-right))
            scales[dose] = dict(primary_retained=full['retained'],half_step_retained=half['doses'][dose]['retained'],
                primary_endpoint_all_G_high=full['endpoint_all_G_high'],
                half_step_endpoint_all_G_high=half['doses'][dose]['endpoint_all_G_high'],
                primary_failed=full['failed'],half_step_failed=half['doses'][dose]['failed'],
                member_exit_disagreements=differences,max_paired_first_exit_time_difference=max(first_exits,default=0.),
                max_member_last_NG_log=max(errors))
        row['doses']=scales
        summary[name]=row
    write_json(output/'comparison.json',dict(case=CASE,moments=summary,
        sham_max_log={r['variant']:max(s['max_log'] for s in r['shams']) for r in [a,b]},
        sham_label_differences={r['variant']:sum(s['disagreements'] for s in r['shams']) for r in [a,b]},
        max_ligand_budget_error=max(r['max_budget_error'] for r in [a,b])))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('operation', choices=['primary','half_step','compare'])
    p.add_argument('--output',type=Path,default=OUTPUT)
    args=p.parse_args()
    if args.operation=='compare':
        compare(args.output)
    else:
        run(args.operation,args.output)
