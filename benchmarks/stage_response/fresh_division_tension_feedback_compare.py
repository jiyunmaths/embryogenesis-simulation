"""Compare completed and in-progress tension branches with the early-wave controls."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from . import fresh_division_tension_feedback as study
from .fresh_intact_intermediate_cue import contact_mixing


E, early, original = study.E, study.early, study.original
score = study.score.scoring
OUT = study.ROOT.with_name('fresh-division-tension-feedback-comparison-v1')
STEPS = (.001875, .0009375)


def labels(row, arm):
    return score.labels(np.asarray(row['concentrations'])[arm:arm+1])[0]


def by_founder(mark, addresses, graph):
    groups = [np.array([a.startswith(bit) for a in addresses]) for bit in '01']
    found = {str(b): dict(counts=score.counts(mark[m]), mixing=contact_mixing(mark[m], graph[np.ix_(m,m)]))
             for b,m in enumerate(groups)}
    return dict(founders=found,
                both_mixed=all(v['counts']['N']>0 and v['counts']['G']>0 for v in found.values()),
                cross_founder_conductance_fraction=float(graph[np.ix_(groups[0],groups[1])].sum()*2/graph.sum()))


def complete_families(rows, events, mechanics, chemistry, col):
    final = dict(zip(rows[-1]['addresses'],labels(rows[-1],col),strict=True))
    families = {}
    for e,m in zip(events[31:],mechanics[31:],strict=True):
        j = e['ids_before'].index(m['parent'])
        children = [e['ids_after'].index(k) for k in m['children']]
        sides = []
        for phase,slots in [('before',[j]),('after',children)]:
            v = np.asarray(e[f'volumes_{phase}'])[slots]
            y = np.asarray(e['paths']['2'][phase])[col:col+1,:,slots]
            sides.append(score.labels(y/(np.array([1.,1.,chemistry['eta']])[:,None]*v))[0])
        parent = int(sides[0][0])
        daughters = [final[a] for a in m['child_addresses']]
        families[m['parent_address']] = dict(time=e['time'],mother=parent,birth=sides[1],end=daughters)
    if len(families)!=32 or any(r['time']>=early.END for r in families.values()):
        raise ValueError('Incomplete feedback division wave')
    return families


def replay(folder, rows, events, mechanics, families, dt):
    """Audit full ligand and N/G dynamics on the completed feedback geometry."""
    c = E.chemistry()
    entry = rows[0]
    v = np.asarray(entry['volumes'])
    scale = np.array([1.,1.,c['eta']])[:,None]
    y = np.ascontiguousarray((np.array(entry['concentrations'])[0]*(scale*v))[...,None])
    initial = y[2].sum()
    ledger = 0.
    max_error = 0.
    exits, maternal_differences, birth_differences = set(), [], []
    names = dict(zip(entry['ids'],entry['addresses'],strict=True))
    with np.load(folder/'native-geometry.npz') as archive:
        for i in range(31,64):
            geom = E.R.REF.Geometry(archive,i)
            q,u = (np.asarray(events[i-1][f'{key}_after']) for key in ('q','u'))
            left = max(float(geom.t[0]),early.ENTRY)
            va,ga = geom.sample(left)
            addresses = [names[k] for k in geom.ids]
            slots = [j for j,a in enumerate(addresses) if a[:-1] in families and families[a[:-1]]['mother']]
            expected = np.asarray([families[addresses[j][:-1]]['mother'] for j in slots])

            def observe(state, volumes, _time):
                if len(slots):
                    actual = score.labels((state[:,:,0]/(scale*volumes))[None])[0,slots]
                    exits.update(addresses[j] for j, bad in zip(slots,actual!=expected,strict=True) if bad)

            if i>=32:
                m = mechanics[i-1]
                daughter_slots = [addresses.index(a) for a in m['child_addresses']]
                birth = score.labels((y[:,:,0]/(scale*va))[None])[0,daughter_slots]
                if not np.array_equal(birth,families[m['parent_address']]['birth']):
                    birth_differences.append(m['parent_address'])
            observe(y,va,left)
            for right in geom.t[geom.t>left]:
                vb,gb = geom.sample(right)
                ledger += score.advance(y,va,vb,ga,gb,q,u,c,None,right-left,dt,
                                         dose_observer=observe,start_time=left).item()
                max_error = max(max_error,abs(y[2].sum()-initial-ledger))
                left,va,ga = float(right),vb,gb
            terminal = score.labels((y[:,:,0]/(scale*va))[None])[0]
            if i==63:
                break
            e,m = events[i],mechanics[i]
            if e['ids_before']!=geom.ids or e['time']!=left:
                raise ValueError('Incorrect saved cleavage clock or IDs')
            if terminal[addresses.index(m['parent_address'])]!=families[m['parent_address']]['mother']:
                maternal_differences.append(m['parent_address'])
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1.e-12,rtol=0.)
            for key,x in [('q',q),('u',u)]:
                np.testing.assert_allclose(transfer@x,e[f'{key}_after'],atol=1.e-12,rtol=0.)
            y = np.ascontiguousarray(transfer@y)
            names.update(zip(m['children'],m['child_addresses'],strict=True))
    if (abs(left-early.END)>1.e-10 or not np.isfinite(y).all() or y.min()<=0 or max_error>=1.e-8):
        raise ValueError('Incomplete or invalid amount-based feedback replay')
    expected = dict(zip(rows[-1]['addresses'],labels(rows[-1],0),strict=True))
    return dict(dt=dt,budget=max_error,exits=sorted(exits),mother_disagreements=maternal_differences,
                birth_disagreements=birth_differences,
                final_disagreements=[a for a,x in zip(addresses,terminal,strict=True) if x!=expected[a]])


def evaluate(case):
    h, arm = case
    home = study.ROOT/f'h{h}'/arm
    ctrl = early.ROOT/f'h{h}'
    col = original.ARMS.index(arm)
    complete = (home/'complete.json').exists()
    active = sorted((home/'observations').glob('*.json'))
    if not active:
        return dict(history=h,arm=arm,complete=False,started=False,failure=(home/'failure.json').exists())
    rows = [E.R.read(p) for p in active]
    control = {p.name:E.R.read(p) for p in sorted((ctrl/'observations').glob('*.json')) if p.name>=active[0].name}
    pairs = []
    with np.load(ctrl/'native-geometry.npz') as archive:
        epochs = {}
        for p,on in zip(active,rows,strict=True):
            off = control.get(p.name)
            if off is None or set(on['addresses'])!=set(off['addresses']):
                continue
            i = len(off['ids'])-1
            if i not in epochs:
                epochs[i] = E.R.REF.Geometry(archive,i)
            geom = epochs[i]
            v,g = geom.sample(off['time'])
            ids = dict(zip(off['addresses'],off['ids'],strict=True))
            off_slots = [geom.ids.index(ids[a]) for a in on['addresses']]
            label_slots = [off['addresses'].index(a) for a in on['addresses']]
            x,y = labels(on,0),labels(off,col)[label_slots]
            g = g[np.ix_(off_slots,off_slots)]
            gon = np.asarray(on['conductance'])
            pairs.append(dict(time=on['time'],cells=len(x),label_differences=int(np.count_nonzero(x!=y)),
                feedback=by_founder(x,on['addresses'],gon), control=by_founder(y,on['addresses'],g),
                contact_matrix_difference=float(np.linalg.norm(gon-g)/np.linalg.norm(g)),
                total_conductance_ratio=float(gon.sum()/g.sum()),
                max_volume_change=float(abs(np.asarray(on['volumes'])/v[off_slots]-1).max()),
                tension_min=min(on['tension']),tension_max=max(on['tension'])))
    out = dict(history=h,arm=arm,complete=complete,started=True,last_saved=rows[-1]['time'],
               failure=(home/'failure.json').exists(),saved_rows=len(rows),paired=pairs,
               sustained_onset_through_last_save=study.score.coexistence(rows,0),
               max_volume_error=max(r['quality']['max_volume_error'] for r in rows),
               min_radius=min(r['quality']['min_radius'] for r in rows),
               max_online_log=max(r['max_online_log'] for r in rows))
    if complete:
        events,mechanics = [E.R.read(home/k) for k in ('events.json','mechanical-events.json')]
        ctrl_events,ctrl_mechanics = [E.R.read(ctrl/k) for k in ('events.json','mechanical-events.json')]
        chemistry = E.chemistry()
        on_families = complete_families(rows,events,mechanics,chemistry,0)
        off_families = complete_families(list(control.values()),ctrl_events,ctrl_mechanics,chemistry,col)
        for audit in mechanics[31:]:
            study.event_gate(audit)
        refs = [replay(home,rows,events,mechanics,on_families,dt) for dt in STEPS]
        out.update(feedback_families=on_families,control_families=off_families,references=refs,
                   assessment=E.R.read(home/'assessment.json'))
    return out


def main():
    OUT.mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=6) as pool:
        runs = list(pool.map(evaluate,product(original.HISTORIES,original.ARMS)))
    E.write_json(OUT/'comparison.json',dict(code_sha256=E.sha(Path(__file__)),runs=runs))
    for r in runs:
        if r['started']:
            print(r['history'],r['arm'],r['complete'],r['last_saved'],r['paired'][-1]['label_differences'],flush=True)


if __name__=='__main__':
    main()
