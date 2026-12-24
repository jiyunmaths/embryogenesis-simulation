"""Compare a completed removal with its held-out sham and recorded-geometry arm."""
import numpy as np

from . import fresh_live_ablation as live


E, wave, holdout, depletion, formation = live.E,live.wave,live.holdout,live.depletion,live.formation


def replay(folder, case, step):
    history,cue,bit,arm = case
    archive,snapshots,sham,sham_trace = holdout.replay(history,step,ligand=True)
    source = E.R.read(holdout.OUT/f'h{history}-{step:g}.json')
    row, = (r for r in source['rows'] if (r['cue'],r['lineage'],r['arm'])==(cue,bit,arm))
    removed = E.R.read(folder/'removal.json')
    events,mechanics = [E.R.read(folder/name) for name in ('events.json','mechanical-events.json')]
    if len(events)!=len(mechanics) or len(events)!=30 or removed['targets']!=row['targets']:
        raise ValueError('Incomplete or mismatched physical-removal result')
    i = depletion.CUES.index(cue)
    sample = snapshots[row['tick']] if step==.0009375 else holdout.replay(history,.0009375)[1][row['tick']]
    c = archive.c
    y = np.ascontiguousarray(np.array(removed['start_amounts'])[...,None])
    kept = [j for j,a in enumerate(sample['addresses']) if a not in removed['targets']]
    np.testing.assert_allclose(y[:,:,0],sample['amounts'][:,kept,i],atol=1.e-12,rtol=0.)
    q,u = (np.asarray(removed[k]) for k in ('q','u'))
    initial,ledger,max_budget = y[2].sum(),0.,0.
    mothers = row['intermediate']
    daughters = {a+b for a in mothers for b in '01'}
    retained = dict.fromkeys(daughters,True)
    birth = {}
    age_window = removed['time']+depletion.WINDOW
    early_integral = np.zeros(len(mothers))
    early_time = 0.
    target = depletion.base.CLASSES[arm]
    thresholds = depletion.intact.Scoring(archive.events[31]['time'])
    names = dict(zip(events[0]['ids_before'],removed['survivors'],strict=True))
    with np.load(folder/'native-geometry.npz') as data:
        for j in range(31):
            geom = E.R.REF.Geometry(data,j)
            addresses = [names[k] for k in geom.ids]
            active = [(k,a) for k,a in enumerate(addresses) if a in daughters]
            active_slots = [k for k,a in active]
            left = float(geom.t[0])
            va,ga = geom.sample(left)

            def readout(state,volume,_t):
                if active:
                    marks = thresholds.classify(state[:,active_slots],volume[active_slots])[:,0]
                    for (_,a),mark in zip(active,marks,strict=True):
                        retained[a] &= int(mark)==target

            readout(y,va,left)
            if j:
                m = mechanics[j-1]
                indices = [addresses.index(a) for a in m['child_addresses']]
                birth[m['parent_address']] = dict(zip(m['child_addresses'],
                                      thresholds.classify(y[:,indices],va[indices]),strict=True))
            for right in geom.t[geom.t>left]:
                vb,gb = geom.sample(right)
                observe = None
                if left<age_window-1.e-12:
                    if right>age_window+1.e-12:
                        raise ValueError('Early ligand window has an unaligned endpoint')
                    early_records = []
                    mother_slots = [addresses.index(a) for a in mothers]
                    rnames,recorded = sham_trace[left,right]
                    sham_slots = [rnames.index(a) for a in mothers]

                    def observe(_f,fm):
                        early_records.append(fm[mother_slots,0])

                ledger += formation.advance(y,va,vb,ga,gb,q,u,c,None,right-left,step,
                                            ligand_observer=observe,dose_observer=readout if active else None,
                                            start_time=left).item()
                max_budget = max(max_budget,abs(y[2].sum()-initial-ledger))
                if observe is not None:
                    early_integral += (np.asarray(early_records)-recorded[:,sham_slots,i]).mean(0)*(right-left)
                    early_time += right-left
                left,va,ga = float(right),vb,gb
            if j==30:
                break
            e,m = events[j],mechanics[j]
            if e['ids_before']!=geom.ids or e['time']!=left:
                raise ValueError('Live-removal division clock or IDs disagree')
            transfer = np.asarray(e['transfer'])
            np.testing.assert_allclose(transfer.sum(0),1.,atol=1.e-12,rtol=0.)
            q,u = transfer@q,transfer@u
            np.testing.assert_allclose(q,e['q_after'],atol=1.e-12,rtol=0.)
            np.testing.assert_allclose(u,e['u_after'],atol=1.e-12,rtol=0.)
            names.update(zip(m['children'],m['child_addresses'],strict=True))
            y = np.ascontiguousarray(transfer@y)
    if (left!=wave.END or len(addresses)!=60 or abs(early_time-depletion.WINDOW)>1.e-11
            or max_budget>=1.e-8 or not np.isfinite(y).all() or y.min()<=0):
        raise ValueError('Incomplete, nonpositive, or nonconservative live replay')
    labels = dict(zip(addresses,thresholds.classify(y,va),strict=True))
    result = dict(labels=labels,births=birth,budget=max_budget)
    scores = depletion.base.outcome(result,sham,arm,dict(row,removed={arm:row['targets']}),i)
    frozen_run, = (r for r in E.R.read(holdout.OUT/'comparison.json')['runs']
                   if r['history']==history and r['dt']==step)
    frozen_row, = (r for r in frozen_run['rows'] if (r['cue'],r['lineage'],r['arm'])==(cue,bit,arm))
    frozen = {x['mother']:x for x in frozen_row['candidates']}
    candidates = []
    for a,delta in zip(mothers,early_integral/early_time,strict=True):
        profile = scores['resolved_intermediate_families'][a]
        recruited = profile['birth']==profile['end']==[target,target] and profile['expected_end']!=[target,target]
        candidates.append(dict(mother=a,**profile,live_recruited=bool(recruited and retained[a+'0'] and retained[a+'1']),
                        recorded_recruited=frozen[a]['recruited'],live_ligand_delta=delta,
                        recorded_ligand_delta=frozen[a]['mean_ligand_delta'],saddle_score=frozen[a]['saddle_score']))
    original_addresses = [archive.names[k] for k in archive.geometry[-1].ids]
    ix = [original_addresses.index(a) for a in addresses]
    original_graph = archive.geometry[-1].sample(wave.END)[1][np.ix_(ix,ix)]
    new = (ga>0)&(original_graph==0)
    return dict(dt=step,live=scores,recorded=row['score'],candidates=candidates,
                endpoint_new_edges=np.count_nonzero(new)//2,endpoint_new_conductance=ga[new].sum()/2)


def evaluate(case):
    h,cue,bit,arm = case
    folder = live.OUT/f'h{h}'/f'{cue}-l{bit}-{arm}'
    observations = [E.R.read(p) for p in sorted((folder/'observations').glob('*.json'))]
    references = [replay(folder,case,step) for step in formation.STEPS]
    events = [r['candidates'] for r in references]
    same = all(a['live_recruited']==b['live_recruited'] and a['birth']==b['birth'] and a['end']==b['end']
               for a,b in zip(*events,strict=True))
    E.write_json(folder/'comparison.json',dict(case=case,chemistry_agreement=same,references=references,
        initial_core_reoccupied=observations[0]['vacated_core_reoccupied'],
        final_core_reoccupied=observations[-1]['vacated_core_reoccupied']))
