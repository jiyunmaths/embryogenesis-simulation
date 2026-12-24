"""Selection and post-birth readouts for a bounded regulatory mitosis pilot."""
from copy import deepcopy
import numpy as np
from .regulation import RegulatoryNetwork


def select_mothers(histories):
    """First lineage address in each class, stable in both source clocks."""
    if set(histories)!={'fine','refined'}:raise ValueError('Both accepted clocks required')
    candidates=None
    for history in histories.values():
        if history[-1]['time']!=24.:raise ValueError('Fixed t=24 source required')
        window=[r for r in history if r['time']>=23.-1e-12]
        if len(window)<7 or any(len(r['ids'])!=32 for r in window):
            raise ValueError('Complete stable 32-cell source window required')
        current={}
        for address in window[-1]['addresses']:
            labels={r['profiles'][t][r['addresses'].index(address)]
                    for r in window for t in r['profiles']}
            if labels in ({1},{-1}):current[address]=labels.pop()
        candidates=current if candidates is None else {
            a:v for a,v in candidates.items() if current.get(a)==v}
    selected=[]
    for label in (1,-1):
        choices=sorted(a for a,v in candidates.items() if v==label)
        if not choices:raise ValueError('No common stable mother for class '+str(label))
        selected.append(dict(address=choices[0],source_label=label))
    return selected


def comparable_signature(record):
    out=deepcopy(record)
    out['arrays'].pop('due')
    out['post_spec'].pop('condition')
    return out


def retention(history,events,chemistry,selection,origin=24.,lags=(1.,3.)):
    model=lambda n:RegulatoryNetwork(np.eye(n),**{k:chemistry[k] for k in ('alpha','K','tau_g','tau_f')})
    selected={r['address']:r['source_label'] for r in selection};out=[]
    addresses={i:a for row in history for i,a in zip(row['ids'],row['addresses'])}
    for event in events:
        parent=addresses[event['parent']]
        if event['time']<=origin or parent not in selected:continue
        v=np.array(event['volumes_before'])
        y=np.array(event['paths']['2']['before'])[0]/np.stack((v,v,chemistry['eta']*v))
        parent_label={t:int(model(len(v)).classify(y.ravel(),tuple(map(float,t.split('/'))))[event['ids_before'].index(event['parent'])])
                      for t in history[-1]['profiles']}
        after_y=np.array(event['paths']['2']['after'])[0]/np.stack((np.array(event['volumes_after']),)*2+(chemistry['eta']*np.array(event['volumes_after']),))
        for lag in lags:
            row=next((r for r in history if r['time']>=event['time']+lag-1e-12),None)
            children=[i for i in event['ids_after'] if i not in event['ids_before']]
            for side,child in enumerate(children):
                address=parent+str(side);reason=None
                if row is None:reason='window_ended'
                elif address not in row['addresses']:reason='daughter_redivided'
                birth=after_y[:,event['ids_after'].index(child)]
                entry=dict(parent=parent,child=address,source_label=selected[parent],birth_time=event['time'],lag=lag,
                    observed_time=None if row is None else row['time'],exclusion=reason,mother_labels=parent_label,
                    birth_concentrations=birth.tolist())
                if reason is None:
                    i=row['addresses'].index(address);state=np.array(row['paths']['2']['concentrations'])[0,:,i]
                    entry.update(concentrations=state.tolist(),log_change_from_birth=np.log(state/birth).tolist(),
                        labels={t:r[i] for t,r in row['profiles'].items()},
                        retained={t:None if label==0 else row['profiles'][t][i]==label for t,label in parent_label.items()})
                out.append(entry)
    return out


def no_division_comparison(records,history):
    output=[]
    for record in records:
        if record['exclusion'] is not None:continue
        row=next(r for r in history if r['time']==record['observed_time']);i=row['addresses'].index(record['parent'])
        state=np.array(row['paths']['2']['concentrations'])[0,:,i]
        output.append(dict(parent=record['parent'],child=record['child'],lag=record['lag'],time=row['time'],
            no_division_concentrations=state.tolist(),no_division_labels={t:r[i] for t,r in row['profiles'].items()},
            child_vs_no_division_log=np.log(np.array(record['concentrations'])/state).tolist()))
    return output
