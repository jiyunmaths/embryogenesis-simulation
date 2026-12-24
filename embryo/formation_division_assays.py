"""Entry selection and declared formation-versus-cleavage timing readouts."""
import numpy as np
from .fresh_regulatory_assays import formation

ORIGIN=16.2
PRIMARY='0.2/0.8'


def select_mothers(histories):
    if set(histories)!={'fine','refined'}:raise ValueError('Both source clocks required')
    choices=None
    for h in histories.values():
        row=next(r for r in h if abs(r['time']-ORIGIN)<1e-12)
        if len(row['ids'])!=32 or row['dividing_ids']:raise ValueError('Quiet 32-cell entry required')
        if any(any(label!=0 for label in labels) for labels in row['profiles'].values()):
            raise ValueError('Entry must precede resolved profiles at every threshold')
        current=set(row['addresses']);choices=current if choices is None else choices&current
    selected=[]
    for address in sorted(choices):
        if not selected or address[:-1]!=selected[0][:-1]:selected.append(address)
        if len(selected)==2:break
    if len(selected)!=2:raise ValueError('Two nonsister mothers required')
    return [dict(address=a,source_label=0) for a in selected]


def formation_overlap(history,mechanical,origin=ORIGIN):
    f=formation(history,mechanical);new=[e for e in mechanical if e['time']>origin]
    out={}
    for threshold,value in f.items():
        onset=value['first_sustained_onset'];confirmed=value['confirmed_at']
        def row(t):return next(r for r in history if r['time']==t) if t is not None else None
        a,b=row(onset),row(confirmed)
        out[threshold]=dict(onset=onset,confirmed_at=confirmed,
            onset_during_cytokinesis=bool(a and a['dividing_ids']),
            confirmation_during_cytokinesis=bool(b and b['dividing_ids']),
            confirmed_before_final_new_birth=bool(new and confirmed is not None and confirmed<new[-1]['time']),
            new_births_in_formation_window=sum(onset<=e['time']<=confirmed for e in new) if onset is not None else 0,
            final_counts=value['final_counts'])
    primary=out[PRIMARY]
    success=all(primary[k] for k in ('onset_during_cytokinesis','confirmation_during_cytokinesis','confirmed_before_final_new_birth'))
    return dict(thresholds=out,primary_threshold=PRIMARY,primary_overlap_demonstrated=success,
        new_divisions=len(new),last_new_birth=new[-1]['time'] if new else None)


def pair_overlap(first,second):
    diffs={}
    for t in first['thresholds']:
        a,b=first['thresholds'][t],second['thresholds'][t]
        diffs[t]={k:None if a[k] is None or b[k] is None else abs(a[k]-b[k]) for k in ('onset','confirmed_at')}
    return dict(both_primary_overlap_demonstrated=first['primary_overlap_demonstrated'] and second['primary_overlap_demonstrated'],
        primary_overlap_agreement=first['primary_overlap_demonstrated']==second['primary_overlap_demonstrated'],
        timing_differences=diffs)
