"""Recount switch-time boundaries from the source and restored concentration paths."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_timed_ligand_restoration as run
from embryo.reporting import write_json


def band(x):
    g,n = x[...,0]/2.202,x[...,1]/1.856
    return np.select([(g>=.8)&(n<=.1),(n>=.8)&(g<=.1),(g>=.25)&(n>=.25)],
                     ['G','N','C'],default='O')


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def transition_clock(time,labels):
    first_exit = np.flatnonzero(labels!='G')[0]
    first_n = np.flatnonzero(labels=='N')[0]
    return dict(G_exit=[time[first_exit-1],time[first_exit]],N_entry=[time[first_n-1],time[first_n]],
                first_N_stays=bool(np.all(labels[first_n:]=='N')))


def cohort_summary(groups):
    sequences=Counter()
    edges={}
    for g in groups:
        ordered=[v for _,v in sorted(g['outcomes'].items(),key=lambda item:int(item[0]))]
        sequence=[]
        for case in ordered:
            if not sequence or case['after']!=sequence[-1]:
                sequence.append(case['after'])
        sequences[''.join(sequence)]+=1
        for event in g['intervals']:
            name=' to '.join(event['after'])
            edges.setdefault(name,[]).append((g,event))
    transitions={}
    for name,rows in edges.items():
        ranges=np.array([v['times'] for _,v in rows])
        transitions[name]=dict(n=len(rows), histories=len({g['tag'][0] for g,_ in rows}),
                               min_median_max=np.quantile(ranges,[0,.5,1],axis=0),
                               markers_at_edges=dict(Counter(''.join(v['before']) for _,v in rows)),
                               after_G_marker_exit=sum(g['markers']['G_exit'][1]<v['times'][0] for g,v in rows),
                               before_N_marker_entry=sum(v['times'][1]<g['markers']['N_entry'][0] for g,v in rows))
    return dict(sequences=dict(sequences),transitions=transitions)


def main():
    review = Path(__file__).resolve().parent
    rows = json.loads((review/'cells.json').read_text())
    dose_rows = {v['trace']:v for v in json.loads((run.parent.parent.REVIEW/'cells.json').read_text())}
    restore_rows = {v['trace']:v for v in json.loads((run.parent.REVIEW/'cells.json').read_text())}
    groups = []
    worst_rate = worst_span = 0.
    unresolved = []
    for row in rows:
        name = row['trace']
        p, r = dose_rows.pop(name),restore_rows.pop(name)
        raw,src,controls = run.OUT/name,run.parent.parent.OUT/name,run.parent.OUT/name
        assert digest(raw)==row['sha256'] and digest(src)==row['parent_sha256']==p['sha256']
        assert digest(controls)==row['control_sha256']==r['sha256']
        cell = run.prior.source.parent.model.make_cell(row['gain'])
        scale=cell.upper_bounds
        with np.load(raw) as data,np.load(src) as dose,np.load(controls) as reference:
            tag = [row['history'],row['spread'],row['cell_id']]
            assert data['focal']==dose['focal']==reference['focal']==16*tag[0]+tag[2]
            assert data['gain']==dose['gain']==reference['gain']==row['gain']
            intact=float(data['intact'])
            assert intact==dose['intact']==reference['intact'] and intact*.75==p['doses']['192']['G']['ligand']
            base=dose['starts'][1]
            assert str(band(base))=='G'
            lt=data['low_time']
            assert np.array_equal(lt,np.unique(np.r_[np.arange(513)/16,dose['d192_G_time']]))
            low={m:data['low_'+m] for m in ('BDF','Radau')}
            for m,x in low.items():
                assert np.max(np.abs(x[0]-base)/scale)<=1e-12
                assert np.max(np.abs(x[np.searchsorted(lt,dose['d192_G_time'])]-dose['d192_G_'+m])/scale)<=1e-6
            assert np.max(np.abs(low['BDF']-low['Radau'])/scale)<=1e-6
            low_calls=band(low['BDF'])
            assert np.array_equal(low_calls,band(low['Radau']))
            markers=transition_clock(lt,low_calls)
            ticks=sorted(int(k) for k in row['cases'])
            assert set(ticks).issuperset(16*i for i in (*range(25),32,64,2600))
            events={}
            for tick in ticks:
                key=f't{tick}'
                duration=tick/16
                case=row['cases'][str(tick)]
                if not case['qualified']:
                    unresolved.append([tag,duration])
                    continue
                time=data[key+'_time']
                assert np.array_equal(time,np.r_[np.arange(201)*.5,np.arange(105.,time[-1]+1.,5.)])
                assert time[-1] in (2600.,3400.,6800.) and time[-1]==case['stop']
                paths = {m:data[key+'_'+m] for m in ('BDF','Radau')}
                assert np.max(np.abs(paths['BDF']-paths['Radau'])/scale)<=1e-6
                i=np.searchsorted(lt,duration)
                for m,x in paths.items():
                    if lt[i]==duration:
                        start=low[m][i]
                    else:
                        # Only needed if a refined transition lies beyond the fine source grid.
                        start=run.prior.segment(cell,low[m][i-1],.75*intact,np.array([lt[i-1],duration]),m)[-1]
                    assert np.max(np.abs(x[0]-start)/scale)<=1e-6
                    assert x.shape==(len(time),4) and np.isfinite(x).all()
                    u=x/np.maximum(scale,start)
                    assert u.min()>=-1e-9 and u.max()<=1+1e-9
                    initial,final=band(x[[0,-1]]).tolist()
                    distance=float(np.max(abs(x[-1]-base)/scale))
                    assert (initial,final,distance<=1e-6)==(case['initial'],case['endpoint'],case['recovered_state'])
                    for end in (time[-1]-200,time[-1]):
                        window=x[(time>=end-100)&(time<=end)]
                        rate=float(np.max(np.abs([cell.rhs(v,intact) for v in window])/scale))
                        span=float(np.max(np.ptp(window,axis=0)/scale))
                        assert np.all(band(window)==final) and max(rate,span)<=1e-6
                        worst_rate,worst_span=max(worst_rate,rate),max(worst_span,span)
                    if duration in (0.,2600.):
                        old='d256_G_hold' if duration==0. else 'd192_G_restore'
                        t=reference[old+'_time']
                        assert np.array_equal(t,time[:len(t)])
                        assert np.max(np.abs(x[:len(t)]-reference[old+'_'+m])/scale)<=1e-6
                events[tick]=dict(before=initial,after=final,returned=distance<=1e-6)
            intervals=[]
            for a,b in zip(ticks,ticks[1:]):
                if a not in events or b not in events or events[a]['after']==events[b]['after']:
                    continue
                assert b==a+1
                intervals.append(dict(times=[a/16,b/16],before=[events[a]['before'],events[b]['before']],
                                      after=[events[a]['after'],events[b]['after']]))
            assert [[int(16*t) for t in v['times']] for v in intervals]==row['brackets']
            groups.append(dict(tag=tag,markers=markers,intervals=intervals,
                               outcomes={str(k):v for k,v in events.items()}))
    assert not dose_rows and not restore_rows
    coarse={str(t):dict(Counter(g['outcomes'][str(t*16)]['after'] for g in groups if str(t*16) in g['outcomes']))
            for t in (*range(25),32,64,2600)}
    paths=sum(len(g['outcomes']) for g in groups)
    assert paths+len(unresolved)==json.loads((review/'result.json').read_text())['restored_paths']
    write_json(review/'recount.json',dict(verified_paths=paths,unresolved=unresolved,cells=groups,
                                          coarse=coarse,summary=cohort_summary(groups),
                                          max_rate=worst_rate,max_span=worst_span))
    print(f'Checked {paths} restored paths, {len(unresolved)} unresolved.')


if __name__=='__main__':
    main()
