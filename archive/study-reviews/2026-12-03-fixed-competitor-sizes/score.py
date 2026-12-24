"""Re-score each stored trajectory and compare matched conditional assignments."""
from collections import Counter
import numpy as np

from pockets import ARMS, HERE, OUT, TAG, assign, parent, rc, read, save, sh, targets

LABELS = {'free':'All shuffled', 'first':'73–98 fixed', 'fourth':'77–97 fixed', 'both':'Both fixed'}


def audit_trace(file, v, audit):
    panel=read(file)['horizons']
    with np.load(file.with_suffix('.npz')) as data:
        times=data['time']
        np.testing.assert_array_equal(times,np.round(np.arange(len(times))*rc.DT_SAMPLE,10))
        for clock in ('lsoda','coarse'):
            shares, water, owners, end=[data[f'{clock}_{k}'] for k in ('share','water','winner','end_volume')]
            assert np.all(np.isfinite(water)&(water>0)) and np.all((shares>0)&(shares<=1))
            assert np.all(np.isfinite(end)&(end>0)) and np.isclose(end.sum(),water[-1])
            assert int(owners[0])==v.argmax() and int(owners[-1])==end.argmax()
            assert np.isclose(v.sum(),water[0]) and np.isclose(v.max()/v.sum(),shares[0])
            for h,entry in panel.items():
                n=1+round(int(h)/rc.DT_SAMPLE)
                ok=(shares[:n]>=.8)&(water[:n]>=water[0]/2)
                hits=np.flatnonzero(ok[:-2]&ok[1:-1]&ok[2:]&(owners[:n-2]==owners[1:n-1])&(owners[1:n-1]==owners[2:n]))
                r=entry[clock]
                assert r['onset']==(times[hits[0]] if hits.size else None)
                assert r['share']==shares[n-1] and r['winner']==owners[n-1]
    for h,entry in panel.items():
        for clock,r in entry.items():
            if r:
                assert r['budget']<1e-7 and r['min_volume']>0
                audit['max_budget_error']=max(audit['max_budget_error'],r['budget'])
        if parent.paired(entry['lsoda'],entry['coarse']):
            assert entry['selected']==entry['lsoda']
        else:
            audit['refinements'].append([str(file.relative_to(file.parents[2])),h])
            selected=entry['xfine'] if parent.paired(entry['xfine'],entry['lsoda_ref']) else None
            assert entry['selected']==selected
    audit['settings']+=1
    audit['horizons']+=len(panel)
    return panel


def paired_changes(left, right):
    comparisons={}
    for key in ('delay36','delay360','joint','exact_joint'):
        pairs=[(a[key],b[key]) for a,b in zip(left,right)]
        comparisons[key]=dict(gains=[i+1 for i,(a,b) in enumerate(pairs) if not a and b],
                              losses=[i+1 for i,(a,b) in enumerate(pairs) if a and not b])
    for h in ('36','360'):
        a=np.array([r['first'+h] if r['first'+h] is not None else 1001 for r in left])
        b=np.array([r['first'+h] if r['first'+h] is not None else 1001 for r in right])
        comparisons['threshold'+h]=dict(higher=int(sum(b>a)),lower=int(sum(b<a)),same=int(sum(b==a)))
    finite_deltas=[b['onset']-a['onset'] for a,b in zip(left,right)
                   if a['onset'] is not None and b['onset'] is not None]
    comparisons['onset_at_1x']=dict(finite_pairs=len(finite_deltas),
                                    median_change=np.median(finite_deltas) if finite_deltas else None)
    return comparisons


def central_pair(values):
    a=sorted(values,key=lambda x:np.inf if x is None else x)
    return a[(len(a)-1)//2:len(a)//2+1]


def analyze():
    reg=read(OUT/'registration.json')
    for key,path in [('protocol',HERE/'protocol.md'),('runner',HERE/'pockets.py'),
                     ('parent_registration',sh.OUT/'registration.json'),('reference',parent.OUT/TAG/'boundary.json')]:
        assert rc.sha256_file(path)==reg[key]
    _,_,base,ids=parent.inputs(TAG)
    indices=targets(ids)
    rows={name:[] for name in LABELS}
    audits={kind:dict(settings=0,horizons=0,boundary_checks=0,max_budget_error=0.,refinements=[])
            for kind in ('control','intervention')}
    for rep in range(1,sh.N+1):
        prior=sh.OUT/TAG/f'shuffle_{rep:02}'
        for name,pin in reg['free_controls'][str(rep)].items():
            assert pin==rc.sha256_file(prior/name)
        free=np.load(prior/'permutation.npy')
        for name in LABELS:
            d=OUT/f'shuffle_{rep:02}'/name
            rr=read(d/'result.json')
            assert rr['arm']==name and rr['rep']==rep
            expected=assign(free,[indices[j] for j in ARMS.get(name,())])
            np.testing.assert_array_equal(np.load(d/'permutation.npy'),expected)
            v=base[expected]
            np.testing.assert_array_equal(np.sort(v),np.sort(base))
            if name=='free':
                assert rr['horizons']==read(prior/'thresholds.json')
            source=prior if name=='free' else d
            audit=audits['control' if name=='free' else 'intervention']
            scored={'36':{},'360':{}}
            for f in sorted(source.glob('[0-9]*.json')):
                for h,r in audit_trace(f,v,audit).items():
                    scored[h][int(f.stem)]=r['selected']
            for h,calls in scored.items():
                s=rr['horizons'][h]
                passing=[i for i,x in calls.items() if x and x['onset'] is not None]
                first=min(passing,default=None)
                required={i for i in sh.GRID if first is None or i<=first}
                if not s['qualified'] or any(i in s['unresolved'] for i in required):
                    raise ValueError(f'Unresolved minimum in {rep}, {name}, {h}: {s}')
                assert first==s['first'] and required<=calls.keys()
                assert s['original']==calls[1000]
                for i,checks in s['checks'].items():
                    if not parent.paired(checks['fine'],calls[int(i)]):
                        assert parent.paired(checks['xfine'],checks['lsoda_ref'])
                    audit['boundary_checks']+=1
            early=rr['horizons']['36']['first']
            late=rr['horizons']['360']['first']
            sample=rr['pockets_at_36']
            for s in sample['versions'].values():
                assert s['score']['min_volume']>0 and s['score']['budget']<1e-7
                assert np.all(np.isfinite(s['shares'])) and sum(s['shares'])<=1
            version=sample['versions']['lsoda']
            delay36=early is None
            delay360=late is None or late>=550
            rows[name].append(dict(rep=rep,first36=early,first360=late,delay36=delay36,
                                   delay360=delay360,joint=delay36 and delay360,exact_joint=delay36 and late==550,
                                   onset=rr['horizons']['360']['original']['onset'],
                                   pair_qualified=sample['qualified'],pair_leads=sample['pair_leads'] if sample['qualified'] else None,
                                   shares=version['shares'],leaders=version['leader_ids']))
    summary={}
    for name,rs in rows.items():
        summary[name]={key:sum(r[key] for r in rs) for key in ('delay36','delay360','joint','exact_joint')}
        summary[name].update(exact360=sum(r['first360']==550 for r in rs), stronger360=sum(
            r['first360'] is None or r['first360']>550 for r in rs),pair_leads=sum(r['pair_leads'] is True for r in rs),
            pair_unqualified=sum(not r['pair_qualified'] for r in rs),pair_leads_and_joint=sum(r['pair_leads'] is True and r['joint'] for r in rs),
            pair_leads_and_early_delay=sum(r['pair_leads'] is True and r['delay36'] for r in rs),
            median_onset_middle=central_pair([r['onset'] for r in rs]),
            no_onset_1x=sum(r['onset'] is None for r in rs),
            median_thresholds={h:central_pair([r['first'+h] for r in rs]) for h in ('36','360')},
            threshold_counts={h:dict(Counter(str(r['first'+h]) for r in rs)) for h in ('36','360')},
            leading_contact_counts=dict(Counter('–'.join(map(str,r['leaders'][0])) for r in rs if r['pair_qualified'])),
            median_top_shares=np.median([r['shares'] for r in rs],axis=0))
    comparisons={a+'_to_'+b:paired_changes(rows[a],rows[b]) for a,b in
                 [('free','first'),('free','fourth'),('free','both'),('first','both'),('fourth','both')]}
    return dict(summary=summary,comparisons=comparisons,rows=rows,numerics=audits)


def plot(results):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.lines import Line2D

    fig=Figure(figsize=(9.1,4.4),layout='constrained')
    FigureCanvasAgg(fig)
    axes=fig.subplots(1,2)
    colors=['#70818a','#476fa3','#aa6835','#00776b']
    for ax, deadline in zip(axes,('36','360')):
        key='first'+deadline
        levels=sorted({r[key] for rs in results['rows'].values() for r in rs if r[key] is not None} |
                      ({550} if deadline=='360' else set()))
        if any(r[key] is None for rs in results['rows'].values() for r in rs):
            levels.append(None)
        mark=None if deadline=='36' else 550
        if mark not in levels:
            levels.append(mark)
        ax.axhline(levels.index(mark),linestyle='--',color='#333c3c',linewidth=1)
        for x,(name,rs) in enumerate(results['rows'].items()):
            for y,level in enumerate(levels):
                count=sum(r[key]==level for r in rs)
                if count:
                    ax.scatter(x,y,s=60+count*48,color=colors[x],zorder=3)
                    ax.text(x,y,str(count),ha='center',va='center',color='white',fontsize=8,zorder=4)
        ax.set_yticks(range(len(levels)),labels=['>1' if n is None else f'{n/1000:g}' for n in levels])
        ax.set_xticks(range(4),labels=['Shuffle','73–98','77–97','Both'])
        ax.set(xlim=(-.5,3.5),ylim=(-.55,len(levels)-.45),xlabel='Contacts with original starting sizes',
               title=f'Dominance by model time {deadline}')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',color='#e6eae9',linewidth=.7)
    axes[0].set_ylabel('Lowest passing conductance (× original)')
    fig.legend(handles=[Line2D([],[],ls='--',color='#333c3c',label='Area-ranked reference threshold')],
               loc='outside upper center',frameon=False)
    fig.savefig(HERE/'competitor_thresholds.png',dpi=160)


if __name__=='__main__':
    results=analyze()
    save(HERE/'results.json',results)
    plot(results)
