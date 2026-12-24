"""Validate the saved sampled trajectories and compare shuffle distributions by network."""
import hashlib
import numpy as np

from shuffle import HERE, PARENT, OUT, GRID, HORIZONS, COMMON, N, parent, rc, read, save, starting_assignment

CENSORED = len(GRID)
INDEX = {level:i for i,level in enumerate(GRID)}
TAGS = rc.HISTORIES
TARGET = 'h1303'


def replay(track, clock, v, score):
    t,water,share,owner,end=[track[key] for key in ('time',f'{clock}_water',f'{clock}_share',
                                                   f'{clock}_winner',f'{clock}_end_volume')]
    assert all(np.all(np.isfinite(a)) for a in (water,share,end))
    assert np.all(water>0) and np.all(end>0) and np.all((share>0)&(share<=1))
    assert np.isclose(water[0],v.sum()) and np.isclose(share[0],v.max()/v.sum())
    assert np.isclose(water[-1],end.sum()) and np.isclose(share[-1],end.max()/end.sum())
    assert owner[0]==v.argmax() and np.all((owner>=0)&(owner<len(v))) and owner[-1]==end.argmax()
    for h,row in score.items():
        n=round(int(h)/rc.DT_SAMPLE)+1
        ok=(share[:n]>=.8)&(water[:n]>=.5*water[0])
        hits=np.flatnonzero(ok[2:]&ok[1:-1]&ok[:-2]&(owner[2:n]==owner[1:n-1])&(owner[1:n-1]==owner[:n-2]))
        r=row[clock]
        assert (None if not len(hits) else t[hits[0]])==r['onset']
        assert r['share']==share[n-1] and r['winner']==owner[n-1]


def collect():
    reg=read(OUT/'registration.json')
    assert reg['grid']==list(GRID) and reg['permutations']==N
    for k,p in [('inputs',parent.OUT/'inputs.json'),('protocol',HERE/'protocol.md'),
                ('producer',HERE/'shuffle.py'),('matched_runner',PARENT/'run.py')]:
        assert reg[k]==rc.sha256_file(p)
    seeds=read(parent.OUT/'inputs.json')['histories']
    records={h:{tag:[] for tag in TAGS} for h in HORIZONS}
    common={h:{tag:[] for tag in TAGS} for h in HORIZONS}
    original={h:{tag:[] for tag in TAGS} for h in HORIZONS}
    audit=dict(placements=0,settings=0,comparison_count=0,boundary_checks=0,refinements=[],
               unresolved=[],max_water_residual=0.)
    for tag in TAGS:
        for key,filename in [('matched_file',f'{tag}_matched.npy'),('network_file',f'{tag}_network.npz')]:
            assert seeds[tag][key]==rc.sha256_file(parent.OUT/filename)
        seen=set()
        ranked=read(OUT/f'{tag}_ranked_control.json')
        prior=read(parent.OUT/tag/'1000_360.json')
        assert all(parent.paired(r,prior[h]['selected']) for h,r in ranked.items())
        for rep in range(1,N+1):
            d=OUT/tag/f'shuffle_{rep:02d}'
            _,v,indices=starting_assignment(tag,rep)
            np.testing.assert_array_equal(indices,np.load(d/'permutation.npy'))
            seen.add(hashlib.sha256(indices.tobytes()).digest())
            results=read(d/'thresholds.json')
            levels={h:{} for h in HORIZONS}
            for path in sorted(d.glob('[0-9]*.json')):
                i=int(path.stem)
                row=read(path)
                panel=row['horizons']
                with np.load(path.with_suffix('.npz')) as track:
                    np.testing.assert_array_equal(track['time'],np.round(np.arange(round(row['limit']/rc.DT_SAMPLE)+1)*rc.DT_SAMPLE,10))
                    for clock in ('lsoda','coarse'):
                        replay(track,clock,v,panel)
                for h,r in panel.items():
                    h=int(h)
                    levels[h][i]=r['selected']
                    agrees=parent.paired(r['lsoda'],r['coarse'])
                    if agrees:
                        assert r['selected']==r['lsoda']
                    else:
                        audit['refinements'].append([tag,rep,i,h])
                        ref=r['xfine'] if parent.paired(r['xfine'],r['lsoda_ref']) else None
                        assert r['selected']==ref
                    for key,x in r.items():
                        if x and key!='selected':
                            assert x['min_volume']>0 and x['budget']<1e-7
                            audit['max_water_residual']=max(audit['max_water_residual'], x['budget'])
                    audit['comparison_count']+=1
                audit['settings']+=1
            for h,ls in levels.items():
                panel=results[str(h)]
                bad=set(panel['unresolved'])
                if bad:
                    audit['unresolved'].append([tag,rep,h,sorted(bad)])
                exact_pass=[i for i,r in ls.items() if i not in bad and r is not None and r['onset'] is not None]
                first=min(exact_pass,default=None)
                if panel['qualified']:
                    assert first==panel['first']
                    assert all(i in ls and i not in bad for i in GRID if first is None or i<=first)
                # Interval in sampled threshold categories if numerical qualifications failed.
                hi=INDEX[first] if first is not None else CENSORED
                lo=min([hi]+[INDEX[i] for i in GRID if i in bad or i not in ls])
                records[h][tag].append([lo,hi])
                for key,store,level in [('common',common,COMMON[h]),('original',original,1000)]:
                    assert panel[key]==ls[level]
                    store[h][tag].append(None if level in bad or ls[level] is None else ls[level]['onset'] is not None)
                if rep==1:
                    assert panel['checks']
                    for ix,c in panel['checks'].items():
                        i=int(ix)
                        if i not in bad and not parent.paired(ls[i],c['fine']):
                            assert parent.paired(c['xfine'],c['lsoda_ref'])
                        audit['boundary_checks']+=1
            audit['placements']+=1
        assert len(seen)==N
    return records,common,original,audit


def compare(sample,rng):
    # Use the same 1303 bootstrap draw for all six contrasts in each replicate.
    target=np.asarray(sample[TARGET])
    weights={tag:rng.multinomial(N,np.ones(N)/N,size=20000)/N for tag in TAGS}
    lower_boot=np.zeros(20000); upper_boot=np.zeros(20000)
    pair_stats={}; dbl=0.
    for tag in TAGS:
        if tag==TARGET:
            continue
        other=np.asarray(sample[tag])
        vals=[]
        for a,b,boot in [(target[:,0],other[:,1],lower_boot),(target[:,1],other[:,0],upper_boot)]:
            wins=a[:,None]>b[None,:]
            ties=a[:,None]==b[None,:]
            scores=wins+.5*ties
            boot+=np.einsum('bi,ij,bj->b',weights[TARGET],scores,weights[tag],optimize=True)/6.
            vals.append(dict(score=float(scores.mean()),greater=float(wins.mean()),ties=float(ties.mean())))
        pair_stats[tag]=vals
        dbl+=float(np.mean((target[:,0,None]==CENSORED)&(other[None,:,0]==CENSORED)))/6.
    result=dict(by_comparator=pair_stats,double_censored_fraction=dbl)
    for key in ('score','greater','ties'):
        result[key]=[np.mean([v[i][key] for v in pair_stats.values()]) for i in (0,1)]
    if all(np.all(np.asarray(v)[:,0]==np.asarray(v)[:,1]) for v in sample.values()):
        result['bounds_ordering_double_censored_pairs']=[result['score'][0]-.5*dbl,result['score'][1]+.5*dbl]
    result['bootstrap_95']=[np.percentile(lower_boot,2.5),np.percentile(upper_boot,97.5)]
    return result


def analyze():
    records,common,original,audit=collect()
    rng=np.random.Generator(np.random.PCG64(20261203))
    summary={}
    for h in HORIZONS:
        stats={}
        for tag,ss in records[h].items():
            thresholds=np.array(ss)
            stats[tag]=dict(categories=ss,middle_two=np.sort(thresholds,axis=0)[N//2-1:N//2+1].tolist(),
                            range_categories=[int(thresholds[:,0].min()),int(thresholds[:,1].max())],
                            histogram=[int(np.sum((thresholds[:,0]==i)&(thresholds[:,1]==i))) for i in range(CENSORED+1)],
                            uncertain=int(np.sum(thresholds[:,0]!=thresholds[:,1])),
                            common_pass=common[h][tag].count(True),common_unknown=common[h][tag].count(None),
                            original_pass=original[h][tag].count(True),original_unknown=original[h][tag].count(None))
        summary[str(h)]=dict(histories=stats,comparison=compare(records[h],rng))
    return dict(grid=GRID,shuffles=N,audit=audit,outcomes=summary)


def plot(result):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import LinearSegmentedColormap

    fig=Figure(figsize=(10,6.1),layout='constrained')
    FigureCanvasAgg(fig)
    axes=fig.subplots(2,1,sharex=True)
    cmap=LinearSegmentedColormap.from_list('pocket',['#fbfaf7','#c4ded9','#5ba499','#005c56'])
    for ax,h in zip(axes,HORIZONS):
        panel=result['outcomes'][str(h)]['histories']
        a=np.array([panel[t]['histogram'] for t in TAGS])
        ax.imshow(a,aspect='auto',interpolation='none',cmap=cmap,vmin=0,vmax=N)
        for y,x in zip(*np.nonzero(a)):
            ax.text(x,y,str(a[y,x]),ha='center',va='center',size=9,color='white' if a[y,x]>=12 else '#183537')
        ax.set_yticks(range(7),labels=[tag[1:5] for tag in TAGS])
        ax.get_yticklabels()[2].set_fontweight('bold')
        ax.set(ylabel='History',title=f'First conductance to reach dominance by model time {h}')
        ax.spines[:].set_visible(False)
    axes[-1].set_xticks(range(CENSORED+1),labels=[f'{x/1000:g}' for x in GRID]+['>1'])
    axes[-1].set_xlabel('Lowest tested conductance (× original). Numbers give shuffles out of 16.')
    fig.savefig(HERE/'shuffled_thresholds.png',dpi=160)


if __name__=='__main__':
    r=analyze()
    save(HERE/'results.json',r)
    plot(r)
