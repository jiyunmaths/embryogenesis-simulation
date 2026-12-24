"""Audit Arm A from its history rows and the separately saved v3 replay."""
import numpy as np
from replay import HERE, OUTPUT, REGISTERED, rc, read

def summarize():
    archive=read(REGISTERED/'arms_ab.json')
    reruns=read(OUTPUT/'results.json')
    assert set(archive)==set(reruns)==set(rc.HISTORIES)
    clocks=0; rows=[]; clean=True
    for s in rc.S_LADDER:
        for t in rc.HORIZONS:
            key=f's={s:.3e}|T={t:g}'
            group=[]; all_uniform=[]; replay_errors=[]; water_errors=[]
            for tag in rc.HISTORIES:
                a=archive[tag]['arm_a'][key]
                p=a['primary']
                assert a['qualified'] and a['gates']['budget'] and a['gates']['share'] and a['gates']['winner']
                solvers=('primary','check','lsoda') if tag=='h1307_zero' else ('primary','check')
                for method in solvers:
                    other=a[method]
                    assert other['min_volume_over_vstar']>0 and other['water_budget_error']<1e-7
                    assert (other['dominance_from'] is None)==(p['dominance_from'] is None)
                    clocks+=1
                    water_errors.append(other['water_budget_error'])
                rr=[r for r in reruns[tag]['rows'] if (r['scale'],r['horizon'])==(s,t)]
                assert len(rr)==2 and {r['seed'] for r in rr}=={0,1}
                for r in rr:
                    with np.load(OUTPUT/tag/f'{key.replace("|","_")}_seed{r["seed"]}.npz') as tr:
                        shares=tr['largest_share']; water=tr['total_water']; end=tr['end_volume']
                        assert len(shares)==len(water)==len(tr['time'])==round(t/.2)+1
                        assert np.all(water>0) and np.all(end>0)
                        assert np.isclose(end.max()/end.sum(),shares[-1],rtol=0,atol=1e-13)
                        assert np.isclose(end.sum(),water[-1])
                        assert r['budget']<1e-7 and r['min_volume']>0
                        water_errors.append(r['budget'])
                        if not r['seed']:
                            n=reruns[tag]['contacts']
                            deviation=float(np.max(abs(shares-1/n)))
                            assert np.isclose(r['uniform_share_deviation'],deviation,rtol=0,atol=1e-14)
                            all_uniform.append((deviation,r['dominance_from'] is not None))
                        else:
                            diff=abs(shares[-1]-p['largest_share'])
                            passed=(diff<.005 and r['registered_time_match'] and
                                    (p['dominance_from'] is None or r['registered_winner_match']))
                            clean=clean and passed
                            replay_errors.append(float(diff))
                group.append(dict(history=tag,dominance=p['dominance_from'],share=p['largest_share'],
                                  open_pockets=p['open_pockets'],water_relative_to_start=p['total_water_ratio']))
            rows.append(dict(scale=s,horizon=t,by_history=group,
                dominated=sum(g['dominance'] is not None for g in group),
                share_range=[min(g['share'] for g in group),max(g['share'] for g in group)],
                max_replay_share_error=max(replay_errors),uniform_dominated=sum(int(b) for _,b in all_uniform),
                max_uniform_share_deviation=max(d for d,_ in all_uniform),max_budget_error=max(water_errors)))
    assert clocks==210
    forecasts={}
    for name,passed in (
        ('F1',all(r['dominated']==0 for r in rows if r['scale']<=rc.S_WIDE and r['horizon']==36)),
        ('F2',all(r['dominated']==0 and r['share_range'][1]<.02 for r in rows if r['scale']<=rc.S_WIDE and r['horizon']==360)),
        ('F3',next(r['dominated'] for r in rows if r['scale']==.01 and r['horizon']==36)<=1),
        ('F4',next(r['dominated'] for r in rows if r['scale']==.1 and r['horizon']==36)>=4)):
        assert passed==read(REGISTERED/'summary.json')['score']['forecasts'][name]['outcome']
        forecasts[name]=passed
    result=dict(registered_clocks=clocks,paired_conditions=98,replay_conditions=196,
                checked_source=rc.sha256_file(REGISTERED/'arms_ab.json'),
                replay_results=rc.sha256_file(OUTPUT/'results.json'),seeded_replay_passed=bool(clean),
                forecasts=forecasts,rows=rows)
    rc.write_json(HERE/'ladder_results.json',result)
    return result

def plot(result):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig=Figure(figsize=(9,4.1),layout='constrained'); FigureCanvasAgg(fig)
    axes=fig.subplots(1,2,sharex=True,sharey=True)
    for ax,t in zip(axes,rc.HORIZONS):
        panel=sorted((r for r in result['rows'] if r['horizon']==t),key=lambda r:r['scale'])
        x=[r['scale'] for r in panel]
        shares=np.array([[100*h['share'] for h in r['by_history']] for r in panel])
        ax.fill_between(x,shares.min(axis=1),shares.max(axis=1),color='#bed7ea',label='Range over 7 histories')
        for i in range(7):
            ax.plot(x,shares[:,i],'.-',lw=.65,ms=4,color='#19608b',alpha=.70)
        ax.axhline(80,ls='--',lw=1,color='#a44914',label='80% dominance criterion')
        ax.axvspan(rc.S_NARROW,rc.S_WIDE,color='#ccc5ac',alpha=.45,label='Rigid-slit comparisons')
        ax.set(xscale='log',yscale='log',ylim=(.23,135),yticks=[.3,1,10,80],yticklabels=['0.3','1','10','80'],
               xlabel='Conductance relative to original',title=f'Model time {t:g}')
        ax.grid(axis='y',color='.9',lw=.65)
        ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('Largest pocket share at endpoint (%)')
    axes[0].legend(loc='upper left',bbox_to_anchor=(0,.87),frameon=False,fontsize=8)
    fig.savefig(HERE/'conductance_ladder.png',dpi=165)

if __name__=='__main__':
    plot(summarize())
