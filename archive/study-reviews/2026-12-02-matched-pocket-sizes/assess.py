"""Re-score the saved water trajectories and summarize paired native and matched histories."""
import numpy as np

from prepare import HERE, OUT, OLD, PRIOR, rc, read, save
from run import GRID, HORIZONS, paired


def audit():
    seed = read(OUT/'inputs.json')
    old = read(PRIOR/'thresholds.json')['histories']
    registration = read(OUT/'registration.json')
    assert registration['runner']==rc.sha256_file(HERE/'run.py')
    assert registration['inputs']==rc.sha256_file(OUT/'inputs.json')
    assert seed['parent_thresholds']==rc.sha256_file(PRIOR/'thresholds.json')
    report = {}
    checked_bdf = checked_lsoda = 0
    max_budget = max_clock_share = 0.
    exceptions = []
    for tag in rc.HISTORIES:
        directory = OUT/tag
        initial = np.load(OUT/f'{tag}_matched.npy')
        with np.load(OUT/f'{tag}_network.npz') as net:
            native = net['native']
            cell_ids = net['contact_ids']
            np.testing.assert_array_equal(np.argsort(initial), np.argsort(net['area']))
        seed_data = seed['histories'][tag]
        assert np.isclose(initial.sum(),native.sum(),rtol=1e-12,atol=0.)
        assert seed_data['matched_file'] == rc.sha256_file(OUT/f'{tag}_matched.npy')
        assert seed_data['network_file'] == rc.sha256_file(OUT/f'{tag}_network.npz')
        decision = read(directory/'boundary.json')
        unconfirmed = []
        panels = {str(h):{} for h in HORIZONS}
        for path in sorted(directory.glob('[0-9]*.json')):
            i, limit = map(int,path.stem.split('_'))
            conditions = read(path)
            with np.load(path.with_suffix('.npz')) as track:
                times = track['time']
                np.testing.assert_array_equal(times, np.round(np.arange(round(limit/rc.DT_SAMPLE)+1)*rc.DT_SAMPLE,10))
                for clock in rc.PAIR_DEFAULT:
                    owners = track[f'{clock}_winner']
                    share = track[f'{clock}_share']
                    water = track[f'{clock}_water']
                    end = track[f'{clock}_end_volume']
                    assert np.all((owners>=0)&(owners<len(initial)))
                    assert np.all((share>0)&(share<=1)) and np.all(np.isfinite(water)&(water>0))
                    assert np.all(np.isfinite(end)&(end>0))
                    assert np.isclose(water[0],initial.sum(),rtol=1e-12,atol=0.)
                    assert np.isclose(share[0],initial.max()/initial.sum(),rtol=1e-12,atol=0.)
                    assert np.isclose(end.sum(),water[-1],rtol=1e-12,atol=0.)
                    assert int(owners[0])==int(np.argmax(initial)) and int(owners[-1])==int(np.argmax(end))
                    for h,r in conditions.items():
                        n = round(int(h)/rc.DT_SAMPLE)+1
                        ok = (share[:n]>=.8)&(water[:n]>=.5*water[0])
                        hit = np.flatnonzero(ok[2:]&ok[1:-1]&ok[:-2]&(owners[2:n]==owners[1:n-1])&
                                             (owners[1:n-1]==owners[:n-2]))
                        assert r[clock]['onset']==(float(times[hit[0]]) if hit.size else None)
                        assert share[n-1]==r[clock]['share'] and owners[n-1]==r[clock]['winner']
                        assert r[clock]['budget'] < 1e-7 and r[clock]['min_volume']>0
                        max_budget = max(max_budget,r[clock]['budget'])
            for h,r in conditions.items():
                checked_bdf += 1
                max_clock_share=max(max_clock_share, abs(r['coarse']['share']-r['fine']['share']))
                if not paired(r['coarse'],r['fine']):
                    exceptions.append((tag,i,h))
                    assert 'xfine' in r and 'lsoda' in r
                assert i not in panels[h]
                panels[h][i]=r['selected']
        summary = {}
        for h,panel in panels.items():
            d = decision[h]
            passed = [i for i,r in panel.items() if r and r['onset'] is not None]
            first = min(passed,default=None)
            assert first==d['first']
            assert all(i in panel for i in GRID if first is None or i<=first)
            assert set(panel)==set(map(int,d['grid']))
            for i,checks in d['independently_checked'].items():
                ref=d['grid'][i]
                if ref is not None and int(i) not in d['unresolved']:
                    assert paired(ref,checks['lsoda'])
                max_budget=max(max_budget,checks['lsoda']['budget'])
                checked_lsoda+=1
            unconfirmed.extend(d['unresolved'])
            orig=old[tag][h]
            summary[h]=dict(native=orig['first_pass_milli'], matched=first, lower=d['lower'],
                            onset_at_minimum=panel[first]['onset'] if first else None,
                            checked_grid_points=len(panel), unresolved=d['unresolved'],
                            common_native=orig['all_grid']['1000'], common_matched=panel[1000])
        anchor=read(directory/'1000_360.json')['360']['fine']
        with np.load(directory/'1000_360.npz') as t:
            times=t['time']
            largest=t['fine_share']
            half=float(times[np.flatnonzero(largest>=.5)[0]])
            interval=anchor['onset']-half if anchor['onset'] is not None else None
        with np.load(OLD/tag/'1000_trajectory.npz') as t:
            native_winner=int(np.argmax(t['fine_end_volume']))
        win=int(anchor['winner'])
        report[tag]=dict(horizons=summary,
                         native_sd=seed_data['native']['sd'], native_lead=seed_data['native']['lead'],
                         same_winner_at_1x=win==native_winner, matched_winner_cells=cell_ids[win].tolist(),
                         matched_first_half_share_time_1x=half, matched_half_to_dominance_1x=interval,
                         matched_winner_initial_rank=int(1+np.count_nonzero(initial>initial[win])),
                         unresolved=unconfirmed)
    seed_rows = [r['matched'] for r in seed['histories'].values()]
    for key in ('mean','sd','min','max','runner_up','lead'):
        assert np.ptp([r[key] for r in seed_rows]) < 1e-11
    return dict(histories=report, matched_seed={k:seed_rows[0][k] for k in ('mean','sd','min','max','runner_up','lead')},
                max_percentile_spread=np.ptp([r['percentiles'] for r in seed_rows],axis=0).max(),
                paired_horizon_checks=checked_bdf,edges_repeated_lsoda=checked_lsoda,
                initial_pair_exceptions=exceptions,max_budget_error=max_budget,max_pair_share_difference=max_clock_share)


def plot(record):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MultipleLocator

    fig=Figure(figsize=(12.2,4.1),layout='constrained')
    FigureCanvasAgg(fig)
    layout=fig.add_gridspec(1,3,width_ratios=(1,1,1.28))
    left=fig.add_subplot(layout[0,0])
    axes=[left,fig.add_subplot(layout[0,1],sharey=left)]
    for ax,h in zip(axes,HORIZONS):
        panel=[v['horizons'][str(h)] for v in record['histories'].values()]
        limit=max(x[k]/1000 for x in panel for k in ('native','matched') if x[k] is not None)
        missing=any(x[k] is None for x in panel for k in ('native','matched'))
        right=1.10 if missing else limit+.035
        for y,r in enumerate(panel):
            before,after=(r[k]/1000 if r[k] is not None else 1.05 for k in ('native','matched'))
            ax.plot([before,after],[y-.10,y+.10],color='#afb9bc',lw=1.5)
            for x,key,dy,fill in [(before,'native',-.10,'white'),(after,'matched',.10,'#00756d')]:
                ax.scatter(x,y+dy,marker='>' if r[key] is None else 'o',s=45,zorder=3,
                           facecolor=fill,edgecolor='#414f56' if key=='native' else '#00756d',lw=1.4)
        if missing:
            ax.axvline(1.0,lw=.7,ls=':',color='#545e63')
        ax.set(xlim=(.10,right),title=f'By model time {h}',xlabel='Conductance (× original)')
        ax.xaxis.set_major_locator(MultipleLocator(.2 if missing else .10))
        ax.grid(axis='x',color='#e6ecea',lw=.7)
        ax.spines[['top','right','left']].set_visible(False)
    axes[0].set_yticks(range(7),labels=[str(n) for n in range(1301,1308)])
    axes[0].set(ylim=(6.6,-.65),ylabel='History')
    axes[1].tick_params(labelleft=False)
    handles=[Line2D([],[],ls='',marker='o',mfc='white',mec='#414f56',label='Native sizes'),
             Line2D([],[],ls='',marker='o',color='#00756d',label='Matched sizes'),
             Line2D([],[],ls='',marker='>',color='#536367',label='No pass through 1×')]
    fig.legend(handles=handles,loc='outside upper center',ncol=3,frameon=False)
    trace=fig.add_subplot(layout[0,2])
    others=[]
    for tag in rc.HISTORIES:
        with np.load(OUT/tag/'1000_360.npz') as t:
            time=t['time']
            keep=time<=80
            sample=t['fine_share'][keep]*100
            if tag=='h1303':
                matched=sample
            else:
                others.append(sample)
    with np.load(OLD/'h1303'/'1000_trajectory.npz') as t:
        native=t['fine_largest_share'][keep]*100
    trace.fill_between(time[keep],np.min(others,axis=0),np.max(others,axis=0),color='#d6dfdf',
                       label='Other six, matched range')
    trace.plot(time[keep],native,color='#414f56',ls='--',label='1303, native')
    trace.plot(time[keep],matched,color='#00756d',label='1303, matched')
    trace.axhline(80,ls=':',lw=.9,color='#526360')
    trace.set(xlim=(0,80),ylim=(0,102),xlabel='Model time',ylabel='Largest pocket share (%)',
              title='At original conductance')
    trace.spines[['top','right']].set_visible(False)
    trace.legend(loc='lower right',fontsize=8,frameon=False)
    fig.savefig(HERE/'paired_thresholds.png',dpi=170)


if __name__=='__main__':
    result=audit()
    save(HERE/'thresholds.json',result)
    plot(result)
