"""Verify the sampled grid and make the history-level thresholds and response map."""
import json
from pathlib import Path
import numpy as np
from run import HERE, OUT, GRID, HORIZONS, TIMES, SHARE_TOL, agree, rc, read, save

def audit():
    history_results={}
    rescued=[]; n_verified=0; max_budget=0.; max_clock_share_delta=0.; max_time_delta=0
    source=read(OUT/'inputs.json')
    assert source['protocol']==rc.sha256_file(HERE/'protocol.md')
    assert source['producer']==rc.sha256_file(HERE/'run.py')
    for tag in rc.HISTORIES:
        directory=OUT/tag
        by_horizon={str(h):{} for h in HORIZONS}
        checks=read(directory/'independent.json')
        decisions={str(h):read(directory/f'decision_{h}.json') for h in HORIZONS}
        for i in GRID:
            row=read(directory/f'{i:04d}.json')
            assert row['milli']==i and row['history']==tag
            with np.load(directory/f'{i:04d}_trajectory.npz') as track:
                np.testing.assert_array_equal(track['time'],TIMES)
                for clock,data in row['clocks'].items():
                    share=track[f'{clock}_largest_share']
                    water=track[f'{clock}_total_water']
                    end=track[f'{clock}_end_volume']
                    assert all(np.all(np.isfinite(v)) for v in (water,end,share))
                    assert np.all(water>0) and np.all(end>0) and np.all((share>0)&(share<=1))
                    assert np.isclose(end.max()/end.sum(),share[-1],rtol=0,atol=1e-12)
                    for hz in HORIZONS:
                        h=str(hz);n=round(hz/rc.DT_SAMPLE)+1
                        r=data[h]
                        assert r['share']==share[n-1] and r['min_volume_over_vstar']>0
                        assert r['water_budget_error']<1e-7
                        max_budget=max(max_budget,r['water_budget_error'])
                        eligible=(share[:n]>=.8)&(water[:n]>=.5*water[0])
                        hits=np.flatnonzero(eligible[:-2]&eligible[1:-1]&eligible[2:])
                        # The saved solver's identity-aware run must also match the max-share trace.
                        assert r['onset']==(None if not len(hits) else TIMES[hits[0]])
                for hz in HORIZONS:
                    h=str(hz);fine=row['clocks']['fine'][h];coarse=row['clocks']['coarse'][h]
                    key=f'{i:04d}|{h}'
                    independent=checks.get(key,{})
                    max_clock_share_delta=max(max_clock_share_delta,abs(fine['share']-coarse['share']))
                    enhanced='xfine' in independent
                    if not agree(coarse,fine) or enhanced:
                        assert {'xfine','lsoda'}==set(independent)
                        status='refined' if agree(independent['xfine'],independent['lsoda']) else 'unresolved'
                        if status=='refined':
                            rescued.append(dict(history=tag,scale=i/1000,horizon=hz))
                    else:
                        status='paired'
                    assert (i in decisions[h]['unresolved'])==(status=='unresolved')
                    outcome=decisions[h]['decisions'][str(i)]
                    reference=independent['xfine'] if status=='refined' else fine
                    assert outcome['share']==reference['share'] and outcome['onset']==reference['onset']
                    if 'lsoda' in independent:
                        alt=independent['lsoda'];n_verified+=1
                        assert alt['water_budget_error']<1e-7 and alt['min_volume_over_vstar']>0
                        max_budget=max(max_budget,alt['water_budget_error'])
                        if status!='unresolved':
                            assert agree(alt,reference)
                            if alt['onset'] is not None:
                                max_time_delta=max(max_time_delta,abs(alt['onset']-reference['onset']))
                    by_horizon[h][i]=dict(**outcome,status=status,lsoda=independent.get('lsoda'))
            early=by_horizon['36'][i];late=by_horizon['360'][i]
            if early['status']!='unresolved' and late['status']!='unresolved' and early['onset'] is not None:
                assert late['onset'] is not None
        summary={}
        for h,panel in by_horizon.items():
            passed=[i for i in GRID if panel[i]['onset'] is not None and panel[i]['status']!='unresolved']
            unres=[i for i in GRID if panel[i]['status']=='unresolved']
            first=min(passed) if passed else None
            lo=GRID[GRID.index(first)-1] if first is not None and first!=GRID[0] else None
            if first is not None:
                assert panel[first]['lsoda'] is not None
            if lo is not None:
                assert panel[lo]['lsoda'] is not None
            reversals=[(a,b) for a,b in zip(GRID,GRID[1:]) if panel[a]['onset'] is not None and
                panel[b]['onset'] is None and 'unresolved' not in (panel[a]['status'],panel[b]['status'])]
            summary[h]=dict(first_pass_milli=first,lower_milli=lo,first_onset=panel[first]['onset'] if first else None,
                qualified_minimum=not any(first is None or i<=first for i in unres),unresolved_milli=unres,
                reversals_milli=reversals,all_grid=panel)
        history_results[tag]=summary
    return dict(grid_milli=GRID,histories=history_results,rescued=rescued,independent_horizon_checks=n_verified,
                max_budget_error=max_budget,max_coarse_fine_share_difference=max_clock_share_delta,
                max_boundary_lsoda_onset_difference=max_time_delta)

def plot(result):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch
    fig=Figure(figsize=(10.3,5.8),layout='constrained')
    FigureCanvasAgg(fig)
    axes=fig.subplots(2,1,sharex=True)
    colors=['#e5e9ed','#126c68','#efb070']
    for ax,hz in zip(axes,HORIZONS):
        grid=[]; h=str(hz)
        for j,tag in enumerate(rc.HISTORIES):
            summary=result['histories'][tag][h]; p=summary['all_grid']
            grid.append([2 if p[i]['status']=='unresolved' else int(p[i]['onset'] is not None) for i in GRID])
        ax.pcolormesh((np.array([*GRID,1025])-12.5)/1000,np.arange(8)-.5,grid,
                      cmap=ListedColormap(colors),norm=BoundaryNorm([-.5,.5,1.5,2.5],3),edgecolors='white',linewidth=.3)
        ax.set_yticks(range(7),labels=[str(i) for i in range(1301,1308)])
        ax.set(ylim=(6.5,-.5),ylabel='History',title=f'Dominance by model time {hz}')
        ax.spines[:].set_visible(False)
    axes[-1].set_xticks(np.arange(.1,1.01,.1))
    axes[-1].set_xlabel('Conductance relative to original')
    used=[0,1]+([2] if any(p['unresolved_milli'] for d in result['histories'].values() for p in d.values()) else [])
    fig.legend(handles=[Patch(facecolor=colors[i],label=['Below criterion','Reached 80% for three readings','Unresolved'][i])
                        for i in used],loc='outside upper center',ncol=len(used),frameon=False)
    fig.savefig(HERE/'dominance_grid.png',dpi=160)

if __name__=='__main__':
    report=audit()
    save(HERE/'thresholds.json',report)
    plot(report)
