"""Reconstruct the comparison and check steady pressure loss by radial integration."""
import argparse
import hashlib
import json
from pathlib import Path
from dataclasses import asdict
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib.pyplot as plt
from simulate import Case,HERE,LOCK


def steady(arm):
    def mismatch(q):
        def dpdr(r,p):
            u=np.clip((8.-r)/.25+.5,0.,1.)
            c=0. if arm=='rigid' else .001 + (.006*u*u*(3-2*u) if arm=='peel' else 0.)
            return -12*.001*q/(.25*r*(.05+c*p)**3)
        p_rim=12*.001*q/.15**3
        sol=solve_ivp(dpdr,(8.,2.),[p_rim],rtol=1e-10,atol=1e-12,max_step=.03)
        assert sol.success
        return sol.y[0,-1]-50.
    return brentq(mismatch,0.,50*.15**3/(12*.001),xtol=1e-12)*.06


def main(raw):
    main_rows=[];finite=[]
    for f in sorted(raw.glob('*.json')):
        r=json.loads(f.read_text())
        (finite if 'donor_start_pL' in r else main_rows).append(r)
    assert len(main_rows)==72 and len(finite)==16
    results={};checks=[]
    for arm in ('rigid','thicken','peel'):
        rows=[r for r in main_rows if r['case']==asdict(Case(arm))]
        select=lambda n,m: next(r for r in rows if (r['n'],r['solver'])==(n,m))
        medium,fine,ref=select(96,'BDF'),select(192,'BDF'),select(192,'Radau')
        exact=steady(arm)
        t=medium['trace']['minute'].index(10.)
        fmean=medium['trace']['outlet_flux_pL_min'][t]
        steady_err=abs(fmean/exact-1)
        checks.append(steady_err<.02)
        grid=abs(medium['export25_pL']/fine['export25_pL']-1)
        clock=abs(ref['export25_pL']/fine['export25_pL']-1)
        arrivals=[r['onset_rim_min'] for r in (medium,fine,ref)]
        times_ok=all(x is None for x in arrivals) or (all(x is not None for x in arrivals) and np.ptp(arrivals)<.1)
        checks.extend([grid<.02,clock<.02,times_ok])
        results[arm]=dict(fine={k:v for k,v in fine.items() if k!='case'},grid_relative_difference=grid,
            solver_relative_difference=clock,steady_radial_flux_pL_min=exact,steady_relative_error=steady_err,
            rim_arrivals_min=arrivals)
    checks.append(max(r['water_residual_pL'] for r in main_rows+finite)<1e-6)
    grouped=[]
    for med in (x for x in main_rows if x['n']==96):
        coarse=next(x for x in main_rows if x['n']==48 and x['case']==med['case'])
        delta=abs(med['export25_pL']-coarse['export25_pL'])/max(1e-14,med['export25_pL'])
        grouped.append(dict(case=med['case'],relative_difference=delta,agreement_on_arrival=
                            (med['onset_rim_min'] is None)==(coarse['onset_rim_min'] is None)))
    measurements=json.loads((HERE.parent/'2026-12-02-e2-drainage/predictions.json').read_text())['measurements']
    losses={k:row[2][0]-row[3][0] for k,row in measurements.items()}
    trimmed=lambda r:{k:v for k,v in r.items() if k!='trace'}
    rec=dict(protocol=LOCK,primary_solver_runs=len(main_rows),finite_solver_runs=len(finite),
             max_water_error_pL=max(r['water_residual_pL'] for r in main_rows+finite),
             primary=results,primary_gates_pass=bool(all(checks)),e2_donor_net_losses_pL=losses,
             grid_sensitivity=grouped,scenarios=[trimmed(r) for r in main_rows if r['n']==96],
             finite_donor=[trimmed(r) for r in finite],files={
                 f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(raw.glob('*.json'))})
    snapshots=sorted((raw/'stokes').glob('*_*.json'))
    data=[json.loads(p.read_text()) for p in snapshots]
    assert len(data)==14
    lookup={(r['zone_um'],r['sec'],r['n']):r for r in data}
    stokes_checks=[]
    for r in (d for d in data if d['n']==3200):
        coarse=lookup[r['zone_um'],r['sec'],1600]
        stokes_checks.append(dict(zone_um=r['zone_um'],second=r['sec'],
            refined_ratio=r['stokes']/r['continuous_gap'],
            relative_grid_change=abs(coarse['stokes']/r['stokes']-1),
            max_water_residual=max(r['water_error'],coarse['water_error'])))
    rec['stokes_snapshots']=stokes_checks
    rec['all_stokes_spot_checks_pass']=all(r['relative_grid_change']<.05 and r['max_water_residual']<1e-8 for r in stokes_checks)
    rec['ancillary_refinement']=[json.loads(p.read_text()) for p in sorted((raw/'partial_refinement').glob('*.json'))]
    assert len(rec['ancillary_refinement'])==2 and rec['all_stokes_spot_checks_pass']
    (HERE/'audit.json').write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n')
    assert rec['primary_gates_pass']
    fig,axes=plt.subplots(1,2,figsize=(9,3.55),layout='constrained')
    colors={'rigid':'#4a5263','thicken':'#17677b','peel':'#ab5130'}
    names={'rigid':'Fixed walls','thicken':'Film thickening','peel':'Peeling + thickening'}
    for ax,cohort,title in zip(axes,(main_rows,finite),('Prescribed pressure','Finite donor')):
        a,b=min(losses.values()),max(losses.values())
        ax.fill_between([24.4,25.6],a,b,color='#71975d',alpha=.55)
        for arm in colors:
            row=next(r for r in cohort if r['case']==asdict(Case(arm)) and r['n']==96 and r.get('zone_um',.25)==.25)
            tr=row['trace']
            ax.plot(tr['minute'],tr['exported_pL'],label=names[arm],lw=2,color=colors[arm])
        ax.axvline(25,ls=':',color='0.5',lw=.8)
        ax.set(xlabel='Minutes from load onset',title=title,xlim=(0,35),ylim=(0,None))
        ax.spines[['right','top']].set_visible(False)
    axes[0].set_ylabel('Cumulative outlet volume (pL)')
    axes[0].legend(frameon=False,fontsize=8,loc='upper left')
    axes[1].text(24, (a+b)/2, 'e2 loss at 25 min',ha='right',va='center',fontsize=8,color='#456438')
    fig.savefig(HERE/'junction_transfer.png',dpi=170)
    print('Primary grid, time, steady, and budget gates passed.')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('raw',type=Path)
    main(parser.parse_args().raw)
