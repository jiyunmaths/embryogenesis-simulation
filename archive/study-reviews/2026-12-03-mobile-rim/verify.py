"""Check frozen numerical decisions and independently reconstruct the water trajectories."""
import sys,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run import put,sha
def get(p):return json.loads(p.read_text())
def first(t,mask):
    ii=np.flatnonzero(mask)
    return None if not len(ii) else float(t[ii[0]])
def score(s):
    for f,d in get(s/'registration.json')['files'].items():assert sha(Path(f))==d
    L={lev:get(s/f'{lev}.json') for lev in ('coarse','middle','fine','clock')}
    rows=L['fine']['rows'];m=rows['mobile'];p=rows['pinned'];a=m['arms']['positive']
    mf=np.load(s/'fine_mobile.npz');mirror=np.load(s/'fine_mirror.npz');t=mf['t'];G=mf['G'];store=mf['storage']
    checks={};reports={};arms=[q for r in rows.values() for q in r['arms'].values()]
    checks['blocked_subthreshold_zero']=max(rows['blocked']['arms']['positive']['max_abs'],rows['subthreshold']['arms']['positive']['max_abs'],m['arms']['zero']['max_abs'])<1e-8
    checks['opposite_head']=np.max(abs(mf['X_negative']+mf['X_positive']))<1e-8 and mf['X_reverse'][round(4/.025)]>0 and mf['X_reverse'][-1]<0
    checks['closure']=7<m['close']<14 and abs(m['close']-L['middle']['rows']['mobile']['close'])<=.05
    checks['rims_move']=m['left']>0 and m['right']>0 and p['left']==0 and p['right']==0
    checks['reflect']=np.max(abs(mf['walls']-mirror['walls'][:,:,::-1]))<1e-9 and np.max(abs(mf['rims']-mirror['rims'][:,:,::-1]))<1e-9 and np.max(abs(mf['Rcenter']-mirror['Rcenter'][:,::-1]))<1e-9
    dif={}
    for lev,other,lim in [('fine','middle',.03),('clock','fine',.01)]:
        dif[lev]={}
        for mode in ['mobile','pinned','mirror']:
            u=L[lev]['rows'][mode];v=L[other]['rows'][mode]
            scores={k:abs(u[k]-v[k])/max(abs(u[k]),1e-12) for k in ['peak','area','left','right']}
            for arm,c in u['arms'].items():
                if arm!='zero':scores['gross_'+arm]=abs(1-v['arms'][arm]['gross']/c['gross'])
            dif[lev][mode]=scores
            checks[f'{lev}_{mode}_refinement']=max(scores.values())<=lim
    checks['known_channel']=abs(L['fine']['straight']/L['fine']['analytic']-1)<.02
    checks['interrupted_channel']=L['fine']['internal_block']==0
    checks['pressure_dissipation']=min(d['diss'] for d in arms)>=0
    # Protocol asks for flow balance, without a pre-fixed tolerance. Report the measured residual.
    reports['max_boundary_imbalance_relative_to_instantaneous_G']=max(x['max_flux_res'] for x in rows.values())
    checks['work_balance']=max(r['mech_res'] for r in rows.values())<.01
    checks['water_budget']=max(max(q['water'],q['local']) for q in arms)<1e-8
    checks['positive_chambers']=min(q['min_inventory'] for q in arms)>0
    meshes=[m for q in arms for m in q['meshes']]
    checks['cell_volumes']=max(v['cell_error'] for v in meshes)<.005
    checks['outer_seal']=min(q['dry_margin'] for q in arms)>0 and all(v['dry'] for v in meshes)
    # The chamber height vanishes at the lens edge away from the throat. Negative
    # pockets there force opposite wall sheets to cross, regardless of remaining cell thickness.
    checks['no_wall_intersection']=min(q['min_inventory'] for q in arms)>=0 and min(q['min_bound'] for q in arms)>0
    reports.update(max_cell_vol_err=max(v['cell_error'] for v in meshes),max_mesh_water_error=max(v['water_error'] for v in meshes),
                   mirror_pre_stop_max_diff=np.max(abs(mf['Rcenter'][:,0]-mf['Rcenter'][:,1])),
                   first_center_rim_reaches_exterior=first(t,mf['Rcenter'].max(axis=1)>=1.5),
                   first_negative_chamber=first(t,mf['V_positive'].min(axis=1)<0),
                   first_hydraulic_closure_sample=first(t,(t>=7)&(G==0)),refinements=dif)
    checks['mobile_transfers_more']=a['gross']>p['arms']['positive']['gross']
    # Uncoupled DOP853 reference using piecewise-linear G and chamber storage
    # differences. This changes the midpoint approximation used in the runner.
    val=0.;arr=[0.]
    for l,r in [(0,1),(1,4),(4,7),(7,14)]:
        head=float(1<=l<7)
        def fun(tt,y):
            return np.interp(tt,t,G)*(head+.12*(np.interp(tt,t,store[:,1]-store[:,0])-2*y))
        take=t[(t>l)&(t<=r)]
        sol=solve_ivp(fun,(l,r),[val],t_eval=take,method='DOP853',max_step=.025,rtol=1e-10,atol=1e-12)
        assert sol.success
        val=sol.y[0,-1];arr.extend(sol.y[0])
    delta=np.max(abs(np.array(arr)-mf['X_positive']))
    reports['independent_signed_trace_error_um3']=delta
    assert delta<1e-4
    for arm in m['arms']:
        x=mf['X_'+arm];v=mf['V_'+arm]
        np.testing.assert_allclose(v[:,0]+x+store[:,0],6,rtol=0,atol=1e-10)
        np.testing.assert_allclose(v[:,1]-x+store[:,1],6,rtol=0,atol=1e-10)
        assert np.isclose(m['arms'][arm]['gross'],sum(abs(np.diff(x))))
    put(s/'verification.json',dict(checks=checks,passed=all(checks.values()),reports=reports))
    return reports

def fig(s,results):
    fig,axs=plt.subplots(1,3,figsize=(12,3.9),constrained_layout=True)
    cols=['#ae4222','#00766d','#55516f']; cases=[(s,'Unrestricted rim'),(s/'support','Rim with stops'),(s,'Pinned rim')]
    for idx,((folder,nm),c) in enumerate(zip(cases,cols)):
        q=np.load(folder/('fine_pinned.npz' if idx==2 else 'fine_mobile.npz'))
        t=q['t'];arr=[q['Rcenter'][:,1],q['V_positive'][:,0],q['X_positive']]
        for ax,f in zip(axs,arr):
            tbad=results['first_center_rim_reaches_exterior'];ok=t<tbad if idx==0 else np.ones(len(t),dtype=bool)
            ax.plot(t[ok],f[ok],color=c,label=nm,linewidth=1.9)
            if idx==0:
                start=np.flatnonzero(ok)[-1];ax.plot(t[start:],f[start:],ls=':',color=c,linewidth=2)
    axs[0].axhline(1.5,color='.4',ls='--',lw=1);axs[0].text(9,1.52,'Outer wall',fontsize=8)
    axs[1].axhline(0,color='.4',ls='--',lw=1)
    for ax,y in zip(axs,['Positive-side rim position (μm)','Left chamber volume (μm³)','Net transfer to right (μm³)']):
        ax.set(xlabel='Synthetic time (s)',ylabel=y,xlim=(0,14));ax.spines[['top','right']].set_visible(False);ax.axvspan(1,7,color='.6',alpha=.09)
    axs[0].legend(frameon=False,fontsize=8,loc='upper right');fig.savefig(s/'rim_comparison.png',dpi=160);plt.close(fig)
if __name__=='__main__':
    S=Path(sys.argv[1]);r=score(S);score(S/'support');fig(S,r)
