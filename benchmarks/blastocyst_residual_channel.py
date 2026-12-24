"""Replay the two archived survivor states through the measured 3D Stokes response."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

from benchmarks.blastocyst_hydraulics import VSTAR
from benchmarks.blastocyst_residual_channel_fields import PROTOCOL
from embryo.reporting import write_json

TIMES=np.arange(121)/10


def load_state(archive, sign):
    fname=archive/'tetrahedron'/f'leaky_{sign:+d}_fine.npz'
    with np.load(fname) as z:
        if z['time'][-1]!=12 or list(np.flatnonzero(z['active'][-1])) != [2,3]:
            raise ValueError('Unexpected source endpoints')
        volumes=z['volume'][-1]
        amounts=z['solute'][-1]
        if not np.allclose(amounts/volumes,3,rtol=1e-10):
            raise ValueError('Source concentration differs from shared reference')
        return dict(volume=volumes[[2,3]],solute=amounts[[2,3]],
                    other_volume=volumes[[0,1,4,5]].sum(), prior_bath=float(z['bath_water'][-1]),
                    sha256=hashlib.sha256(fname.read_bytes()).hexdigest())


def pressure(v):
    return 2/np.cbrt(v/VSTAR)


def sealed_prediction(initial, others, conductance):
    small, large=sorted(initial)
    total=large+small
    target=.8*(total+others)
    def inverse_flow(v):
        return 1/(conductance*(pressure(total-v)-pressure(v)))
    return quad(inverse_flow,large,target,epsabs=1e-7,epsrel=1e-11)[0]


def replay(state, modes, valve, max_step):
    initial=state['volume']
    y=np.r_[initial,state['solute'],0.,0.,0.]
    # Order: physical left/right volumes and solutes, center-cut volume,
    # bath volume and bath solute. Positive central flux points left to right.
    history=np.full((len(TIMES),len(y)),np.nan)
    q_saved=np.full(len(TIMES),np.nan)
    b_saved=np.full(len(TIMES),np.nan)
    schedule={'sealed':[(0.,12.,False)],'open':[(0.,12.,True)],
              'reseal':[(0.,3.,True),(3.,12.,False)]}[valve]
    for start,end,open_ in schedule:
        row=modes[open_]
        response=np.asarray(row['port_outward'])[:,:2]
        cut=np.asarray(row['cut'])[:2]
        def rate(t,v):
            p=pressure(v[:2])
            outward=response@p
            q=cut@p
            bath=outward[2] if open_ else 0.
            c=v[2:4]/v[:2]
            j=q*(c[0] if q>=0 else c[1])
            jb=bath*c[0]
            return np.r_[outward[:2],-j-jb,j,q,bath,jb]
        mask=(TIMES>=start)&(TIMES<=end)
        sol=solve_ivp(rate,(start,end),y,method='DOP853',t_eval=TIMES[mask],
                      max_step=max_step,atol=1e-12,rtol=1e-10)
        if not sol.success or np.min(sol.y[:4])<=0:
            raise RuntimeError('Volume or solute integration failed')
        history[mask]=sol.y.T
        p=pressure(sol.y[:2])
        q_saved[mask]=cut@p
        b_saved[mask]=response[2]@p if open_ else 0.
        y=sol.y[:,-1]
    v=history[:,:2]
    amount=history[:,2:4]
    cross,bath,bath_solute=history[:,4:].T
    total=v.sum(axis=1)+state['other_volume']
    share=v.max(axis=1)/total
    local=np.stack((v[:,0]-initial[0]+cross+bath,v[:,1]-initial[1]-cross),axis=1)
    error=dict(
        local=max(np.max(abs(local)/initial),np.max(abs(amount-3*v)/(3*initial))),
        water=np.max(abs(total-total[0]+bath))/total[0],
        solute=np.max(abs(amount.sum(axis=1)-amount[0].sum()+bath_solute))/amount[0].sum())
    stats=dict(cut_rate_start=q_saved[0],cut_rate_at_3_after_valve=q_saved[30],
               mean_rate_after_3=(cross[-1]-cross[30])/9,
               entry_share=share[0],end_share=share[-1],
               end_volumes=v[-1],net_cut=cross[-1],net_cut_after_3=cross[-1]-cross[30],
               bath_before_3=bath[30],bath_after_3=bath[-1]-bath[30],
               bath_total=bath[-1], net_water_received=v[-1]-initial,
               reached_80_by_12=bool(np.any(share>=.8)),errors=error)
    return dict(time=TIMES,volume=v,solute=amount,net_cut=cross,bath=bath,bath_solute=bath_solute,
                cut_rate=q_saved,bath_rate=b_saved,share=share),stats


def plot(root, states, n):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig=Figure(figsize=(9.7,4),layout='constrained')
    FigureCanvasAgg(fig)
    ax,chart=fig.subplots(1,2,gridspec_kw={'width_ratios':[1.15,1]})
    fp=root/'fields'/f'narrow-{n}-sealed.npz'
    with np.load(fp) as f:
        p=pressure(states[1]['volume'])
        cell=f['cells']
        grid=np.full(tuple(f['fluid_shape']),np.nan)
        grid[tuple(cell.T)] = f['pressure_basis']@p
        grid=grid[1:-2,1:-2,1:-2]
        k=round(.375*n)
        im=ax.imshow(grid[:,:,k].T,origin='lower',extent=(0,1.5,0,1.125),
                     interpolation='nearest',cmap='cividis',aspect='equal')
        speed=f['velocity_basis']@p
        u=[]
        for axis in (0,1):
            faces=f[f'faces_{axis}']
            values=np.zeros(tuple(f['fluid_shape']))
            off=f['offsets'][axis]
            values[tuple(faces.T)]=speed[off:off+len(faces)]
            u.append(((values+np.roll(values,-1,axis))/2)[1:-2,1:-2,1:-2][:,:,k].T)
        x=(np.arange(grid.shape[0])+.5)/n
        y=(np.arange(grid.shape[1])+.5)/n
        stride=max(1,n//6)
        ax.quiver(x[::stride],y[::stride],u[0][::stride,::stride],u[1][::stride,::stride],
                  color='white',pivot='middle',width=.006)
        ax.axvline(.75,linestyle=':',color='0.6',linewidth=.8)
        fig.colorbar(im,ax=ax,shrink=.7,label='Model pressure')
    ax.set(title='Residual slit, sealed bath',xlabel='x',ylabel='y')
    for kind,color in [('wide','#0072B2'),('narrow','#D55E00'),('plug','#474747')]:
        with np.load(root/'trajectories'/f'{kind}_sealed_+1_fine.npz') as f:
            chart.plot(f['time'],-1e3*f['net_cut'],label={'narrow':'Narrow slit','wide':'Wide slit','plug':'Plug'}[kind],color=color)
    chart.set(xlabel='Time after restart',ylabel='Water received by larger pocket\n(10⁻³ model volume)',
              title='Same two starting pockets')
    chart.grid(axis='y',alpha=.25)
    chart.spines[['right','top']].set_visible(False)
    chart.legend(frameon=False)
    fig.savefig(root/'residual_channel.png',dpi=180)


def run(root, archive):
    if (root/'summary.json').exists():
        raise FileExistsError('Use a new directory for another run')
    if (root/'protocol.md').read_bytes()!=PROTOCOL.read_bytes():
        raise ValueError('Protocol mismatch')
    fixture=json.loads((archive/'tetrahedron/results.json').read_text())
    if not fixture['passed'] or fixture['sites'][2:4]!=[[0,3],[1,2]]:
        raise ValueError('Unqualified source')
    registration=json.loads((root/'fields/qualification.json').read_text())
    states={s:load_state(archive,s) for s in (1,-1)}
    output=root/'trajectories'
    output.mkdir(exist_ok=True)
    cases,checks,projections={},{},{}
    for kind in ('plug','narrow','wide'):
        n=registration['finest'][kind]
        def load(h,mode):
            return json.loads((root/'fields'/f'{kind}-{h}-{mode}.json').read_text())
        modes={False:load(n,'sealed'),True:load(n,'open')}
        for sign,state in states.items():
            if kind!='plug':
                g=modes[False]['cut'][0]
                projections[f'{kind}_{sign:+d}']=sealed_prediction(state['volume'],state['other_volume'],g)
                if kind=='narrow':
                    p=pressure(state['volume'])
                    for h in sorted(set([8,16,24,n])):
                        q=np.array(load(h,'sealed')['cut'])@p
                        checks[f'narrow_direction_{sign}_{h}']=q*(p[0]-p[1])>0
            for valve in ('sealed','open','reseal'):
                key=f'{kind}_{valve}_{sign:+d}'
                pairs={}
                for clock,step in [('coarse',.2),('fine',.1)]:
                    path,data=replay(state,modes,valve,step)
                    np.savez_compressed(output/f'{key}_{clock}.npz',**path)
                    pairs[clock]=path
                    checks[key+'_'+clock+'_budget']=max(data['errors'].values())<1e-8
                    if clock=='fine':
                        cases[key]=data
                checks[key+'_clock']=np.max(abs(pairs['fine']['share']-pairs['coarse']['share']))<.0001
                if kind=='plug':
                    checks[key+'_blocked']=np.max(abs(pairs['fine']['net_cut']))<1e-10
                if valve=='reseal':
                    checks[key+'_bath_sealed']=abs(cases[key]['bath_after_3'])<1e-10
                    checks[key+'_matched_open_prefix']=abs(cases[key]['bath_before_3']-
                        cases[f'{kind}_open_{sign:+d}']['bath_before_3'])<1e-10
    source_files=[PROTOCOL,Path(__file__),Path(__file__).with_name('blastocyst_channel_stokes.py'),
                  Path(__file__).with_name('blastocyst_residual_channel_fields.py'),
                  Path(__file__).with_name('blastocyst_hydraulics.py')]
    result=dict(cases=cases,checks=checks,conditional_sealed_time_to_80=projections,
                states={str(k):v for k,v in states.items()},spatial_pass=registration['passed'],
                passed=registration['passed'] and all(checks.values()),
                hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files})
    plot(root,states,registration['finest']['narrow'])
    write_json(root/'summary.json',result)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('archive',type=Path)
    args=parser.parse_args()
    if not run(args.root,args.archive)['passed']:
        raise SystemExit(1)
