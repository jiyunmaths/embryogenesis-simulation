"""Hydraulic coarsening with three curved pockets sharing three cell walls."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.blastocyst_coupled_pockets import BASE_VOLUME, CLOCKS, HORIZON, TIMES, depth
from benchmarks.blastocyst_pressurized_doublet import GAMMA, OUTLET, aperture, conductance
from embryo.reporting import write_json

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_shared_cells_protocol.md'
CAPS = {'stiff': .62, 'compliant': 1.08}
CELL_SHARE = (np.eye(3) + np.roll(np.eye(3), -1, axis=0)) / 2
ADHESION = 2*GAMMA-1.2
FIXED_BOUNDARY_ENERGY = 1.2*3*5.1*2.4 + 3*(np.sqrt(3)*5.1**2/2 + np.sqrt(3)*5.1*2.4)


def read_geometry(radius, v, cap_radius):
    d = depth(radius, v)
    cap_volume0 = np.pi*(.2*cap_radius)*(3*cap_radius**2+(.2*cap_radius)**2)/6
    cap_volume = cap_volume0+CELL_SHARE@(v-BASE_VOLUME)
    h = depth(cap_radius, 2*cap_volume)
    outer_p = 4*h/(cap_radius**2+h**2)
    wet_pressure = 4*GAMMA*d/(radius**2+d**2)
    pressure = wet_pressure+CELL_SHARE.T@outer_p
    grad = 2*np.pi*radius*(ADHESION-wet_pressure*d)
    energy = FIXED_BOUNDARY_ENERGY+np.pi*np.sum(ADHESION*radius**2+2*GAMMA*d**2+h**2)
    return d, h, pressure, grad, energy


def hub_flux(g, p, concentration):
    if not np.any(g):
        return np.zeros_like(p), np.zeros_like(p), None
    junction = np.dot(g,p)/np.sum(g)
    # Positive q leaves a pocket. Remove roundoff from sums before mixing.
    q = g*(p-junction)
    i = np.argmax(g)
    q[i] -= q.sum()
    source = np.maximum(q,0.)
    incoming = source.sum()
    mixed = np.dot(source,concentration)/incoming if incoming>0 else 0.
    solute = q*np.where(q>0,concentration,mixed)
    solute[i] -= solute.sum()
    return q,solute,junction


def linear_analysis(cap_radius):
    b = .55
    h = .2*cap_radius
    d = depth(b,BASE_VOLUME)
    p = 4*GAMMA*d/(b*b+d*d)
    cap_stiffness = 8*(cap_radius**2-h**2)/(np.pi*(cap_radius**2+h**2)**3)
    local_fixed = 4*GAMMA*(b*b-d*d)/(np.pi*(b*b+d*d)**3)
    local_relaxed = -p/(3*BASE_VOLUME)
    nodes,weights = np.polynomial.legendre.leggauss(48)
    g = conductance(b,d,(nodes+1)/2,weights/2)
    return dict(exterior_slope=cap_stiffness/4, fixed_slope=cap_stiffness/4+local_fixed,
                relaxed_slope=cap_stiffness/4+local_relaxed, base_branch_conductance=g,
                relaxed_contrast_rate=-g*(cap_stiffness/4+local_relaxed))


def solve(cap_radius, sign, mode, cycle, clock):
    method, step, order, rtol, atol = CLOCKS[clock]
    nodes,weights = np.polynomial.legendre.leggauss(order)
    nodes,weights = (nodes+1)/2,weights/2
    start_vol = BASE_VOLUME*(1+np.roll(np.array([1.,0.,-1.]),cycle)*.01*sign)
    initial = np.r_[[.55]*3,start_vol,3*start_vol,np.zeros(8)]
    mobility = 0. if mode=='fixed' else 6.

    def evaluate(y):
        b,v,m = y[:9].reshape(3,3)
        d,h,p,grad,energy = read_geometry(b,v,cap_radius)
        g = np.array([conductance(r,z,nodes,weights) for r,z in zip(b,d)])
        if mode=='blocked':
            g.fill(0)
        q,solute,junction = hub_flux(g,p,m/v)
        return d,h,p,grad,energy,g,q,solute,junction

    def rhs(t,y):
        _,_,p,grad,_,_,q,solute,hub = evaluate(y)
        dissipate = np.dot(q,p-hub) if hub is not None else 0.
        return np.r_[-mobility*grad,-q,-solute,q,solute,mobility*np.dot(grad,grad),dissipate]

    def limits(t,y):
        b,v = y[:6].reshape(2,3)
        d,h,*_ = read_geometry(b,v,cap_radius)
        return min(np.min(1.15-b),np.min(b-.12),np.min(.2*b-d),
                   np.min(v-.02*BASE_VOLUME),np.min(.5*cap_radius-h))
    limits.terminal = True
    limits.direction = -1

    def port_event(index):
        return lambda t,y:y[index]-OUTLET
    events = [limits] + [port_event(index) for index in range(3)]
    sol=solve_ivp(rhs,(0,HORIZON),initial,method=method,rtol=rtol,atol=atol,max_step=step,
                  dense_output=True,events=events)
    if not sol.success:
        raise RuntimeError(sol.message)
    t=np.unique(np.r_[TIMES[TIMES<=sol.t[-1]],sol.t[-1],*sol.t_events])
    y=sol.sol(t).T
    d,h,p,_,energy,g,q,salt,_=zip(*(evaluate(row) for row in y))
    d,h,p,energy,g,q,salt=[np.array(a) for a in (d,h,p,energy,g,q,salt)]
    b,v,m=np.split(y[:,:9],3,axis=1)
    gap=np.array([[aperture(OUTLET,ri,di) if ri>OUTLET else 0. for ri,di in zip(radius,dep)]
                  for radius,dep in zip(b,d)])
    shares = v / v[0].sum()
    early = np.searchsorted(t,36.)
    longmask = (t%100==0)
    dominant = shares[longmask]>.8
    triples = dominant[:-2] & dominant[1:-1] & dominant[2:]
    hits = np.flatnonzero(triples.any(axis=1))
    gain = shares.max(axis=1)-shares[0].max()
    point = np.flatnonzero(gain>=.01)
    errors=dict(water=np.max(abs(v.sum(axis=1)-v[0].sum()))/v[0].sum(),
                solute=np.max(abs(m.sum(axis=1)-m[0].sum()))/m[0].sum(),
                water_local=np.max(abs(v-v[0]+y[:,9:12]))/BASE_VOLUME,
                solute_local=np.max(abs(m-m[0]+y[:,12:15]))/(3*BASE_VOLUME),
                energy=np.max(abs(energy-energy[0]+y[:,15:].sum(axis=1)))/energy[0])
    track=dict(time=t,radius=b,depth=d,exterior_height=h,volume=v,solute=m,pressure=p,
               aperture=gap,conductance=g,outward_flow=q,outward_solute=salt,outward_water_budget=y[:,9:12],
               outward_solute_budget=y[:,12:15],energy=energy,dissipation=y[:,15:],share=shares)
    outcome=dict(events=[a.tolist() for a in sol.t_events],time_end=t[-1],entry_share=shares[0],
                 share_36=shares[early],end_share=shares[-1],end_aperture=gap[-1],end_flux=q[-1],
                 volume_drift=np.max(abs(v-v[0]))/BASE_VOLUME,
                 gain_one_point_sample=t[point[0]] if len(point) else None,
                 dominance_from=t[longmask][hits[0]] if len(hits) else None, errors=errors)
    return track,outcome


def plot(root):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig=Figure(figsize=(9.2,4.8),layout='constrained')
    FigureCanvasAgg(fig)
    ax,gaps=fig.subplots(1,2)
    styles=(('stiff_mobile','#0072B2','Stiffer exterior, mobile rims'),
            ('compliant_mobile','#D55E00','Compliant exterior, mobile rims'),
            ('compliant_fixed','#009E73','Compliant exterior, fixed rims'))
    for key,color,label in styles:
        with np.load(root/f'{key}_+1_0/fine.npz') as path:
            ax.plot(path['time'],100*path['share'].max(axis=1),label=label,color=color)
            gaps.plot(path['time'],path['aperture'][:,2],label=label,color=color)
    ax.axhline(80,c='0.4',ls='--',lw=1,label='80% threshold')
    ax.set(xlabel='Model time',ylabel='Largest pocket (% of total water)')
    gaps.set(xlabel='Model time',ylabel='Gap at the initially smaller pocket')
    ax.legend(frameon=False,fontsize=8)
    for panel in (ax,gaps):
        panel.grid(axis='y',alpha=.25)
        panel.spines[['top','right']].set_visible(False)
    fig.savefig(root/'shared_cells.png',dpi=180)


def compare(a,b):
    shares = all(np.max(abs(a[k]-b[k]))<.001 for k in ('share_36','end_share'))
    events = all(len(x)==len(y) and np.allclose(x,y,rtol=0,atol=1.)
                 for x,y in zip(a['events'],b['events']))
    return shares and events and (a['dominance_from'] is None)==(b['dominance_from'] is None)


def run(root):
    from benchmarks.blastocyst_shared_cell_mesh import readback
    if (root/'protocol.md').read_bytes()!=PROTOCOL.read_bytes():
        raise ValueError('Protocol differs from frozen copy')
    if (root/'summary.json').exists():
        raise FileExistsError(root/'summary.json')
    panel, checks = {}, {}
    base = [(mode,sign,0) for mode in ('mobile','fixed') for sign in (1,-1)]
    base.extend([('blocked',1,0),('mobile',0,0)])
    for name,support in CAPS.items():
        cases = base + ([('mobile',1,1)] if name=='compliant' else [])
        for mode,sign,shift in cases:
            key=f'{name}_{mode}_{sign:+d}_{shift}'
            folder=root/key
            folder.mkdir(exist_ok=True)
            clocks = ['coarse','fine']
            if mode=='mobile' and sign==1 and shift==0:
                clocks.append('bdf')
            results={}
            for clock in clocks:
                track, stats = solve(support,sign,mode,shift,clock)
                tag=f'{key}_{clock}'
                residual=stats['errors']
                checks[tag+'_budget']=max(v for k,v in residual.items() if k!='energy')<1e-8
                checks[tag+'_energy']=residual['energy']<1e-7
                checks[tag+'_dissipation']=np.min(track['dissipation'])>=-1e-15
                if sign==0 or mode=='blocked':
                    checks[tag+'_invariance']=stats['volume_drift']<1e-9
                if clock=='fine':
                    stats['mesh']=readback(folder,track,support)
                    checks[tag+'_mesh']=all(max(row['48x32'][k] for k in ('cell_error','lens_error'))<.005
                                            for row in stats['mesh'].values())
                np.savez_compressed(folder/f'{clock}.npz',**track)
                results[clock]=stats
            for clock in clocks:
                if clock!='fine':
                    checks[f'{key}_{clock}_vs_fine']=compare(results[clock],results['fine'])
            panel[key]=results
            print(key, 't=36 shares', results['fine']['share_36'],
                  'final',results['fine']['end_share'],flush=True)
    with np.load(root/'compliant_mobile_+1_1/fine.npz') as rotated, np.load(root/'compliant_mobile_+1_0/fine.npz') as base_path:
        cyclic = np.max(abs(rotated['volume']-np.roll(base_path['volume'],1,axis=1)))/BASE_VOLUME
    checks['cyclic_equivariance']=cyclic<1e-7
    sources = [PROTOCOL,Path(__file__),Path(readback.__module__.replace('.','/')+'.py'),
               Path(depth.__module__.replace('.','/')+'.py'),Path(conductance.__module__.replace('.','/')+'.py')]
    summary = dict(cases=panel,analysis={k:linear_analysis(r) for k,r in CAPS.items()},
                   checks=checks,passed=all(checks.values()),cyclic_volume_error=cyclic,
                   hashes={str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    plot(root)
    write_json(root/'summary.json',summary)
    return summary


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    if not run(parser.parse_args().output)['passed']:
        raise SystemExit(1)
