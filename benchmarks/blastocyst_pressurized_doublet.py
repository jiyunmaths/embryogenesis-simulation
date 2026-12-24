"""Pressure-driven opening and recovery in a volume-constrained cap doublet."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from benchmarks.blastocyst_hydraulics import VSTAR
from benchmarks.blastocyst_residual_channel import pressure, sealed_prediction
from embryo.contact_dynamics import CapDoublet
from embryo.reporting import write_json
from embryo.vertex_doublet import signed_volume_gradient

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_pressurized_doublet_protocol.md'
ARMS = {'sham': (0., 10.), 'low': (4., 10.), 'short': (12., 3.),
        'long': (12., 10.), 'held': (12., 36.)}
TIMES = np.linspace(0, 36, 3601)
GAMMA = .6025
SEED = .20
INLET, OUTLET = .15, .45
MOBILITY = np.array([.05, 6., .1])


def properties(a, b, d):
    lens = math.pi*d*(3*b*b+d*d)/3
    cap_volume = VSTAR+lens/2
    cap = CapDoublet(volume=cap_volume).geometry(a)
    h = cap['h']
    lens_gradient = np.array([0., 2*math.pi*b*d, math.pi*(b*b+d*d)])
    potential = cap['energy']+math.pi*((2*GAMMA-1.2)*b*b+2*GAMMA*d*d)
    surface_gradient = (np.array([cap['dE_da'], 2*math.pi*(2*GAMMA-1.2)*b, 4*math.pi*GAMMA*d])
                        + 2/cap['R']*lens_gradient)
    return cap, lens, lens_gradient, potential, surface_gradient


def aperture(r, b, d):
    radius = (b*b+d*d)/(2*d)
    return 2*(b-r)*(b+r)/(np.sqrt(radius*radius-r*r)+radius-d)


def conductance(b, d, nodes, weights):
    if b <= OUTLET or d <= 0:
        return 0.
    lo, rescaled_resistance = resistance_integrand(b,d)
    conductivity = np.pi*(b-OUTLET)**2 / (6*(1-lo)*(weights@rescaled_resistance(lo+(1-lo)*nodes)))
    return float(conductivity)


def resistance_integrand(b,d):
    # z=(b-OUTLET)/(b-r). Cancel the cubic gap singularity before quadrature.
    delta = b-OUTLET
    lo = delta/(b-INLET)
    radius = (b*b+d*d)/(2*d)
    def resistance(z):
        r = b-delta/z
        shape = (np.sqrt(radius**2-r**2)+radius-d)/(2*(b+r))
        return z*shape**3/r
    return lo, resistance


def simulate(peak, hold, max_step, order, rtol, atol):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    nodes, weights = (nodes+1)/2, weights/2
    initial = np.array([CapDoublet().equilibrium()['a'], SEED, 0., 0., 0., 0.])
    times = [0., 2., hold]
    loads = [0., peak, peak]
    if hold < 36.:
        times.extend([hold+1., 36.])
        loads.extend([0.,0.])
    paths = []
    base = initial
    for left,right,p0,p1 in zip(times,times[1:],loads,loads[1:]):
        def rhs(t,state):
            a,b,d = state[:3]
            b,d = max(b,SEED),max(d,0.)
            drive = p0+(p1-p0)*(t-left)/(right-left)
            _, lens, lens_gradient, _, gradient = properties(a,b,d)
            load = drive-240*lens
            speed = -MOBILITY*(gradient-load*lens_gradient)
            if state[1]<=SEED:
                speed[1] = max(speed[1],0.)
            if state[2]<=0.:
                speed[2] = max(speed[2],0.)
            return np.r_[speed,load*(lens_gradient@speed), np.sum(speed**2/MOBILITY),
                         conductance(b,d,nodes,weights)]
        path=solve_ivp(rhs,(left,right),base,method='DOP853',dense_output=True,
                       max_step=max_step,rtol=rtol,atol=atol)
        if not path.success:
            raise RuntimeError(path.message)
        paths.append(path)
        base = path.y[:,-1]

    def read(t):
        j = min(np.searchsorted(times[1:],t,side='right'),len(paths)-1)
        return paths[j].sol(t)
    track = np.array([read(t) for t in TIMES])
    if np.min(track[:,1])<SEED-5e-9 or np.min(track[:,2])< -5e-9:
        raise ValueError('Contact constraint exceeded numerical tolerance')
    track[:,1] = np.maximum(track[:,1],SEED)
    track[:,2] = np.maximum(track[:,2],0.)
    a,b,d = track[:,:3].T
    if np.any(a<=b) or np.any(b<=d):
        raise ValueError('Lens exceeds the selected spherical-cap family')
    gap = np.zeros(len(TIMES))
    inner_gap = np.zeros_like(gap)
    slope = np.zeros_like(gap)
    connected = (b>OUTLET) & (d>0)
    gap[connected] = aperture(OUTLET,b[connected],d[connected])
    inner_gap[connected] = aperture(INLET,b[connected],d[connected])
    radius = (b[connected]**2+d[connected]**2)/(2*d[connected])
    slope[connected] = OUTLET/np.sqrt(radius**2-OUTLET**2)
    cap,lens,_,energy,_ = zip(*(properties(*row[:3]) for row in track))
    lens,energy = np.asarray(lens),np.asarray(energy)
    volume_error = np.max(abs(np.array([c['computed_volume'] for c in cap])-lens/2-VSTAR))/VSTAR
    work = track[:,3]
    diss = track[:,4]
    exposure = track[:,5]
    transitions = []
    for i in np.flatnonzero(connected[1:] != connected[:-1]):
        # The threshold occurs at outlet crossing or at a return to zero depth.
        event = lambda t:min(read(t)[1]-OUTLET,read(t)[2])
        t = brentq(event,TIMES[i],TIMES[i+1],xtol=1e-12)
        transitions.append(dict(time=t,opened=connected[i+1]))
    windows = [(v['time'],transitions[i+1]['time'] if i+1<len(transitions) else TIMES[-1])
               for i,v in enumerate(transitions) if v['opened']]
    release = hold+1 if hold<36 else None
    release_tail = None if release is None else sum(max(0.,end-max(begin,release)) for begin,end in windows)
    peak_index = int(gap.argmax() if connected.any() else lens.argmax())
    adapt_error = 0.
    for i in sorted(set([peak_index,*np.flatnonzero(connected & ~np.r_[False,connected[:-1]])])):
        if connected[i]:
            lo,f = resistance_integrand(b[i],d[i])
            exact = np.pi*(b[i]-OUTLET)**2/(6*quad(f,lo,1.,epsabs=1e-28,epsrel=1e-10)[0])
            adapt_error=max(adapt_error,abs(conductance(b[i],d[i],nodes,weights)/exact-1))
    mid = np.array([conductance(bi,di,nodes,weights) for bi,di in zip(b,d)])
    stats=dict(windows=windows,transitions=transitions,connected_time=sum(e-s for s,e in windows),
               connected_after_full_release=release_tail,
               peak_time=TIMES[peak_index],peak_gap=gap.max(),maximum_depth=d.max(),
               maximum_a=a.max(),minimum_a=a.min(),maximum_b=b.max(),
               final_shape=track[-1,:3],peak_lens_volume=lens.max(),final_lens_volume=lens[-1],
               maximum_aperture_to_length=inner_gap.max()/(OUTLET-INLET), maximum_wall_slope=slope.max(),
               energy_error=np.max(abs(energy-energy[0]-work+diss))/energy[0], volume_error=volume_error,
               conductance_error=adapt_error,peak_conductance=mid.max(),exposure=exposure[-1],
               exposure_at_release=None if release is None else read(release)[5],
               final_pressure_work=work[-1],final_dissipation=diss[-1],
               final_energy_change=energy[-1]-energy[0])
    return dict(time=TIMES,shape=track[:,:3],energy=energy,work=work,dissipation=diss,lens_volume=lens,
                exposure=exposure,aperture=gap,conductance=mid,drive=np.interp(TIMES,times,loads)),stats


def triangulate(shape, rings, azimuth):
    a,b,d=shape
    cap,lens,*_=properties(a,b,d)
    data=CapDoublet(volume=VSTAR+lens/2).closed_meshes(a,rings,azimuth)
    cell=data['cells'][0]
    # Retain the exterior of the existing mesh, insert bonded annulus and indentation.
    blocks=[cell['vertices'][:-1]]
    facets=[cell['faces'][:-azimuth]]
    rim=data['rim_indices']
    angle=2*np.pi*np.arange(azimuth)/azimuth
    radial=np.column_stack((np.cos(angle),np.sin(angle)))
    size=len(blocks[0])
    for rr in np.linspace(b,0,rings+1)[:-1]:
        height=aperture(rr,b,d)/2 if d>0 else 0.
        blocks.append(np.column_stack((rr*radial,np.full(azimuth,height))))
        inner=np.arange(size,size+azimuth)
        outer_next=np.roll(rim,-1)
        inner_next=np.roll(inner,-1)
        facets.extend([np.column_stack((rim,inner,inner_next)),
                       np.column_stack((rim,inner_next,outer_next))])
        rim=inner
        size+=azimuth
    blocks.append(np.array([[0.,0.,d]]))
    facets.append(np.column_stack((rim,np.full(azimuth,size),np.roll(rim,-1))))
    vertices=np.concatenate(blocks)
    faces=np.concatenate(facets)
    return vertices,faces


def fluid_replay(saved, path, info):
    initial=np.asarray(saved['volume'])
    other=saved['other_volume']
    req=sealed_prediction(initial,other,1.)
    exposure=path['exposure']
    end=exposure[-1]
    total=initial.sum()
    if end>0:
        def rhs(s,reservoir):
            return [pressure(total-reservoir[0])-pressure(reservoir[0])]
        sol=solve_ivp(rhs,(0,end),[initial[1]],method='DOP853',dense_output=True,rtol=1e-12,atol=1e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        right=sol.sol(exposure)[0]
        release=info['exposure_at_release']
        post=None if release is None else right[-1]-sol.sol(release)[0]
    else:
        right=np.full(len(exposure),initial[1])
        post=None if info['exposure_at_release'] is None else 0.
    left=total-right
    share=np.maximum(left,right)/(total+other)
    return dict(signed_water_to_right=right[-1]-initial[1],signed_water_after_release=post,
                water_error=np.max(abs(left+right-total))/total,
                share_change=share[-1]-share[0],required_exposure=req,exposure_fraction=end/req,
                reached_80=bool(np.any(share>=.8)),
                end_volumes=[left[-1],right[-1]])


def save_meshes(folder, path, stats):
    error = 0.
    records = {}
    for name,index in [('entry',0),('peak',int(round(stats['peak_time']*100))),('final',-1)]:
        records[name] = {}
        for rings,azimuth in [(24,64),(48,128)]:
            vertices,faces = triangulate(path['shape'][index],rings,azimuth)
            volume,_ = signed_volume_gradient(vertices,faces)
            tri = vertices[faces]
            tetra_volume = np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2]))/6
            centroid = (tetra_volume @ tri.sum(axis=1))/(4*volume)
            label = f'{rings}x{azimuth}'
            records[name][label] = dict(volume=volume,centroid=centroid,time=path['time'][index])
            if rings==48:
                error=max(error,abs(volume/VSTAR-1))
                np.savez_compressed(folder/f'{name}.npz', vertices_upper=vertices,
                                    vertices_lower=vertices*np.array([1,1,-1]), faces_upper=faces,
                                    faces_lower=faces[:,::-1])
    return records,error


def draw_results(output, results):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig=Figure(figsize=(10,6.1),layout='constrained')
    FigureCanvasAgg(fig)
    axes=fig.subplots(2,2)
    colors={'sham':'#666666','low':'#0072B2','short':'#009E73','long':'#D55E00','held':'#7B3294'}
    for arm in ARMS:
        with np.load(output/arm/'fine.npz') as z:
            time=z['time']
            axes[0,0].plot(time,z['drive'],label=arm,color=colors[arm])
            axes[0,1].plot(time,z['shape'][:,1],color=colors[arm])
            axes[1,0].plot(time,z['aperture'],color=colors[arm])
            axes[1,1].plot(time,z['exposure']*1e3,color=colors[arm])
    axes[0,0].set_ylabel('Applied pressure drive')
    axes[0,0].legend(frameon=False,ncol=2)
    axes[0,1].set_ylabel('Delamination radius')
    axes[0,1].axhline(OUTLET,color='black',ls=':',alpha=.5)
    axes[1,0].set_ylabel('Minimum gap along path')
    axes[1,1].set_ylabel('Integrated conductance (×10⁻³)')
    for ax in axes[1]:
        ax.set_xlabel('Model time')
    for ax in axes.flat:
        ax.grid(axis='y',alpha=.2)
        ax.spines[['top','right']].set_visible(False)
    fig.savefig(output/'loading_and_release.png',dpi=180)


def run(output, previous):
    if (output/'summary.json').exists():
        raise FileExistsError(output/'summary.json')
    if (output/'protocol.md').read_bytes()!=PROTOCOL.read_bytes():
        raise ValueError('Protocol differs from frozen copy')
    previous_data=json.loads(previous.read_text())
    if not previous_data['passed']:
        raise ValueError('The starting survivor states require a qualified source')
    results, checks = {}, {}
    for arm,(peak,hold) in ARMS.items():
        folder=output/arm
        folder.mkdir(exist_ok=True)
        cases={}
        for clock,step,order,rtol,atol in [('coarse',.1,24,1e-9,1e-11),('fine',.025,48,1e-11,1e-13)]:
            path,stats=simulate(peak,hold,step,order,rtol,atol)
            checks[f'{arm}_{clock}_energy']=stats['energy_error']<1e-7
            checks[f'{arm}_{clock}_volume']=stats['volume_error']<1e-10
            checks[f'{arm}_{clock}_quadrature']=stats['conductance_error']<.005
            no_passage = not len(stats['windows'])
            if no_passage:
                checks[f'{arm}_{clock}_blocked']=np.all(path['conductance']==0) and np.all(path['exposure']==0)
            if arm=='sham':
                checks[f'{arm}_{clock}_dry_balance']=np.max(abs(path['shape']-path['shape'][0]))<1e-10
            np.savez_compressed(folder/f'{clock}.npz',**path)
            cases[clock]=stats
            if clock=='fine':
                mesh,mesh_error=save_meshes(folder,path,stats)
                cases['mesh']=mesh
                checks[f'{arm}_triangulated_volume']=mesh_error<.005
                cases['survivors']={k:fluid_replay(states,path,stats) for k,states in previous_data['states'].items()}
                checks[f'{arm}_paired_water']=max(row['water_error'] for row in cases['survivors'].values())<1e-12
        a,b=(cases[clock] for clock in ('coarse','fine'))
        for key in ('peak_gap','exposure'):
            checks[f'{arm}_refined_{key}']=abs(a[key]-b[key])<=max(1e-15,.005*abs(b[key]))
        checks[f'{arm}_refined_crossings']=(len(a['transitions'])==len(b['transitions']) and
            all(abs(first['time']-second['time'])<.01 and first['opened']==second['opened']
                for first,second in zip(a['transitions'],b['transitions'])))
        results[arm]=cases
        print(arm,'peak gap',b['peak_gap'],'windows',b['windows'],'exposure',b['exposure'],flush=True)
    draw_results(output,results)
    sources=[PROTOCOL,Path(__file__),Path(__file__).with_name('blastocyst_residual_channel.py'),
             Path(__file__).with_name('blastocyst_hydraulics.py'),Path(CapDoublet.__module__.replace('.','/')+'.py'),
             Path(signed_volume_gradient.__module__.replace('.','/')+'.py'),previous]
    result=dict(cases=results,checks=checks,passed=all(checks.values()),
                source_hashes={str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    write_json(output/'summary.json',result)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('previous_summary',type=Path)
    args=parser.parse_args()
    if not run(args.output,args.previous_summary)['passed']:
        raise SystemExit(1)
