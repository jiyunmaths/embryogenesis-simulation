"""Conservative flow coupled to moving spherical-cap walls in three doublets."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

from benchmarks.blastocyst_hydraulics import VSTAR
from benchmarks.blastocyst_pressurized_doublet import GAMMA, MOBILITY, properties, triangulate
from embryo.contact_dynamics import CapDoublet
from embryo.reporting import write_json
from embryo.vertex_doublet import signed_volume_gradient

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_coupled_pockets_protocol.md'
PORTS = ((.15, .30), (.30, .45))
BASE_RADIUS = .55
DEPTH_RATIO = np.sqrt((2 * GAMMA - 1.2) / (2 * GAMMA + 1.2))
BASE_VOLUME = np.pi * DEPTH_RATIO * (3 + DEPTH_RATIO**2) * BASE_RADIUS**3 / 3
HORIZON = 20_000.
TIMES = np.unique(np.r_[np.arange(37), np.arange(100, HORIZON+1, 100)])
ARMS = {
    'mobile': (True, True, False),
    'fixed': (False, True, False),
    'blocked': (True, False, False),
    'constricted_mobile': (True, True, True),
    'constricted_fixed': (False, True, True),
}
CLOCKS = {
    'coarse': ('Radau', 50., 24, 1e-8, 1e-11),
    'fine': ('Radau', 25., 48, 1e-10, 1e-13),
    'bdf': ('BDF', 25., 48, 1e-10, 1e-13),
}
INCIDENCE = np.array([[-1, 0], [1, -1], [0, 1]])


def depth(radius, volume):
    return 2*radius*np.sinh(np.arcsinh(3*volume/(2*np.pi*radius**3))/3)


def energy_geometry(walls, volumes):
    """Recover depth and the conjugate pressures at fixed outer and inner radii."""
    depths = depth(walls[1], volumes)
    values = [properties(a, b, d) for a,b,d in zip(*walls, depths)]
    pressures = np.array([row[4][2]/row[2][2] for row in values])
    radial_gradient = np.array([row[4][:2]-p*row[2][:2] for row,p in zip(values,pressures)]).T
    return depths, pressures, radial_gradient, np.array([row[3] for row in values])


def resistance(a, b, radius, d):
    # Substitution z=(radius-b)/(radius-r) keeps the outlet closure integral bounded.
    gap = radius-b
    left = gap/(radius-a)
    sphere = (radius**2+d**2)/(2*d)

    def integrand(z):
        r = radius-gap/z
        denominator = (np.sqrt(sphere**2-r*r)+sphere-d)/(2*(radius+r))
        return z*denominator**3/r

    return left, np.pi*gap**2/6, integrand


def conductances(radius, d, rule):
    result = np.zeros(2)
    if d <= 0:
        return result
    nodes, weights = rule
    for k,(a,b) in enumerate(PORTS):
        if radius>b:
            left, coefficient, integrand = resistance(a,b,radius,d)
            result[k] = coefficient/((1-left)*(weights@integrand(left+(1-left)*nodes)))
    return result


def apertures(radius, d):
    sphere = (radius**2+d**2)/(2*d)
    outer = np.array([b for _,b in PORTS])
    denominator = np.sqrt(np.maximum(sphere**2-outer**2, 0.))+sphere-d
    return 2*np.maximum(radius-outer,0)*(radius+outer)/denominator


def simulate(arm, sign, clock):
    movable, exchange, constricted = ARMS[arm]
    method, max_step, order, rtol, atol = CLOCKS[clock]
    nodes, weights = np.polynomial.legendre.leggauss(order)
    rule = ((nodes+1)/2, weights/2)
    start_v = BASE_VOLUME*(1+np.array([1,0,-1])*.01*sign)
    start_a = CapDoublet(volume=VSTAR+BASE_VOLUME/2).equilibrium()['a']
    start_b = np.array([BASE_RADIUS,.40 if constricted else BASE_RADIUS,BASE_RADIUS])
    initial = np.r_[[start_a]*3,start_b,start_v,3*start_v,np.zeros(6)]
    mobility = MOBILITY[:2,None]*movable

    def unpack(y):
        walls = y[:6].reshape(2,3)
        d,p,force,energy = energy_geometry(walls, y[6:9])
        conductance = conductances(walls[1,1],d[1],rule)*exchange
        return d,p,force,energy,conductance

    def rhs(t,y):
        _,p,gradient,_,g = unpack(y)
        dp = -np.diff(p)
        flow = g*dp
        speed = -mobility*gradient
        concentration = y[9:12]/y[6:9]
        solute = flow*np.where(flow>=0,concentration[:-1],concentration[1:])
        return np.r_[speed.ravel(),INCIDENCE@flow,INCIDENCE@solute,
                     flow,solute,-np.sum(gradient*speed),dp@flow]

    def limits(t,y):
        return min(np.min(.98*y[:3]-y[3:6]), np.min(.8*y[3:6]-depth(y[3:6],y[6:9])),
                   np.min(y[6:9]-.02*BASE_VOLUME))
    limits.terminal = True
    limits.direction = -1

    def inner(t,y):
        return y[4]-.30

    def outer(t,y):
        return y[4]-.45

    solution = solve_ivp(rhs,(0,HORIZON),initial,method=method,max_step=max_step,
                         rtol=rtol,atol=atol,events=[limits,inner,outer],dense_output=True)
    if not solution.success:
        raise RuntimeError(solution.message)
    stop = solution.t[-1]
    events = {name:times for name,times in zip(('geometry_limit','inner_port','outer_port'),solution.t_events)}
    samples = np.unique(np.r_[TIMES[TIMES<=stop],stop,*solution.t_events])
    states = solution.sol(samples).T
    d,p,_,energy,g = [np.array(v) for v in zip(*(unpack(z) for z in states))]
    cut = g*(-np.diff(p,axis=1))
    gaps = np.array([apertures(b,h) for b,h in zip(states[:,4],d[:,1])])
    v = states[:,6:9]
    amounts = states[:,9:12]
    shares = v/start_v.sum()
    longs = (samples%100==0)
    over = shares[longs]>.8
    qualifies = over[:-2] & over[1:-1] & over[2:]
    when = samples[longs][np.flatnonzero(qualifies.any(axis=1))[0]] if qualifies.any() else None
    early = int(np.searchsorted(samples,36.))
    if early>=len(samples):
        raise RuntimeError('Geometry ended before registered primary window')
    pressure_residual = 0.
    for i in sorted(set([0,early,len(samples)-1])):
        for j,(ri,ro) in enumerate(PORTS):
            if g[i,j]>0:
                lo,factor,f = resistance(ri,ro,states[i,4],d[i,1])
                reference = factor/quad(f,lo,1.,epsabs=1e-20,epsrel=1e-9)[0]
                pressure_residual = max(pressure_residual,abs(g[i,j]/reference-1))
    trajectory = dict(time=samples,wall_radii=states[:,:6].reshape(-1,2,3),depth=d,pressure=p,
                      volume=v,solute=amounts,aperture=gaps,conductance=g,flux=cut,share=shares,
                      cumulative_water=states[:,12:14],cumulative_solute=states[:,14:16],
                      energy=energy,dissipation=states[:,16:18])
    delta = v-v[0]
    error = dict(water=np.max(abs(v.sum(axis=1)/start_v.sum()-1)),
                 solute=np.max(abs(amounts.sum(axis=1)/amounts[0].sum()-1)),
                 volume_local=np.max(abs(delta-states[:,12:14]@INCIDENCE.T))/BASE_VOLUME,
                 solute_local=np.max(abs(amounts-amounts[0]-states[:,14:16]@INCIDENCE.T))/(3*BASE_VOLUME),
                 energy=np.max(abs((energy-energy[0]).sum(axis=1)+states[:,16:18].sum(axis=1)))/energy[0].sum(),
                 quadrature=pressure_residual)
    report = dict(time_end=stop,events=events,error=error,dominant_from=when,initial_water=v[0],
                  initial_flux=cut[0],initial_pressure=p[0],water_36=v[early],share_36=shares[early],
                  end_volume=v[-1],end_share=shares[-1],max_share=shares.max(),
                  end_aperture=gaps[-1],end_pressure=p[-1],end_flux=cut[-1],
                  end_conductance=g[-1],end_cumulative_water=states[-1,12:14],
                  wall_dissipation=states[-1,16],flow_dissipation=states[-1,17],
                  min_volume=v.min(),start_largest_share=shares[0].max(),end_max_share=shares[-1].max())
    return trajectory,report


def save_surfaces(folder, trajectory):
    maximum_relative_error = 0.
    time = trajectory['time']
    for anchor,i in [('entry',0),('t36',np.searchsorted(time,36.)),('end',-1)]:
        fine = {}
        for resolution in ((24,64),(48,128)):
            for k,x in enumerate((-3.,0.,3.)):
                a,b = trajectory['wall_radii'][i,:,k]
                vertices,faces = triangulate([a,b,trajectory['depth'][i,k]],*resolution)
                volume,_ = signed_volume_gradient(vertices,faces)
                if resolution[0]==48:
                    maximum_relative_error = max(maximum_relative_error,abs(volume/VSTAR-1))
                    fine[f'upper_{k}'] = vertices + [x,0,0]
                    fine[f'lower_{k}'] = vertices*np.array([1,1,-1]) + [x,0,0]
                    fine[f'faces_{k}'] = faces
        np.savez_compressed(folder/f'mesh_{anchor}.npz',time=time[i],**fine)
    return maximum_relative_error


def linear_references():
    base_a = CapDoublet(volume=VSTAR+BASE_VOLUME/2).equilibrium()['a']
    def pressure(volume, relaxed):
        b = BASE_RADIUS
        a = base_a
        if relaxed:
            b *= np.cbrt(volume/BASE_VOLUME)
            a = CapDoublet(volume=VSTAR+volume/2).equilibrium()['a']
        d = depth(b,volume)
        row = properties(a,b,d)
        return row[4][2]/row[2][2]
    dv = BASE_VOLUME*1e-5
    volume_slope = {k:(pressure(BASE_VOLUME+dv,relaxed)-pressure(BASE_VOLUME-dv,relaxed))/(2*dv)
                    for k,relaxed in [('fixed',False),('relaxed',True)]}
    return volume_slope


def compare(a,b):
    return dict(
        shares=np.max(abs(a['end_share']-b['end_share']))<.001 and
               abs(a['max_share']-b['max_share'])<.001 and
               np.max(abs(a['share_36']-b['share_36']))<.001,
        events=all(len(a['events'][name])==len(b['events'][name]) and
                   np.allclose(a['events'][name],b['events'][name],atol=.1,rtol=0)
                   for name in a['events']),
        dominance=(a['dominant_from'] is None)==(b['dominant_from'] is None),
    )


def draw_summary(output):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    fig=Figure(figsize=(10,6.3),layout='constrained')
    FigureCanvasAgg(fig)
    ax,ap,short,transfer=fig.subplots(2,2).flat
    styles=(('mobile','Mobile rims','#D55E00'),('fixed','Fixed rims','#0072B2'),
            ('constricted_mobile','Constricted, mobile','#009E73'),
            ('constricted_fixed','Constricted, fixed','#7B3294'))
    for arm,name,color in styles:
        with np.load(output/f'{arm}_+1'/'fine.npz') as p:
            t=p['time']
            ax.plot(t,100*p['share'][:,0],label=name,color=color)
            ap.plot(t,p['aperture'][:,1],color=color)
            short.plot(t[t<=36],p['wall_radii'][t<=36,1,1],color=color)
            transfer.plot(t,100*p['cumulative_water'][:,1]/p['volume'][0].sum(),color=color)
    ax.set(ylabel='Left-pocket share (%)',xlabel='Model time')
    ap.set(ylabel='Minimum gap to right port',xlabel='Model time')
    short.set(ylabel='Middle lens radius',xlabel='Model time, first 36 units')
    short.axhline(.45,color='.35',ls=':',linewidth=1)
    transfer.set(ylabel='Net transfer to right pocket (% of water)',xlabel='Model time')
    ax.legend(frameon=False)
    for panel in (ax,ap,short,transfer):
        panel.grid(axis='y',alpha=.2)
        panel.spines[['right','top']].set_visible(False)
    fig.savefig(output/'coupled_pockets.png',dpi=180)


def run(output):
    if (output/'summary.json').exists():
        raise FileExistsError(output/'summary.json')
    if (output/'protocol.md').read_bytes()!=PROTOCOL.read_bytes():
        raise ValueError('Protocol differs from its frozen copy')
    cases,checks = {},{}
    for arm in ARMS:
        signs=(1,-1,0) if arm=='mobile' else (1,-1)
        for sign in signs:
            name=f'{arm}_{sign:+d}'
            folder=output/name
            folder.mkdir(exist_ok=True)
            methods=['coarse','fine']
            if sign==1 and arm in ('mobile','constricted_mobile'):
                methods.append('bdf')
            outcomes = {}
            for clock in methods:
                path,row=simulate(arm,sign,clock)
                ref = f'{name}_{clock}'
                errs=row['error']
                checks[ref+'_conservation']=max(errs[k] for k in ('water','solute','volume_local','solute_local'))<1e-8
                checks[ref+'_energy']=errs['energy']<1e-7
                checks[ref+'_quadrature']=errs['quadrature']<.005
                checks[ref+'_positive']=row['min_volume']>0 and row['wall_dissipation']>=-1e-15 and row['flow_dissipation']>=-1e-15
                if arm=='blocked':
                    checks[ref+'_blocked']=(path['flux']==0).all() and np.array_equal(path['volume'],np.tile(path['volume'][0],(len(path['time']),1)))
                if sign==0:
                    checks[ref+'_symmetric']=np.max(abs(path['volume']-path['volume'][0]))<1e-10
                if clock=='fine':
                    row['mesh_relative_error']=save_surfaces(folder,path)
                    checks[ref+'_mesh']=row['mesh_relative_error']<.005
                np.savez_compressed(folder/f'{clock}.npz',**path)
                outcomes[clock]=row
            for clock in methods:
                if clock!='fine':
                    for key,val in compare(outcomes[clock],outcomes['fine']).items():
                        checks[f'{name}_{clock}_vs_fine_{key}']=val
            cases[name]=outcomes
            final=outcomes['fine']
            print(name,'end',final['time_end'],'share at 36',final['share_36'],
                  'final',final['end_share'],'events',final['events'],flush=True)
    draw_summary(output)
    sources=[PROTOCOL,Path(__file__),Path(__file__).with_name('blastocyst_pressurized_doublet.py'),
             Path(CapDoublet.__module__.replace('.','/')+'.py'),
             Path(signed_volume_gradient.__module__.replace('.','/')+'.py')]
    result=dict(cases=cases,checks=checks,passed=all(checks.values()),
                volume_pressure_derivatives=linear_references(),reference_lens_volume=BASE_VOLUME,
                source_hashes={str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources})
    write_json(output/'summary.json',result)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    if not run(parser.parse_args().output)['passed']:
        raise SystemExit(1)
