"""Pressure-driven exchange, bath loss and pinch-off on fixed contact graphs."""
import argparse
from dataclasses import dataclass
import hashlib
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from benchmarks.blastocyst_hydraulics import VSTAR, half_time_reference
from embryo.reporting import write_json

PROTOCOL = Path(__file__).resolve().parents[1]/'docs/blastocyst_contact_network_protocol.md'
CLOCKS = {'coarse': (1/32, 1e-8, 1e-10), 'fine': (1/64, 1e-10, 1e-12)}
ARMS = {'sealed': (True, False), 'leaky': (True, True),
        'blocked': (False, False), 'leak_only': (False, True)}
TIMES = np.arange(121)/10


@dataclass
class Network:
    names: list
    positions: np.ndarray
    edges: np.ndarray
    perturbation: np.ndarray
    vent: int

    def __post_init__(self):
        n = len(self.names)
        edges = np.asarray(self.edges, dtype=int)
        if edges.ndim != 2 or edges.shape[1] != 2 or not (0 <= self.vent < n):
            raise ValueError('Invalid network')
        if len(set(map(tuple, np.sort(edges, axis=1)))) != len(edges) or np.any(edges[:,0]==edges[:,1]):
            raise ValueError('Repeated channel or self channel')
        self.left, self.right = edges.T
        self.incidence = np.zeros((n, len(edges)))
        self.incidence[self.left, np.arange(len(edges))] = -1
        self.incidence[self.right, np.arange(len(edges))] = 1
        self.vent_vector = np.eye(n)[self.vent]


def tetrahedron():
    vertices = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])
    pairs = list(combinations(range(4),2))
    positions = np.array([vertices[[i,j]].mean(axis=0) for i,j in pairs])
    edges = [(i,j) for i,j in combinations(range(6),2) if set(pairs[i]) & set(pairs[j])]
    return Network(pairs, positions, edges, np.array([1,.6,.25,-.25,-.6,-1]),0)


def solve(network, arm, sign, clock, floor_fraction):
    n, m = network.incidence.shape
    connected, vented = ARMS[arm]
    max_step, rtol, atol = CLOCKS[clock]
    radius = 1+.005*sign*network.perturbation
    initial = n*VSTAR*radius**3/sum(radius**3)
    floor = VSTAR*floor_fraction
    y = np.r_[initial, 3*initial, np.zeros(2*m+2)]
    recorded = np.full((len(TIMES),len(y)), np.nan)
    sample_active = np.zeros((len(TIMES),n),dtype=bool)
    active = np.ones(n,dtype=bool)
    events = []
    # Independent Gauss quadrature is compared against physical states, including at events.
    points, weights = np.polynomial.legendre.leggauss(4)
    integrated = np.zeros(2*m+2)
    audit_error = 0.
    budget_error = 0.
    start = 0.
    while start < TIMES[-1]:
        allowed = connected & active[network.left] & active[network.right]
        vent_open = vented and active[network.vent]

        def flux(states):
            # states is (variables, samples). Extension below the stop surface
            # keeps trial stages finite during root-finding. Physical V is never reset.
            vol = np.maximum(states[:n],floor*.5)
            conc = states[n:2*n]/vol
            radii = np.cbrt(vol/VSTAR)
            pressure = 2/radii
            q = np.pi * allowed[:,None]*(pressure[network.left]-pressure[network.right])
            j = q*np.where(q>=0,conc[network.left],conc[network.right])
            leak = (.02*4*np.pi*radii[network.vent]**2*pressure[network.vent] if vent_open
                    else np.zeros_like(vol[0]))
            return np.vstack((q,j,leak,leak*conc[network.vent]))

        def physical(flow):
            return np.vstack((network.incidence @ flow[:m] - network.vent_vector[:,None]*flow[-2],
                              network.incidence @ flow[m:2*m] - network.vent_vector[:,None]*flow[-1]))

        mobile = active & ((np.abs(network.incidence) @ allowed.astype(int) > 0)
                           | (network.vent_vector.astype(bool) & vent_open))
        if not mobile.any():
            remaining = TIMES >= start
            recorded[remaining] = y
            sample_active[remaining] = active
            break

        def derivative(t, state):
            flow = flux(state[:,None])
            return np.vstack((physical(flow),flow))[:,0]

        def closing(t, state):
            return np.min(state[:n][mobile])-floor
        closing.terminal = True
        closing.direction = -1
        sol = solve_ivp(derivative,(start,TIMES[-1]),y,method='DOP853',rtol=rtol,atol=atol,
                        max_step=max_step,events=closing,dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        stop = sol.t[-1]
        if stop <= start:
            raise RuntimeError('Pinch-off failed to advance')
        select = (TIMES>=start) & (TIMES<=stop)
        if select.any():
            recorded[select] = sol.sol(TIMES[select]).T
            sample_active[select] = active

        half = np.diff(sol.t)/2
        quad_t = (sol.t[:-1]+half)[:,None]+half[:,None]*points
        rates = flux(sol.sol(quad_t.ravel())).reshape(2*m+2,len(half),-1)
        cumulative = integrated[:,None]+np.cumsum((rates @ weights)*half,axis=1)
        audit_error = max(audit_error, np.max(abs(cumulative-sol.y[2*n:,1:]))/VSTAR)
        change = sol.y[:2*n,1:]-np.r_[initial,3*initial][:,None]
        budget_error = max(budget_error, np.max(abs(physical(cumulative)-change)/np.r_[initial,3*initial][:,None]))
        integrated = cumulative[:,-1]
        y = sol.y[:,-1].copy()
        if len(sol.t_events[0]):
            closed = np.flatnonzero(mobile & (y[:n]<=floor+1e-10*VSTAR))
            if not len(closed):
                raise RuntimeError('Unidentified closing site')
            active[closed] = False
            events.append(dict(time=stop, sites=closed, volume=y[:n].copy(), solute=y[n:2*n].copy()))
        start = stop
    if not np.isfinite(recorded).all():
        raise RuntimeError('Missing samples')
    v, solute = recorded[:,:n], recorded[:,n:2*n]
    channel, bath = recorded[:,2*n:2*n+m], recorded[:,-2]
    internal = channel @ network.incidence.T
    total = v.sum(axis=1)
    largest = v[-1].max()
    winners = np.flatnonzero(np.isclose(v[-1],largest,atol=1e-9,rtol=1e-9))
    share = v/total[:,None]
    qualified = (share >= .8) & (total[:,None] >= initial.sum()/2)
    runs = qualified[:-2] & qualified[1:-1] & qualified[2:]
    hits = np.argwhere(runs)
    global_residual = np.maximum(abs(total-initial.sum()+bath)/initial.sum(),
                                 abs(solute.sum(axis=1)-3*initial.sum()+recorded[:,-1])/(3*initial.sum()))
    stats = dict(winners=winners, winner_sites=[network.names[i] for i in winners],
                 winner_positions=network.positions[winners], initial_volume=initial,
                 final_volume=v[-1], largest_share=float(share[-1].max()), remaining_fraction=total[-1]/initial.sum(),
                 net_channel_to_winners=internal[-1,winners], bath_loss_at_winners=bath[-1]*network.vent_vector[winners],
                 bath_loss=bath[-1], initial_total=initial.sum(), open_sites=int(active.sum()),
                 first_dominant_time=TIMES[hits[0,0]] if len(hits) else None, closures=events,
                 global_budget_error=global_residual.max(), local_budget_error=budget_error,
                 flux_quadrature_error=audit_error, minimum_volume=float(v.min()),
                 minimum_solute=float(solute.min()))
    if np.min(v)<floor-1e-8 or np.min(solute)<0:
        raise ValueError('Invalid state')
    return dict(time=TIMES, volume=v, solute=solute, edge_water=channel, edge_solute=recorded[:,2*n+m:-2],
                bath_water=bath,bath_solute=recorded[:,-1], active=sample_active), stats


def run_network(net, directory):
    directory.mkdir()
    rows, checks, paths = {}, {}, {}
    for arm, sign in [(arm, sign) for arm in ARMS for sign in (1,-1)]+[('sealed',0)]:
        key = f'{arm}_{sign:+d}'
        rows[key] = {}
        for label, clock, floor in [('coarse','coarse',.01),('fine','fine',.01),('lower_floor','fine',.005)]:
            track, stats = solve(net,arm,sign,clock,floor)
            rows[key][label] = stats
            np.savez_compressed(directory/f'{key}_{label}.npz', **track)
            ref = f'{key}_{label}'
            checks[ref+'_budgets'] = max(stats['local_budget_error'],stats['global_budget_error'],
                                          stats['flux_quadrature_error']) < 1e-6
            checks[ref+'_positive'] = min(stats['minimum_volume'], stats['minimum_solute']) > 0
            if not ARMS[arm][0]:
                checks[ref+'_no_transfer'] = bool(np.all(track['edge_water']==0) and np.all(track['edge_solute']==0))
            if (arm=='sealed' and sign==0) or arm=='blocked':
                checks[ref+'_invariant'] = bool(np.allclose(track['volume'],track['volume'][0],rtol=1e-9,atol=0)
                                                 and np.allclose(track['solute'],track['solute'][0],rtol=1e-9,atol=0))
            if label in ('fine','coarse'):
                paths[key,label] = track['volume']
        a, b = (rows[key][label] for label in ('coarse','fine'))
        va, vb = (paths[key,label] for label in ('coarse','fine'))
        largest = lambda v: v.max(axis=1)/v.sum(axis=1)
        diff = np.max(abs(largest(va)-largest(vb)))
        rows[key]['max_share_refinement_difference'] = diff
        checks[key+'_refinement'] = diff<.01 and np.array_equal(a['winners'],b['winners']) and (
            (a['first_dominant_time'] is None)==(b['first_dominant_time'] is None))
    if directory.name=='tetrahedron':
        for clock in ('coarse','fine'):
            checks['reversal_'+clock] = np.allclose(paths['sealed_+1',clock],paths['sealed_-1',clock][:,::-1],
                                                     rtol=1e-8,atol=1e-10)
    result=dict(sites=net.names,positions=net.positions,edges=net.edges,vent=net.vent,
                cases=rows,checks=checks,passed=all(checks.values()))
    write_json(directory/'results.json',result)
    return result


def draw_comparison(folder, net):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(9, 4.4), layout='constrained')
    FigureCanvasAgg(fig)
    axes = fig.subplots(1, 2, sharey=True)
    colors = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#666666']
    for ax, arm, title in zip(axes, ('sealed','leaky'), ('Sealed', 'One open vent at contact 01')):
        with np.load(folder/f'{arm}_+1_fine.npz') as data:
            frac = data['volume']/data['volume'][0].sum()
            for i, site in enumerate(net.names):
                ax.plot(data['time'],100*frac[:,i],color=colors[i],label=''.join(map(str,site)))
            ax.plot(data['time'],100*data['bath_water']/data['volume'][0].sum(),
                    color='black',ls='--',label='Lost to bath')
        ax.set(title=title, xlabel='Model time', xlim=(0,12),ylim=(-2,102))
        ax.grid(axis='y',alpha=.2)
        ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('Water (% of initial total)')
    axes[1].legend(title='Contact',loc='upper right',ncols=2,frameon=False,fontsize=8)
    fig.savefig(folder/'competition.png',dpi=180)


def reference_check():
    net = Network(['A','B'],np.zeros((2,3)),[(0,1)],np.array([0.,0.]),0)
    # This choice gives the 1.01 radius ratio in the independently validated two-pocket fixture.
    net.perturbation = np.array([0.,2.])
    track, stats = solve(net,'sealed',1,'fine',.01)
    # The independent quadrature predicts the half-volume time. Reconstruct a local
    # cubic from the four enclosing 0.1-unit samples, ahead of the first closure.
    from scipy.interpolate import PchipInterpolator
    v=track['volume'][:,0]
    threshold=v[0]/2
    j=np.flatnonzero(v<=threshold)[0]
    sl=slice(j-2,j+2)
    crossing=brentq(PchipInterpolator(TIMES[sl],v[sl]-threshold),TIMES[j-1],TIMES[j])
    expected=half_time_reference()
    return dict(measured=crossing,reference=expected,passed=abs(crossing/expected-1)<.001)


def run(output):
    if (output/'summary.json').exists():
        raise FileExistsError(output)
    if (output/'protocol.md').read_bytes()!=PROTOCOL.read_bytes():
        raise ValueError('Registration mismatch')
    sources = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
               (PROTOCOL,Path(__file__),Path(__file__).with_name('blastocyst_contact_topology.py'),
                Path(__file__).with_name('blastocyst_hydraulics.py'))}
    reference = reference_check()
    if not reference['passed']:
        raise RuntimeError(reference)
    networks = {'tetrahedron':tetrahedron()}
    archived = {}
    for i in range(1301,1308):
        cfg=json.loads((output/'topology'/f'h{i}.json').read_text())
        patch=cfg['patch']
        archived[str(i)] = dict(time=cfg['time'], eligible=bool(patch), buried=cfg['stable_buried'],
                                exposed=cfg['stable_exposed'], mixed_edges=cfg['eligible_mixed_edges'])
        if patch:
            networks[f'h{i}']=Network(patch['sites'],np.array(patch['positions']),patch['edges'],
                                      np.linspace(1,-1,len(patch['sites'])),patch['vent'])
    checks={}
    for name,net in networks.items():
        panel=run_network(net,output/name)
        if name == 'tetrahedron':
            draw_comparison(output/name,net)
        checks[name]=dict(passed=panel['passed'],total=len(panel['checks']),failed=[k for k,v in panel['checks'].items() if not v])
        print(name, checks[name], flush=True)
    result=dict(hashes=sources, archived=archived, panels=checks, two_pocket=reference,
                passed=all(v['passed'] for v in checks.values()))
    write_json(output/'summary.json',result)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    if not run(parser.parse_args().output)['passed']:
        raise SystemExit(1)
