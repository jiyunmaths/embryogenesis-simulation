"""One- and two-pocket dimensionless verification for the blastocyst project."""
import argparse
from dataclasses import asdict, dataclass
import hashlib
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, quad
from scipy.optimize import brentq

from embryo.reporting import write_json

VSTAR = 4 * np.pi / 3
STEPS = (1/128, 1/256)
HORIZON = 6.
PROTOCOL = Path(__file__).resolve().parents[1]/'docs/blastocyst_first_tests_protocol.md'


@dataclass(frozen=True)
class Case:
    name: str
    pockets: int = 2
    ratio: float = 1.
    reverse: bool = False
    channel: float = 0.
    diffusion: float = 0.
    permeability: float = 0.
    pump: float = 0.
    leak: float = 0.


def cases():
    active = dict(permeability=.08, pump=.025)
    return [
        Case('equilibrium', 1, permeability=.08),
        Case('sealed_pump', 1, **active), Case('leaky_pump', 1, leak=.02, **active),
        Case('equal', channel=np.pi),
        Case('hydraulic', ratio=1.01, channel=np.pi),
        Case('reversed', ratio=1.01, channel=np.pi, reverse=True),
        Case('disconnected', ratio=1.01),
        Case('linear', ratio=1.0001, channel=np.pi),
        Case('strong_channel', ratio=1.01, channel=np.pi, diffusion=.1, **active),
        Case('weak_channel', ratio=1.01, channel=.01*np.pi, diffusion=.1, **active),
    ]


def initial(c):
    v = np.full(c.pockets, VSTAR)
    if c.pockets == 2:
        v = 2*VSTAR*np.array([1., c.ratio**3])/(1+c.ratio**3)
        if c.reverse:
            v = v[::-1]
    return np.stack((v, 3*v))


def fluxes(y, case):
    """Positive bath terms enter V or n; channel is oriented from pocket 0 to 1."""
    v, n = y
    if np.any(v <= 0) or np.any(n <= 0) or not np.isfinite(y).all():
        raise ValueError('Nonpositive or nonfinite pocket state')
    radius = np.cbrt(v/VSTAR)
    area = 4*np.pi*radius**2
    pressure, concentration = 2/radius, n/v
    water = area*case.permeability*(concentration-1-pressure)
    drain = area*case.leak*pressure
    pump = area*case.pump
    exterior = np.stack((water, drain, pump, drain*concentration))
    changes = np.stack((water-drain, pump-drain*concentration))
    channel = np.zeros(2)
    if case.pockets == 2:
        flow = case.channel*(pressure[0]-pressure[1])
        upstream = concentration[0] if flow >= 0 else concentration[1]
        channel[:] = flow, flow*upstream+case.diffusion*(concentration[0]-concentration[1])
        changes[:, 0] -= channel
        changes[:, 1] += channel
    return changes, exterior, channel


def advance(y, dt, case):
    a = fluxes(y, case)[0]
    b = fluxes(y+.5*dt*a, case)[0]
    c = fluxes(y+.5*dt*b, case)[0]
    d = fluxes(y+dt*c, case)[0]
    return y+dt/6*(a+2*b+2*c+d)


def simulate(case, dt):
    start = initial(case)
    y = start.copy()
    times, states = [0.], [y]
    target = start[0]/2
    crossing = None
    for tick in range(round(HORIZON/dt)):
        candidate = advance(y, dt, case)
        if np.min(candidate[0]-target) <= 0:
            h = brentq(lambda h: np.min(advance(y,h,case)[0]-target), 0., dt, xtol=1e-14)
            crossing = tick*dt+h
            states.append(advance(y,h,case))
            times.append(crossing)
            break
        times.append((tick+1)*dt)
        states.append(candidate)
        y = candidate
    states, times = np.array(states), np.array(times)
    flux = [fluxes(s,case) for s in states]
    ex = np.stack([x[1] for x in flux]).sum(axis=-1)
    integ = cumulative_simpson(ex, x=times, axis=0, initial=0.)
    totals = states.sum(axis=-1)
    budget = totals-totals[0]-np.column_stack((integ[:,0]-integ[:,1],integ[:,2]-integ[:,3]))
    summary = dict(half_time=crossing, t_end=times[-1], volumes=states[-1,0], solute=states[-1,1],
                   max_relative_budget=np.max(abs(budget/totals[0]),axis=0),
                   final_integrated_external_fluxes=integ[-1])
    return dict(t=times,state=states,exterior=ex,channel=np.stack([x[2] for x in flux])), summary


def half_time_reference():
    small, large = initial(Case('reference',ratio=1.01))[0]
    total = small+large
    def inverse_flux(v):
        return 1/(2*np.pi*((v/VSTAR)**(-1/3)-((total-v)/VSTAR)**(-1/3)))
    return quad(inverse_flux, small/2, small, epsabs=1e-12, epsrel=1e-12)[0]


def common_sample(path, t, field):
    return np.array([np.interp(t,path['t'],q) for q in path['state'][:,field,:].T])


def run(output):
    output.mkdir(parents=True, exist_ok=True)
    if (output/'hydraulics.json').exists():
        raise FileExistsError('Use a new output directory for a repeat')
    panels = {}
    paths = {}
    for step in STEPS:
        label = str(round(1/step))
        panel, tracks = {}, {}
        for case in cases():
            track, summary = simulate(case, step)
            tracks[case.name], panel[case.name] = track, summary
            np.savez_compressed(output/f'{case.name}-{label}.npz', **track)
        panels[label], paths[label] = panel, tracks
    fine, coarse = panels['256'], panels['128']
    def close(a,b,tol=.01):
        return np.allclose(a,b,rtol=tol,atol=1e-13)
    checks = {}
    radius = 1.
    h = VSTAR*1e-5
    surface_energy = lambda v: 4*np.pi*(v/VSTAR)**(2/3)
    pressure_reference = (surface_energy(VSTAR+h)-surface_energy(VSTAR-h))/(2*h)
    checks['laplace'] = close(2/radius,pressure_reference)
    reference = half_time_reference()
    rates = {}
    for label, tracks in paths.items():
        lin = tracks['linear']
        initial_diff = np.diff(lin['state'][0,0]).item()
        diff = np.diff(common_sample(lin,.5,0)).item()
        rates[label] = np.log(diff/initial_diff)/.5
        checks[f'linear_rate_{label}'] = close(rates[label],1.)
        for name in ('equilibrium','equal','disconnected'):
            track = tracks[name]['state']
            checks[f'{name}_invariance_{label}'] = close(track,track[0],1e-10)
        direct, reverse = tracks['hydraulic'], tracks['reversed']
        checks[f'reversal_{label}'] = close(direct['state'],reverse['state'][:,:,::-1],1e-10)
        checks[f'closed_solute_advection_{label}'] = close(direct['state'][:,1],3*direct['state'][:,0],1e-10)
        checks[f'half_time_reference_{label}'] = close(panels[label]['hydraulic']['half_time'],reference)
        comparison_time = min(tracks[n]['t'][-1] for n in ('sealed_pump','leaky_pump'))
        checks[f'leak_lowers_volume_{label}'] = (common_sample(tracks['leaky_pump'],comparison_time,0)[0] <
                                                  common_sample(tracks['sealed_pump'],comparison_time,0)[0])
    for name, row in fine.items():
        checks[name+'_budget'] = max(*row['max_relative_budget'],*coarse[name]['max_relative_budget']) < 1e-6
        checks[name+'_refined_volumes'] = close(row['volumes'],coarse[name]['volumes'])
        a,b = row['half_time'],coarse[name]['half_time']
        checks[name+'_refined_crossing'] = a is None and b is None or a is not None and b is not None and close(a,b)
    common = min(fine[n]['t_end'] for n in ('strong_channel','weak_channel'))
    competition = {}
    for name in ('strong_channel','weak_channel'):
        v = common_sample(paths['256'][name],common,0)
        competition[name] = dict(time=common, volumes=v, largest_share=v.max()/v.sum())
    result = dict(protocol_sha256=hashlib.sha256(PROTOCOL.read_bytes()).hexdigest(),
                  solver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  parameters=[asdict(c) for c in cases()], state_order=['water_volume','solute_amount'],
                  external_order=['water_in','water_leak_out','solute_pumped_in','solute_leak_out'],
                  channel_order=['water_0_to_1','solute_0_to_1'], dt=STEPS, horizon=HORIZON,
                  pressure_reference=pressure_reference, linear_rates=rates, analytical_rate=1.,
                  half_time_quadrature=reference, common_time_competition=competition,
                  panels=panels, checks=checks, passed=all(checks.values()))
    write_json(output/'hydraulics.json',result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    result = run(parser.parse_args().output)
    print('Passed',sum(result['checks'].values()),'of',len(result['checks']),'checks')
    if not result['passed']:
        raise SystemExit(1)
