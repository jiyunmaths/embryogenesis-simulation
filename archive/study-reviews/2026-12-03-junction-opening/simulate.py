"""Transient lubrication and reversible separation at a compliant cell junction."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
import fcntl
from functools import partial
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import solve_ivp, trapezoid

HERE = Path(__file__).resolve().parent
LOCK = 'aa4dce49e061763a792ce8a73dca66d61f5a1a282d94039bade6e376becc9990'
SOLVER_SHA256 = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
MU, ANGLE, INNER, RIM, ZONE = 0.001, 0.25, 2., 8., 0.25
BONDED, EXTRA, MOBILITY = 0.001, 0.006, 0.02
U, WEIGHT = np.polynomial.legendre.leggauss(8)
U = (U + 1) / 2
WEIGHT *= 3 * U * (1-U)


@dataclass(frozen=True)
class Case:
    arm: str
    load: float = 50
    adhesion: float = 1
    gap: float = .05
    outlet: float = .15
    plateau: float = 23


def fraction(r, tip, zone):
    u = np.clip((tip-r)/zone + .5, 0., 1.)
    return u*u*(3-2*u)


@dataclass(frozen=True)
class Mechanics:
    viscosity: float
    angle: float
    inner: float
    rim: float
    zone: float
    bonded: float
    extra: float
    mobility: float
    quadrature_nodes: tuple
    quadrature_weights: tuple


def current_physics():
    return Mechanics(MU, ANGLE, INNER, RIM, ZONE, BONDED, EXTRA, MOBILITY,
                     tuple(U.tolist()), tuple(WEIGHT.tolist()))


@dataclass(frozen=True)
class ReceivingPocket:
    volume_pL: float
    stiffness_Pa_per_pL: float
    supply_pL_min: float = 0.

    def gain(self, t, delivered):
        return delivered + self.supply_pL_min*t/60

    def pressure(self, t, delivered):
        return self.stiffness_Pa_per_pL*self.gain(t, delivered)


def run(job, inventory=None, zone=None, snapshot_times=(), *, physics=None,
        receiver=None, duration_s=2100, start_s=0, initial_state=None,
        donor_pressure=None, full_pair_output=False):
    if receiver is not None and (inventory is None or inventory <= 0 or receiver.volume_pL <= 0
                                 or receiver.stiffness_Pa_per_pL < 0 or receiver.supply_pL_min < 0):
        raise ValueError('Pocket pair requires positive inventories and nonnegative stiffness and supply')
    paired_wall = receiver is not None and job[0].arm != 'rigid'
    if not paired_wall and (start_s or initial_state is not None or donor_pressure or full_pair_output):
        raise ValueError('Full-state continuation requires a compliant finite pocket pair')
    if not 0 <= start_s < duration_s or (start_s > 0) != (initial_state is not None):
        raise ValueError('A continuation needs both an interior start time and its state')
    if not paired_wall and duration_s < 2100:
        raise ValueError('The junction protocol requires at least 35 minutes')
    if physics is None:
        physics = current_physics()
    if zone is None:
        zone = physics.zone
    nodes = np.asarray(physics.quadrature_nodes)
    weights = np.asarray(physics.quadrature_weights)
    case, n, method = job
    faces = np.linspace(physics.inner, physics.rim, n+1)
    centers = np.sqrt(faces[:-1]*faces[1:])
    positions = np.r_[physics.inner,centers,physics.rim]
    areas = physics.angle * np.diff(faces**2)/2
    half_res = 6*physics.viscosity/physics.angle*np.log(faces[1:]/faces[:-1])
    outlet_res = 12*physics.viscosity*2/(2*case.outlet**3)
    rigid_res = 12*physics.viscosity/physics.angle*np.log(physics.rim/physics.inner)/case.gap**3 + outlet_res
    stop = 60*(case.plateau+2)
    ramp_end = start_s+60. if donor_pressure is not None else 60.
    switches = sorted({t for t in (start_s, ramp_end, stop-60, stop, 1500., duration_s)
                       if start_s <= t <= duration_s})

    def drive(t):
        return case.load * np.clip(min(t/60, (stop-t)/60), 0., 1.)

    def inlet_pressure(t, withdrawn):
        fraction_left = 1. if inventory is None else 1.-withdrawn/inventory
        if donor_pressure is not None:
            return donor_pressure(t, fraction_left)
        return drive(t)*fraction_left

    def hydraulic(t,y):
        tip = np.clip(y[n], physics.inner, physics.rim)
        p = y[:n]
        if case.arm == 'peel':
            c = physics.bonded + physics.extra*fraction(centers,tip,zone)
        else:
            c = physics.bonded
        gaps = case.gap + c*p
        if np.min(gaps) <= 0:
            raise ArithmeticError('Negative channel aperture')
        half = half_res/gaps**3
        pressure = inlet_pressure(t, y[n+1])
        q = np.empty(n+1)
        q[0] = (pressure-p[0])/half[0]
        q[1:-1] = (p[:-1]-p[1:])/(half[:-1]+half[1:])
        downstream = 0. if receiver is None else receiver.pressure(t, y[n+2])
        q[-1] = (p[-1]-downstream)/(half[-1]+outlet_res)
        rim_p = downstream + q[-1]*outlet_res
        rim_c = physics.bonded
        velocity = 0.
        if case.arm == 'peel':
            # Work released by increasing local compliance under the current pressure.
            # Inlet/rim pressure continues the regularized traction to each boundary.
            sample = tip+zone*(nodes-.5)
            loads = np.interp(sample,positions,np.r_[pressure,p,rim_p])
            energy = .5*physics.extra*np.dot(weights,loads**2)
            velocity = physics.mobility*(energy-case.adhesion)
            # Resolve unilateral arrest with a 0.02 s approach time instead of a
            # discontinuous velocity switch at first contact with the stop.
            velocity = np.clip(velocity,(physics.inner-y[n])/.02,(physics.rim-y[n])/.02)
            rim_c += physics.extra*fraction(physics.rim,tip,zone)
        return c, q, velocity, case.gap+rim_c*rim_p

    def rhs(t,y):
        c,q,velocity,_ = hydraulic(t,y)
        p_dot = (q[:-1]-q[1:])/(areas*c)
        if case.arm == 'peel' and velocity:
            u = np.clip((y[n]-centers)/zone+.5,0.,1.)
            p_dot -= y[:n]/c * (6*physics.extra/zone*u*(1-u)*velocity)
        return np.r_[p_dot,velocity,q[0]/1000,q[-1]/1000]

    def jacobian(t,y):
        # Only differentiate accumulated volumes that feed a boundary pressure.
        jac = np.zeros((len(y),len(y)))
        base = rhs(t,y)
        for j in range(n+1+(inventory is not None)+(receiver is not None and receiver.stiffness_Pa_per_pL > 0)):
            step = 1e-7*max(1.,abs(y[j]))
            trial = y.copy()
            trial[j] += step
            jac[:,j] = (rhs(t,trial)-base)/step
        return jac

    times = np.arange(start_s,duration_s+1,dtype=float)
    if case.arm == 'rigid':
        load = np.array([drive(t) for t in times])
        flux = load/rigid_res
        exported = np.r_[0.,np.cumsum((flux[1:]+flux[:-1])*.5)]/1000
        if receiver is not None and receiver.stiffness_Pa_per_pL > 0:
            # A rigid contact has no storage, so a single transferred volume
            # determines both boundary pressures. Flux is signed on unloading.
            def rigid_rate(t, v):
                return (drive(t)*(1-v/inventory)-receiver.pressure(t,v))/(1000*rigid_res)
            segments = []
            v = np.array([0.])
            for lo, hi in zip(switches, switches[1:]):
                sample = times[(times >= lo) & (times <= hi)]
                sol = solve_ivp(rigid_rate, (lo, hi), v, t_eval=sample, method=method,
                                rtol=2e-9, atol=2e-12, max_step=10)
                if not sol.success:
                    raise RuntimeError(sol.message)
                v = sol.y[:, -1]
                segments.append(sol.y[0, 1:] if segments else sol.y[0])
            exported = np.concatenate(segments)
            flux = (load*(1-exported/inventory)-receiver.pressure(times,exported))/rigid_res
        elif inventory is not None:
            flux *= np.exp(-exported/inventory)
            exported = -inventory*np.expm1(-exported/inventory)
        residual = 0. if inventory is not None else abs(exported[-1] - case.load*(60*case.plateau+60)/rigid_res/1000)
        rim_gap = np.full(len(times),case.gap)
        tip = np.full(len(times),physics.inner)
        stored = np.zeros(len(times))
    else:
        y = np.r_[np.zeros(n),physics.inner,0.,0.] if initial_state is None else np.array(initial_state, copy=True)
        if y.shape != (n+3,) or not np.isfinite(y).all():
            raise ValueError('Invalid radial pressure, front and flux accumulator state')
        segments=[]
        for lo,hi in zip(switches,switches[1:]):
            t = times[(times>=lo)&(times<=hi)]
            sol = solve_ivp(rhs,(lo,hi),y,method=method,rtol=2e-7 if method=='BDF' else 5e-8,
                            atol=2e-9,max_step=10.,jac=jacobian,t_eval=t)
            if not sol.success:
                raise RuntimeError(f'{case}, n={n}, {method}, interval ({lo},{hi}): {sol.message}')
            y = sol.y[:,-1]
            segments.append(sol.y if not segments else sol.y[:,1:])
        states = np.column_stack(segments)
        exported = states[-1]
        tip = np.clip(states[n],physics.inner,physics.rim)
        flux,rim_gap,stored = [],[],[]
        inflow = []
        for t,y in zip(times,states.T):
            c,q,_,gap = hydraulic(t,y)
            flux.append(q[-1])
            if full_pair_output:
                inflow.append(q[0])
            rim_gap.append(gap)
            stored.append(np.sum(areas*c*y[:n])/1000)
        flux,rim_gap,stored = map(np.array,(flux,rim_gap,stored))
        residual = max(abs(states[-2]-exported-stored))
        if (min(states[:n].ravel()) < -.0001 or max(abs(states[n]-tip))>1e-4):
            raise ArithmeticError('Unphysical pressure or overshot rim')
    assert residual < 1e-6
    if receiver is not None:
        withdrawn = exported if case.arm == 'rigid' else states[-2]
        result = dict(seconds=times, donor_pL=inventory-withdrawn,
                      neighbor_pL=receiver.volume_pL+receiver.gain(times,exported),
                      delivered_pL=exported, stored_pL=stored, water_residual_pL=float(residual))
        if full_pair_output:
            result.update(initial_state=states[:,0], final_state=states[:,-1],
                          inlet_pL_min=np.asarray(inflow)*.06, outlet_pL_min=flux*.06,
                          inlet_Pa=np.array([inlet_pressure(t,v) for t,v in zip(times, withdrawn)]),
                          outlet_Pa=receiver.pressure(times,exported))
        return result
    opened = tip >= physics.rim-1e-5
    flux = np.array(flux)*.06  # µm³/s to pL/min
    hit = lambda m: float(times[m][0]/60) if np.any(m) else None
    result = dict(case=asdict(case),n=n,solver=method,export25_pL=float(exported[1500]),
                  after_release_pL=float(exported[-1]-exported[int(stop)]),
                  onset_rim_min=hit(opened),peak_tip_um=float(max(tip)),peak_rim_nm=float(max(rim_gap)*1000),
                  minutes_at_rim=float(trapezoid(opened.astype(float),times)/60),
                  minutes_rim_gap_doubled=float(trapezoid((rim_gap>=2*case.gap).astype(float),times)/60),
                  peak_flux_pL_min=float(max(flux)), peak_flux_gain=float(max(flux)*rigid_res/(.06*case.load)) if case.load else None,
                  water_residual_pL=float(residual),storage_end_pL=float(stored[-1]))
    if inventory is not None:
        result['donor_start_pL']=inventory
        result['donor_end_pL']=float(inventory-exported[-1]-stored[-1])
        result['zone_um']=zone
        if case.arm=='rigid':
            result['max_gap_slope']=0.
        else:
            slopes=[]
            for t,y in zip(times,states.T):
                c,q,_,rim_h=hydraulic(t,y)
                inlet=drive(t)*(1-y[n+1]/inventory)
                inlet_c=physics.bonded+(physics.extra*fraction(physics.inner,y[n],zone) if case.arm=='peel' else 0.)
                h=np.r_[case.gap+inlet_c*inlet,case.gap+c*y[:n],rim_h]
                slopes.append(np.max(np.abs(np.diff(h)/np.diff(np.r_[physics.inner,centers,physics.rim]))))
            result['max_gap_slope']=float(max(slopes))
            assert max(states[-2])<=inventory
    if snapshot_times:
        result['shapes']={}
        for t in snapshot_times:
            y=states[:,t]
            c,_,_,rim_h=hydraulic(t,y)
            inlet=drive(t)*(1.-y[n+1]/inventory)
            inlet_c=physics.bonded + physics.extra*fraction(physics.inner,y[n],zone)
            gap=np.r_[case.gap+inlet_c*inlet,case.gap+c*y[:n],rim_h]
            result['shapes'][str(t)]={'radius_um':positions.tolist(),'gap_um':gap.tolist()}
    if n==96:
        indices=np.arange(0,len(times),15)
        result['trace'] = dict(minute=(times[indices]/60).tolist(),outlet_flux_pL_min=flux[indices].tolist(),
            tip_um=tip[indices].tolist(),rim_gap_um=rim_gap[indices].tolist(),exported_pL=exported[indices].tolist(),
            stored_pL=stored[indices].tolist())
    return result


def result_path(output, task):
    case, n, method = task
    return output / ('_'.join(map(str, (*asdict(case).values(), n, method))) + '.json')


def result_digest(row):
    encoded = json.dumps(row, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(encoded.encode()).hexdigest()


def cached_result(path, inputs):
    try:
        row = json.loads(path.read_text())
    except (FileNotFoundError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    if not isinstance(row, dict):
        return None
    cache = row.pop('cache', None)
    if not isinstance(cache, dict) or cache.get('inputs') != inputs:
        return None
    if any(row.get(key) != inputs[key] for key in ('case', 'n', 'solver')):
        return None
    try:
        return row if result_digest(row) == cache.get('result_sha256') else None
    except ValueError:
        return None  # Non-finite numbers cannot be valid solver output.


def run_panel(output, tasks, workers):
    protocol_hash = hashlib.sha256((HERE / 'protocol.md').read_bytes()).hexdigest()
    if protocol_hash != LOCK:
        raise ValueError('The junction-opening protocol differs from its registered digest')
    physics = current_physics()
    context = dict(solver_sha256=SOLVER_SHA256, protocol_sha256=protocol_hash,
                   numpy=np.__version__, scipy=scipy.__version__,
                   physics=json.loads(json.dumps(asdict(physics))))
    inputs = {task: dict(context, case=asdict(task[0]), n=task[1], solver=task[2]) for task in tasks}
    output.mkdir(parents=True, exist_ok=True)
    # A second invocation using this directory must see one complete panel.
    with (output / '.mechanics-cache.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        rows = {task: cached_result(result_path(output, task), key) for task, key in inputs.items()}
        missing = [task for task, row in rows.items() if row is None]
        if missing:
            with ProcessPoolExecutor(workers) as pool:
                for task, row in zip(missing, pool.map(partial(run, physics=physics), missing)):
                    dest = result_path(output, task)
                    cache = dict(inputs=inputs[task], result_sha256=result_digest(row))
                    part = dest.with_suffix('.part')
                    part.write_text(json.dumps(dict(row, cache=cache), allow_nan=False))
                    part.replace(dest)
                    rows[task] = row
    return [rows[task] for task in tasks], len(missing)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('output',type=Path)
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    cases=[]
    for arm in ('rigid','thicken','peel'):
        base=Case(arm)
        for pressure in (10,50,100):
            for adhesion in ((.25,1,4) if arm=='peel' else (1,)):
                cases.append(replace(base,load=pressure,adhesion=adhesion))
        cases.extend([replace(base,plateau=5),replace(base,load=0),replace(base,gap=.02),
                      replace(base,gap=.1),replace(base,outlet=.075),replace(base,outlet=.3)])
    tasks=[(c,n,'BDF') for c in cases for n in (48,96)]
    tasks.extend((Case(arm),192,method) for arm in ('rigid','thicken','peel') for method in ('BDF','Radau'))
    rows, computed = run_panel(args.output, tasks, args.workers)
    print(f'{len(rows)} results for {len(cases)} cases ({computed} computed, '
          f'{len(rows)-computed} reused)', flush=True)
    for r in rows:
        if r['case'] in [asdict(Case(a)) for a in ('rigid','thicken','peel')]:
            print(*(r[k] for k in ('n','solver','export25_pL','onset_rim_min','peak_tip_um','peak_rim_nm')),flush=True)

if __name__=='__main__':
    main()
