"""Independent adaptive amount reference for a finite cue in moving tissue.

Geometry is prescribed by the *recorded* mechanics, linearly interpolated between
native knots. This module never calls the GPU chemistry or mechanical kernels.
The existing AmountRegulatoryNetwork supplies reactions, transport and their
Jacobian; finite reservoir exchange adds an explicitly conservative flux.

State order is [VN, VG, EF, P, B, U, R, T]. P/B/U retain their inherited origins,
R is reservoir amount, and positive T records net transfer into the tissue.
Births remap all three amount blocks and cell-associated q/u with the supplied
column-stochastic map. Budgets and reservoir state are not remapped or reset.
"""
from hashlib import sha256
from pathlib import Path
import time

import numpy as np
from scipy.integrate import BDF, Radau

from .extracellular_amount import AmountRegulatoryNetwork, transfer_amount
from .regulatory_response import augmented_equations


VARIANTS = ('Radau_original', 'BDF_original', 'Radau_tighter', 'BDF_tighter')


class Geometry:
    """One fixed-cell-set epoch, in the archived native geometry format."""

    def __init__(self, data, epoch):
        self.t = np.asarray(data[f'times_{epoch}'], dtype=float)
        self.v = np.asarray(data[f'volumes_{epoch}'], dtype=float)
        self.g = np.asarray(data[f'graphs_{epoch}'], dtype=float)
        self.ids = np.asarray(data[f'ids_{epoch}']).tolist()
        n = len(self.ids)
        if (self.t.ndim != 1 or not len(self.t) or not np.isfinite(self.t).all()
                or np.any(np.diff(self.t) <= 0) or len(set(self.ids)) != n
                or self.v.shape != (len(self.t), n)
                or self.g.shape != (len(self.t), n, n)):
            raise ValueError('Unique cell IDs and strictly increasing aligned geometry required')
        for start in range(0, len(self.t), 1024):
            v = self.v[start:start+1024]; g = self.g[start:start+1024]
            if (not np.isfinite(v).all() or np.any(v <= 0)
                    or not np.isfinite(g).all() or np.any(g < 0)
                    or np.any(np.diagonal(g, axis1=1, axis2=2) != 0)
                    or not np.array_equal(g, g.transpose(0, 2, 1))):
                raise ValueError('Positive volumes and symmetric nonnegative zero-diagonal graph required')

    def sample(self, t):
        eps = 8*np.finfo(float).eps*max(1., abs(self.t[0]), abs(self.t[-1]))
        if not np.isfinite(t) or not self.t[0]-eps <= t <= self.t[-1]+eps:
            raise ValueError('Geometry extrapolation outside epoch')
        if len(self.t) == 1:
            return self.v[0], self.g[0]
        k = min(max(int(np.searchsorted(self.t, t, side='right'))-1, 0), len(self.t)-2)
        w = min(1., max(0., (t-self.t[k])/(self.t[k+1]-self.t[k])))
        return (1-w)*self.v[k]+w*self.v[k+1], (1-w)*self.g[k]+w*self.g[k+1]

    def volumes_at(self, times):
        """Vectorized volume interpolation without allocating unused graphs."""
        t = np.asarray(times, float)
        eps = 8*np.finfo(float).eps*max(1., abs(self.t[0]), abs(self.t[-1]))
        if (t.ndim != 1 or not np.isfinite(t).all()
                or np.any(t < self.t[0]-eps) or np.any(t > self.t[-1]+eps)):
            raise ValueError('Geometry extrapolation outside epoch')
        if len(self.t) == 1:
            return np.repeat(self.v[:1], len(t), axis=0)
        k = np.clip(np.searchsorted(self.t, t, side='right')-1, 0, len(self.t)-2)
        w = np.clip((t-self.t[k])/(self.t[k+1]-self.t[k]), 0., 1.)[:, None]
        return (1-w)*self.v[k]+w*self.v[k+1]


def scales(volumes, eta):
    volumes = np.asarray(volumes, float)
    return np.concatenate((volumes, volumes, eta*volumes), axis=-1)


def equations(geo, q, u, chemistry, reservoir_capacity, exchange_rate, connected):
    """Return independent moving-geometry RHS and analytic amount Jacobian.

    Reservoir capacity is fixed across epochs; it is *not* recomputed as cell
    volumes change. Exchange k_i=exchange_rate*eta*V_i follows current geometry.
    Its timescale is physical assay time and has no extra factor of tau_f.
    """
    c = chemistry; n = len(geo.ids); size = 3*n
    C = float(reservoir_capacity); rate = float(exchange_rate) if connected else 0.
    if not np.isfinite(C) or C <= 0 or not np.isfinite(rate) or rate < 0:
        raise ValueError('Fixed positive reservoir capacity and nonnegative exchange rate required')
    v, g = geo.sample(geo.t[0])
    model = AmountRegulatoryNetwork(v, c['eta']*v, g, np.arange(n), q, u,
        c['theta'], c['length_squared'], **{k:c[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    base_rhs, base_jac = augmented_equations(model)
    last_t = None

    def at(t):
        nonlocal last_t
        if last_t != t:
            v, g = geo.sample(t)
            # Update only prescribed geometry. Cell-associated q/u remain fixed
            # within the epoch, and the validated amount equations are unchanged.
            model.volumes = v; model.capacities = c['eta']*v
            model.conductance = g
            lap = -g.copy(); ix = np.arange(n)
            lap[ix, ix] += g.sum(1)
            model.laplacian = lap; model.scale = scales(v, c['eta'])
            last_t = t
        return model.capacities

    def rhs(t, state):
        E = at(t); y = np.asarray(state)
        if y.shape != (size+5,):
            raise ValueError('Expected three amount blocks and P/B/U/R/T')
        flux = rate*E*(y[size+3]/C-y[2*n:size]/E)
        out = np.empty(size+5)
        out[:size+3] = base_rhs(t, y[:size+3])
        out[2*n:size] += flux
        out[size+3] = -flux.sum(); out[size+4] = flux.sum()
        return out

    def jac(t, state):
        E = at(t); k = rate*E
        j = np.zeros((size+5, size+5))
        j[:size+3, :size+3] = base_jac(t, state[:size+3])
        ix = np.arange(2*n, size)
        j[ix, ix] -= rate; j[ix, size+3] = k/C
        j[size+3, ix] = rate; j[size+3, size+3] = -k.sum()/C
        j[size+4, ix] = -rate; j[size+4, size+3] = k.sum()/C
        return j

    return rhs, jac


class _Audit:
    """Streaming positivity, three conservation laws, and local ligand bounds."""

    def __init__(self, initial, n, config):
        self.q0 = float(initial[2*n:3*n].sum())
        self.pbu0 = initial[3*n:3*n+3].copy()
        self.R0 = float(initial[-2]); self.T0 = float(initial[-1])
        self.maximum = 0.; self.witness = None; self.minimum = np.inf
        self.checked = 0; self.internal_checked = 0
        self.digest = sha256()
        self.delivery_start = float(config.get('delivery_start_time', config['connected_start']+1.))
        self.withdrawal = float(config['withdrawal_time'])
        self.bounds = {name:dict(minimum=None, maximum=None, checked=0,
                                minimum_witness=None, maximum_witness=None)
                       for name in ('delivery', 'recovery')}

    def observe(self, times, states, geo, eta, *, internal=False):
        t = np.atleast_1d(np.asarray(times, float)); y = np.atleast_2d(np.asarray(states, float))
        n = len(geo.ids); size = 3*n
        if (y.shape != (len(t), size+5) or not np.isfinite(y).all()
                or np.any(y[:, :size] <= 0) or np.any(y[:, size+3] <= 0)):
            raise FloatingPointError('Nonpositive/nonfinite independent state; no clipping')
        Q = y[:, 2*n:size].sum(1)
        P, B, U = (y[:, size:size+3]-self.pbu0).T
        R = y[:, size+3]; T = y[:, size+4]-self.T0
        total_den = np.maximum(1., np.maximum(self.q0+self.R0, np.maximum(abs(P), abs(B)+abs(U))))
        tissue_den = np.maximum(1., np.maximum(self.q0, np.maximum(abs(P), np.maximum(abs(T), abs(B)+abs(U)))))
        residual = np.maximum.reduce((abs(Q+R-self.q0-self.R0-P+B+U)/total_den,
            abs(Q-self.q0-P+B+U-T)/tissue_den, abs(R-self.R0+T)/max(1., self.R0)))
        i = int(np.argmax(residual)); value = float(residual[i])
        if self.witness is None or value > self.maximum:
            self.maximum = value
            self.witness = dict(time=float(t[i]), ids=list(geo.ids), state=y[i].tolist(), internal=internal)
        self.minimum = min(self.minimum, float(y[:, :size].min()), float(R.min()))
        self.checked += len(t)
        if internal:
            self.internal_checked += len(t)
            self.digest.update(np.asarray(t, np.float64).tobytes())
            self.digest.update(np.asarray(y, np.float64).tobytes())
        # Bounds are checked at every native knot and every accepted solver state.
        # Exact delivery/withdrawal times are also integration boundaries.
        masks = dict(delivery=(t >= self.delivery_start)&(t <= self.withdrawal), recovery=t >= self.withdrawal)
        for name, mask in masks.items():
            if not np.any(mask):
                continue
            tx = t[mask]; yy = y[mask, 2*n:size]
            vv = geo.volumes_at(tx)
            F = yy/(eta*vv); b = self.bounds[name]
            for label, operation, comparison in (('minimum', np.argmin, lambda a,b:a<b),
                                                 ('maximum', np.argmax, lambda a,b:a>b)):
                row, col = np.unravel_index(operation(F), F.shape); x = float(F[row, col])
                if b[label] is None or comparison(x, b[label]):
                    b[label] = x; b[f'{label}_witness'] = dict(time=float(tx[row]), cell=geo.ids[col], internal=internal)
            b['checked'] += int(F.size)

    def record(self):
        return dict(budget_error=self.maximum, budget_witness=self.witness,
                    minimum_amount=float(self.minimum), checked_states=self.checked,
                    internal_states_checked=self.internal_checked,
                    internal_trace_sha256=self.digest.hexdigest(), retained_internal_states=1,
                    local_ligand_bounds=self.bounds)


def _integrate_segment(geo, times, state, q, u, c, C, rate, connected,
                       method, rtol, atol, max_step, audit, progress):
    """Stream dense native output; retain no accepted-step state list."""
    times = np.asarray(times, float)
    rhs, jac = equations(geo, q, u, c, C, rate, connected)
    n = len(geo.ids)
    amount_atol = atol*np.r_[scales(geo.v.min(0), c['eta']), np.ones(3), C, 1.]
    values = np.empty((len(times), len(state)), dtype=np.float64)
    audit.observe(times[:1], state[None, :], geo, c['eta'], internal=True)
    if len(times) == 1:
        values[0] = state
        return values, [0, 0, 0], 0
    solver = {'Radau':Radau, 'BDF':BDF}[method](rhs, float(times[0]), state,
        float(times[-1]), jac=jac, rtol=rtol, atol=amount_atol, max_step=max_step)
    cursor = steps = 0; last_report = time.monotonic()
    while solver.status == 'running':
        message = solver.step()
        if solver.status == 'failed':
            raise RuntimeError(message)
        audit.observe([solver.t], solver.y[None, :], geo, c['eta'], internal=True)
        # Match scipy OdeSolution's method-specific exact-breakpoint convention.
        side = 'left' if method == 'BDF' and solver.status != 'finished' else 'right'
        stop = int(np.searchsorted(times, solver.t, side=side))
        if stop > cursor:
            values[cursor:stop] = solver.dense_output()(times[cursor:stop]).T
            cursor = stop
        steps += 1
        if progress is not None and time.monotonic()-last_report >= 30.:
            progress(dict(state='integrating', time=float(solver.t), accepted_steps=steps,
                          **audit.record()))
            last_report = time.monotonic()
    if cursor != len(times):
        raise RuntimeError('Incomplete native reference output')
    for start in range(0, len(times), 1024):
        audit.observe(times[start:start+1024], values[start:start+1024], geo, c['eta'])
    return values, [solver.nfev, solver.njev, solver.nlu], steps


def _remap(state, q, u, transfer):
    n = len(q); T = np.asarray(transfer, float)
    # transfer_amount performs the column-stochastic and positivity validation.
    blocks = [transfer_amount(a, T) for a in np.asarray(state[:3*n]).reshape(3, n)]
    q_new = transfer_amount(q, T); u_new = transfer_amount(u, T)
    result = np.r_[np.concatenate(blocks), state[3*n:]]
    error = max(float(np.max(abs(np.array([a.sum() for a in blocks])-
                                state[:3*n].reshape(3, n).sum(1))/
                              np.maximum(1., abs(state[:3*n].reshape(3, n).sum(1))))),
                float(abs(q_new.sum()-q.sum())/max(1., abs(q.sum()))),
                float(abs(u_new.sum()-u.sum())/max(1., abs(u.sum()))))
    np.testing.assert_array_equal(result[-5:], state[-5:])
    return result, q_new, u_new, error


def _event(event, geo, following, state, q, u):
    if (event['time'] != geo.t[-1] or event['time'] != following.t[0]
            or event['ids_before'] != geo.ids or event['ids_after'] != following.ids):
        raise ValueError('Birth and native geometry epoch boundaries disagree')
    for name, value in (('q_before', q), ('u_before', u)):
        if name in event:
            np.testing.assert_allclose(value, event[name], atol=1e-13, rtol=0)
    state, q, u, error = _remap(state, q, u, event['transfer'])
    for name, value in (('q_after', q), ('u_after', u)):
        if name in event:
            np.testing.assert_allclose(value, event[name], atol=1e-13, rtol=0)
    if len(q) != len(following.ids):
        raise ValueError('Birth map dimensions do not match following geometry')
    return state, q, u, error


def solve(record, config, variant, output_dir=None, progress=None):
    """Solve recorded moving geometry, returning audit, samples and epoch outputs.

    ``record`` keys: geometry (native array dict), events (birth records),
    initial_amounts (3,n), secretion, uptake, optional initial_budgets (P/B/U),
    initial_transfer, and observations [{time, ids, concentrations OR amounts,
    optional budgets(P/B/U/R/T)}]. ``config`` supplies chemistry, fixed
    reservoir_capacity, initial_reservoir_amount, connected_start,
    withdrawal_time, end_time, exchange_rate, tolerances and max_step. Set
    connected=False or case='native' for a disconnected-stock control.

    With output_dir, each epoch is immediately saved to its own compressed NPZ
    and released. Otherwise native_epochs are returned in memory for small tests.
    No full history of adaptive accepted steps is retained in either mode.
    """
    if variant not in VARIANTS:
        raise ValueError('Unregistered independent solver variant')
    begin = time.monotonic(); method, tolerance = variant.split('_')
    rtol, atol = config['tolerances'][tolerance]
    c = config['chemistry']; events = record.get('events', [])
    geos = [Geometry(record['geometry'], k) for k in range(len(events)+1)]
    if geos[-1].t[-1] != config['end_time']:
        raise ValueError('Recorded endpoint differs from registered end time')
    if not geos[0].t[0] <= config['connected_start'] < config['withdrawal_time'] <= config['end_time']:
        raise ValueError('Invalid exact cue/withdrawal boundaries')
    q = np.asarray(record['secretion'], float); u = np.asarray(record['uptake'], float)
    amounts = np.asarray(record['initial_amounts'], float)
    if amounts.shape != (3, len(geos[0].ids)) or q.shape != (amounts.shape[1],) or u.shape != q.shape:
        raise ValueError('Initial amount, secretion and uptake shapes disagree')
    C = float(config['reservoir_capacity']); R0 = float(config['initial_reservoir_amount'])
    pbu = np.asarray(record.get('initial_budgets', np.zeros(3)), float)
    if pbu.shape != (3,) or not np.isfinite(pbu).all():
        raise ValueError('Initial P/B/U must be finite')
    state = np.r_[amounts.ravel(), pbu, R0, float(record.get('initial_transfer', 0.))]
    audit = _Audit(state, len(q), config); counts = np.zeros(3, dtype=np.int64)
    total_steps = 0; errors = dict(online=0., budget=0., event=0., online_budget=0.)
    samples = []; native_epochs = []; files = []; event_witnesses = []; boundaries = []
    observations = record.get('observations', []); matched = set()
    enabled = config.get('connected', config.get('case', 'high') not in ('native', 'sham'))
    folder = None if output_dir is None else Path(output_dir)
    if folder is not None:
        folder.mkdir(parents=True, exist_ok=True)
    for epoch, geo in enumerate(geos):
        n = len(geo.ids); times = geo.t
        split = sorted(set([float(times[0]), float(times[-1])]+[
            float(t) for t in (config['connected_start'], audit.delivery_start, config['withdrawal_time'])
            if times[0] < t < times[-1]]))
        epoch_values = np.empty((len(times), 3*n+5))
        if len(split) == 1:
            audit.observe(times, state[None, :], geo, c['eta'], internal=True)
            epoch_values[0] = state
        for start, end in zip(split[:-1], split[1:]):
            selected = (times >= start)&(times <= end)
            local = np.unique(np.r_[start, times[selected], end])
            connected = enabled and config['connected_start'] <= .5*(start+end) < config['withdrawal_time']
            values, used, steps = _integrate_segment(geo, local, state, q, u, c, C,
                config['exchange_rate'], connected, method, rtol, atol, config['max_step'], audit, progress)
            counts += used; total_steps += steps
            indices = np.searchsorted(local, times[selected])
            np.testing.assert_array_equal(local[indices], times[selected])
            epoch_values[selected] = values[indices]
            boundaries.append(dict(epoch=epoch, time=float(start), connected=bool(connected), state=state.tolist()))
            state = values[-1].copy()
            boundaries.append(dict(epoch=epoch, time=float(end), connected=bool(connected), state=state.tolist()))
        for ix, obs in enumerate(observations):
            if list(obs['ids']) != geo.ids:
                continue
            t = float(obs['time'])
            if not times[0] <= t <= times[-1]:
                continue
            k = int(np.argmin(abs(times-t)))
            if abs(times[k]-t) > 1e-9:
                raise ValueError('Online observation is not a native geometry knot')
            a = epoch_values[k, :3*n].reshape(3, n)
            concentrations = a/scales(geo.v[k], c['eta']).reshape(3, n)
            if 'concentrations' in obs or 'amounts' in obs:
                reference = np.asarray(obs['concentrations'] if 'concentrations' in obs else obs['amounts'], float)
                values = concentrations if 'concentrations' in obs else a
                if reference.shape != values.shape or not np.isfinite(reference).all() or np.any(reference <= 0):
                    raise ValueError('Invalid online observation values')
                errors['online'] = max(errors['online'], float(abs(np.log(values/reference)).max()))
            budgets = epoch_values[k, 3*n:]
            if 'budgets' in obs:
                b = np.asarray(obs['budgets'], float)
                if b.shape != (5,) or not np.isfinite(b).all():
                    raise ValueError('Online budget observation requires P/B/U/R/T')
                scale = np.maximum(1., np.maximum(abs(b), np.r_[abs(pbu), R0, abs(record.get('initial_transfer', 0.))]))
                errors['online_budget'] = max(errors['online_budget'], float((abs(budgets-b)/scale).max()))
            samples.append(dict(time=t, ids=list(geo.ids), concentrations=concentrations.tolist(),
                                budgets=budgets.tolist(), observation=ix))
            if ix in matched:
                raise ValueError('Observation matched more than one geometry epoch')
            matched.add(ix)
        native = dict(times=times, ids=np.asarray(geo.ids), amount_states=epoch_values)
        if folder is None:
            native_epochs.append(native)
        else:
            path = folder/f'epoch-{epoch:03d}.npz'
            if path.exists():
                raise FileExistsError('Refusing to overwrite independent reference epoch')
            np.savez_compressed(path, **native)
            with path.open('rb') as stream:
                digest = sha256(stream.read()).hexdigest()
            files.append(dict(path=str(path), sha256=digest, native_knots=len(times), cells=n))
        if epoch < len(events):
            before = state.copy()
            state, q, u, error = _event(events[epoch], geo, geos[epoch+1], state, q, u)
            errors['event'] = max(errors['event'], error)
            audit.observe([geos[epoch+1].t[0]], state[None, :], geos[epoch+1], c['eta'], internal=True)
            event_witnesses.append(dict(epoch=epoch, time=float(geo.t[-1]),
                before=before.tolist(), after=state.tolist(), q_after=q.tolist(), u_after=u.tolist(), error=error))
        if progress is not None:
            progress(dict(state='epoch_complete', epoch=epoch+1, epochs=len(geos),
                time=float(geo.t[-1]), seconds=time.monotonic()-begin, **audit.record()))
        del epoch_values, native
    if len(matched) != len(observations):
        raise ValueError('Not every registered observation matched a native epoch')
    errors['budget'] = audit.maximum
    limits = config.get('limits', {})
    bounds = dict(online=limits.get('online', limits.get('online_reference_log', 1e-5)),
                  budget=limits.get('budget', 1e-8), event=limits.get('event', 1e-10),
                  online_budget=limits.get('online_budget', 1e-5))
    checks = {key:errors[key] < value for key, value in bounds.items()}
    return dict(complete=True, passed=all(checks.values()), variant=variant, errors=errors, checks=checks,
        samples=samples, native_epochs=native_epochs, files=files, boundaries=boundaries,
        event_witnesses=event_witnesses, final_state=state.tolist(),
        metadata=dict(reservoir_capacity=C, initial_reservoir_amount=R0,
            initial_tissue_ligand=audit.q0, initial_budgets=pbu.tolist(),
            nfev=int(counts[0]), njev=int(counts[1]), nlu=int(counts[2]), accepted_steps=total_steps,
            epochs=len(geos), native_knots=sum(len(geo.t) for geo in geos),
            matched_records=len(matched), seconds=time.monotonic()-begin, **audit.record()))
