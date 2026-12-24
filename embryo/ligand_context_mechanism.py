"""Reception-only causal interventions with fully dynamic physical ligand.

The donor is an independent, concurrently integrated endogenous population.
The receiver always keeps the local physical ligand production/loss/transport
equations and their signed amount counters. Only receptor input changes. No
saved-trajectory interpolation, physical ligand wash, or identity selection is
used. The donor mean intervention preserves the actual local population's
mean trajectory rather than closing feedback through the intervened cells.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import bmat, coo_matrix

from embryo import endogenous_identity as endogenous
from embryo import identity_common_garden as garden


MODES = ('local_replay', 'local_mean_replay', 'local_floor_replay', 'shared_replay')


class ReceiverEquations(garden.Equations):
    """16n local physical system, with a distinct receptor signal argument."""

    def __init__(self, cfg, meta):
        super().__init__(cfg, meta)
        self.size = 16*self.n
        self.geometry = endogenous.geometry(cfg, meta, 'local', 0.)
        self.L = self.geometry['laplacian']

    def flow(self, state):
        return self.L @ np.asarray(state)[4*self.n:5*self.n]

    def mean(self, state):
        F = np.asarray(state)[4*self.n:5*self.n]
        return np.full(self.n, self.V @ F / self.V.sum())

    def rhs(self, time, state, signal):
        out = super().rhs(time, state, signal)
        flow = self.flow(state)
        out[4*self.n:5*self.n] += flow
        out[15*self.n:16*self.n] = self.V*flow
        return out

    def input_jacobian(self, state, signal):
        """Derivative of the complete rate vector with respect to each S_i."""
        x = np.asarray(state)[:4*self.n].reshape(self.n, 4)
        p = self.p
        E, R = x[:, 3], x[:, 2]
        derivative = p['va']*R*p['Kd']/(signal+p['Kd'])**2*(1-E)/(p['Ka']+1-E)
        return coo_matrix((derivative, (4*np.arange(self.n)+3, np.arange(self.n))),
                          shape=(self.size, self.n)).tocsc()

    def jacobian(self, time, state, signal):
        """Partial derivative at fixed supplied receptor input."""
        base = super().jacobian(time, state, signal).tocoo()
        ii, jj = np.nonzero(self.L)
        rows = np.r_[base.row, 4*self.n+ii, 15*self.n+ii]
        cols = np.r_[base.col, 4*self.n+jj, 4*self.n+jj]
        data = np.r_[base.data, self.L[ii, jj], self.V[ii]*self.L[ii, jj]]
        out = coo_matrix((data, (rows, cols)), shape=(self.size, self.size)).tocsc()
        out.sum_duplicates(); out.eliminate_zeros()
        return out


class Equations:
    """Independent endogenous donor plus locally exchanging receiver (32n)."""

    def __init__(self, cfg, meta, mode):
        if mode not in MODES:
            raise ValueError('Undeclared reception-only causal intervention')
        self.cfg, self.meta, self.mode = cfg, meta, mode
        self.n = len(meta['capacities'])
        self.block = 16*self.n
        self.size = 2*self.block
        donor_context = 'shared' if mode == 'shared_replay' else 'local'
        self.donor = endogenous.Equations(cfg, meta, donor_context, 0.)
        self.receiver = ReceiverEquations(cfg, meta)
        self.V = self.receiver.V

    def signal(self, state):
        d, r = np.asarray(state)[:self.block], np.asarray(state)[self.block:]
        if self.mode == 'local_mean_replay':
            return self.receiver.mean(d)
        if self.mode == 'local_floor_replay':
            return np.maximum(d[4*self.n:5*self.n], self.cfg['signal_floor'])
        return d[4*self.n:5*self.n].copy()

    def rhs(self, time, state):
        d, r = np.asarray(state)[:self.block], np.asarray(state)[self.block:]
        return np.r_[self.donor.rhs(time, d), self.receiver.rhs(time, r, self.signal(state))]

    def jacobian(self, time, state):
        d, r = np.asarray(state)[:self.block], np.asarray(state)[self.block:]
        S = self.signal(state)
        Jd = self.donor.jacobian(time, d)
        Jr = self.receiver.jacobian(time, r, S)
        n = self.n
        if self.mode == 'local_mean_replay':
            ii, jj = np.indices((n, n))
            H = coo_matrix((np.broadcast_to(self.V/self.V.sum(), (n, n)).ravel(),
                            (ii.ravel(), (4*n+jj).ravel())), shape=(n, self.block)).tocsc()
        else:
            derivative = ((d[4*n:5*n] > self.cfg['signal_floor']).astype(float)
                          if self.mode == 'local_floor_replay' else np.ones(n))
            H = coo_matrix((derivative, (np.arange(n), 4*n+np.arange(n))),
                           shape=(n, self.block)).tocsc()
        coupling = self.receiver.input_jacobian(r, S) @ H
        return bmat([[Jd, None], [coupling, Jr]], format='csc')


def initialize(x, F, capacities=None):
    """Copy the unmodified source to both populations; zero new counters only."""
    y, meta = endogenous.initialize(x, F, capacities)
    return np.r_[y, y.copy()], meta


def divide(cfg, state, meta):
    """Apply the identical conservative birth map independently to each block."""
    block = 16*len(meta['capacities'])
    if np.asarray(state).shape != (2*block,):
        raise ValueError('Paired donor/receiver dimensions disagree at birth')
    d, dm = endogenous.divide(cfg, np.asarray(state)[:block], meta)
    r, rm = endogenous.divide(cfg, np.asarray(state)[block:], meta)
    for key in ('capacities', 'ancestor', 'path', 'parent_index', 'generation'):
        if not np.array_equal(dm[key], rm[key]):
            raise AssertionError('Donor/receiver birth lineage diverged')
    return np.r_[d, r], dm


def validate(cfg):
    # Reuse only the old model's structural requirements without changing it.
    parent = dict(cfg, contexts=['common', 'shared', 'local', 'rewired'], counts=['undivided', 'divided'])
    endogenous.validate(parent)
    if tuple(cfg.get('mechanism_modes', ())) != MODES:
        raise ValueError('The four declared causal intervention modes are required')
    if cfg['counts'] != ['undivided'] or not np.isfinite(cfg['signal_floor']) or cfg['signal_floor'] <= 0:
        raise ValueError('Undivided controls with a fixed positive receptor floor required')


def solve_case(cfg, initial, ci, pi, mode, count, solver):
    """Save recipient-compatible arrays and independently auditable donor arrays.

    Both adaptive systems are integrated together; no trajectory interpolation
    is performed. ``phase*_state`` is the receiver 16n state, while
    ``donor_phase*_state`` is its independent donor. Internal arrays follow the
    same convention. Every segment endpoint stores both sides of a birth.
    """
    validate(cfg)
    if mode not in MODES or count not in cfg['counts'] or solver not in cfg['solvers']:
        raise ValueError('Undeclared case')
    x, F = np.asarray(initial['x'][ci, pi]), np.asarray(initial['F'][ci, pi])
    y, meta = initialize(x, F, initial.get('capacities'))
    if len(x) != cfg['cells']:
        raise ValueError('All source ancestors are required')
    if mode == 'shared_replay' and np.ptp(F) > cfg.get('limits', {}).get('shared_spread', 1e-12):
        raise ValueError('Shared donor source must have uniform ligand; averaging is forbidden')
    out = dict(source_GNRE=x.copy(), source_F=np.broadcast_to(F, (len(x),)).copy(),
               source_capacities=meta['capacities'].copy(), readout_times=np.asarray(cfg['readout_times']),
               mode=np.array(mode), donor_context=np.array('shared' if mode == 'shared_replay' else 'local'))
    parts, diagnostics, previous = [], [], None
    for phase, (start, end) in enumerate(zip(cfg['segments'][:-1], cfg['segments'][1:])):
        before, before_meta = y.copy(), endogenous._meta_copy(meta)
        birth = phase > 0 and count == 'divided' and start in cfg['division_times']
        if birth:
            y, meta = divide(cfg, y, meta)
        else:
            y, meta = y.copy(), endogenous._meta_copy(meta)
        eq = Equations(cfg, meta, mode)
        if phase:
            old_block, block = previous.block, eq.block
            for label, sl_before, sl_after in (
                    ('', slice(old_block, None), slice(block, None)),
                    ('donor_', slice(0, old_block), slice(0, block))):
                b = f'{label}boundary{phase-1}_'
                old_eq, new_eq = ((previous.receiver, eq.receiver) if not label else (previous.donor, eq.donor))
                old_S = previous.signal(before) if not label else previous.donor.signal(before[:old_block])
                new_S = eq.signal(y) if not label else eq.donor.signal(y[:block])
                out.update({b+'time': np.array(start), b+'state_before': before[sl_before],
                            b+'state_after': y[sl_after].copy(), b+'kind': np.array('division' if birth else 'identity'),
                            b+'signal_before': old_S, b+'signal_after': new_S,
                            b+'flow_before': old_eq.flow(before[sl_before]), b+'flow_after': new_eq.flow(y[sl_after])})
                for key, value in before_meta.items(): out[b+key+'_before'] = value
                for key, value in meta.items(): out[b+key+'_after'] = np.asarray(value).copy()
        initial_y = y.copy(); v = cfg['solvers'][solver]
        sol = solve_ivp(eq.rhs, (start, end), initial_y, method=v['method'], jac=eq.jacobian,
                        rtol=v['rtol'], atol=v['atol'], dense_output=True)
        if not sol.success or sol.t[-1] != end:
            raise RuntimeError(f'{ci}/{pi}/{mode}/{count}/{solver}/phase{phase}: {sol.message}')
        times = np.arange(round(start/cfg['sample_interval']), round(end/cfg['sample_interval'])+1)*cfg['sample_interval']
        values = sol.sol(times).T; values[0] = initial_y; values[-1] = sol.y[:, -1]
        block = eq.block; paired_rhs = np.stack([eq.rhs(t, z) for t, z in zip(times, values)])
        perceived = np.stack([eq.signal(z) for z in values])
        for label, indices, physical_eq, signals in (
                ('', slice(block, None), eq.receiver, perceived),
                ('donor_', slice(0, block), eq.donor, np.stack([eq.donor.signal(z[:block]) for z in values]))):
            prefix = f'{label}phase{phase}_'; z = values[:, indices]; n = eq.n
            flows = np.stack([physical_eq.flow(row) for row in z])
            out.update({prefix+'times': times, prefix+'state': z, prefix+'internal_times': sol.t,
                        prefix+'internal_state': sol.y[indices].T, prefix+'rhs': paired_rhs[:, indices],
                        prefix+'signal': signals, prefix+'flow': flows, prefix+'transport_rate': flows*eq.V[None, :],
                        prefix+'initial': initial_y[indices],
                        prefix+'physical_upper': endogenous.invariant_bounds(physical_eq, initial_y[indices]),
                        prefix+'jacobian_probe_present': np.array(ci == 0 and pi == 0)})
            for key, value in meta.items(): out[prefix+key] = np.asarray(value).copy()
            for key, value in physical_eq.geometry.items(): out[prefix+'geometry_'+key] = np.asarray(value).copy()
        if ci == 0 and pi == 0:
            out[f'phase{phase}_paired_physical_jacobian'] = eq.jacobian(start, initial_y)[
                np.r_[np.arange(5*eq.n), block+np.arange(5*eq.n)][:, None],
                np.r_[np.arange(5*eq.n), block+np.arange(5*eq.n)]].toarray()
        parts.append((times, values, endogenous._meta_copy(meta), eq))
        diagnostics.append(dict(phase=phase, success=bool(sol.success), reached_end=bool(sol.t[-1] == end),
                                cells=eq.n, paired_cells=2*eq.n, nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)))
        y, previous = sol.y[:, -1].copy(), eq
    for wi, time in enumerate(cfg['readout_times']):
        phase = int(np.searchsorted(cfg['segments'][1:], time, side='left'))
        times, values, meta, eq = parts[phase]; n, block = eq.n, eq.block
        hi = round((time-times[0])/cfg['sample_interval'])
        lo = round((time-cfg['readout_window']-times[0])/cfg['sample_interval'])
        for label, offset, S in (('', block, eq.signal(values[hi])), ('donor_', 0, eq.donor.signal(values[hi, :block]))):
            GN = ((values[hi, offset+5*n:offset+7*n]-values[lo, offset+5*n:offset+7*n])/cfg['readout_window']).reshape(n, 2)
            prefix = f'{label}w{wi}_'
            out.update({prefix+'time': np.array(time), prefix+'phase_index': np.array(phase), prefix+'GN': GN,
                        prefix+'GNRE': values[hi, offset:offset+4*n].reshape(n, 4).copy(),
                        prefix+'F': values[hi, offset+4*n:offset+5*n].copy(),
                        prefix+'state': values[hi, offset:offset+block].copy(), prefix+'signal': S})
            for key, value in meta.items(): out[prefix+key] = np.asarray(value).copy()
    return out, dict(segments=diagnostics)
