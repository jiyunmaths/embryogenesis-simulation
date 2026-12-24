"""Fixed-kinetics formation from the endogenous coexpressing equilibrium.

A crossed, mean-preserving initial-spread / expression-noise assay. Geometry
and capacities stay fixed; all intracellular and ligand variables evolve.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from embryo.identity_state_map import StateMap
from embryo.noise_formation import cell_terms, ligand_production


def production_bounds(p):
    return np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn'],
                     (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])


def initial_profiles(cfg):
    rng = np.random.Generator(np.random.PCG64(cfg['initial_seed']))
    z = rng.uniform(-1., 1., (cfg['populations'], cfg['cells'], 3))
    z -= z.mean(1, keepdims=True)
    z /= np.max(abs(z), axis=1, keepdims=True)
    B, x0 = production_bounds(cfg['parameters']), np.array(cfg['initial_cell'])
    distance = np.minimum(x0[:3], B[:3]-x0[:3])
    x = np.broadcast_to(x0, (len(cfg['initial_amplitudes']),)+z.shape[:-1]+(4,)).copy()
    x[..., :3] += np.array(cfg['initial_amplitudes'])[:, None, None, None]*distance*z[None]
    return dict(x=x, directions=z, ids=np.arange(cfg['populations']),
                F=np.full(x.shape[:-1], cfg['initial_ligand']))


def transport(F, conductance, offsets):
    return sum((np.roll(F, o, -1)+np.roll(F, -o, -1)-2*F) for o in offsets)*conductance/len(offsets)


def ligand_drift(cfg, N, F):
    """A,L,C,P,n arrays; return ligand derivative and local transport only."""
    q = ligand_production(cfg['ligand_parameters'], N)
    flow, rate = np.zeros_like(F), np.empty_like(F)
    rate[:, :, 0] = q[:, :, 0].mean(-1, keepdims=True)-cfg['ligand_parameters']['kdf']*F[:, :, 0]
    for ci, offsets in [(1, [1]), (2, [1, 2, 3])]:
        flow[:, :, ci] = transport(F[:, :, ci], cfg['edge_conductance'], offsets)
        rate[:, :, ci] = q[:, :, ci]-cfg['ligand_parameters']['kdf']*F[:, :, ci]+flow[:, :, ci]
    return rate, flow, q


class Ensemble:
    def __init__(self, cfg, initial, ids):
        self.cfg = cfg
        self.B = production_bounds(cfg['parameters'])
        shape = (len(cfg['initial_amplitudes']), len(cfg['omega_levels']), len(cfg['contexts']), len(ids), cfg['cells'])
        self.x = np.broadcast_to(initial['x'][:, None, None, ids], shape+(4,)).copy()
        self.F = np.broadcast_to(initial['F'][:, None, None, ids], shape).copy()
        self.inv = np.array([0. if w is None else 1/w for w in cfg['omega_levels']])[None, :, None, None, None]
        self.initial_total = self.F.sum(-1)
        self.P, self.D = np.zeros(shape[:-1]), np.zeros(shape[:-1])
        self.hits = np.zeros(shape[:-1]+(4,), np.int64)
        self.correction = np.zeros_like(self.hits, float)
        self.upper_hits = np.zeros_like(self.hits)
        self.steps = 0
        self.max_budget = self.max_transport = self.max_shared = self.max_uniform = 0.
        self.all_physical = True

    def step(self, dt, xi, noise_on):
        cfg, x, F = self.cfg, self.x, self.F
        pg, dg, pn, dn, pr, dr, de = cell_terms(cfg['parameters'], *np.moveaxis(x, -1, 0), F)
        new = np.empty_like(x)
        for j, (prod, loss) in enumerate([(pg, dg), (pn, dn), (pr, dr)]):
            new[..., j] = x[..., j]+dt*(prod-loss)
            if noise_on:
                new[..., j] += np.sqrt(dt*(prod+loss)*self.inv)*xi[None, None, None, ..., j]
        new[..., 3] = x[..., 3]+dt*de
        delta = -np.minimum(new, 0.)
        hits = new < 0
        delta[..., 3] += np.maximum(new[..., 3]-1., 0.)
        hits[..., 3] |= new[..., 3] > 1.
        self.hits += hits.sum(-2)
        self.correction += delta.sum(-2)
        self.upper_hits += (new > self.B).sum(-2)
        np.maximum(new, 0., out=new)
        np.minimum(new[..., 3], 1., out=new[..., 3])
        dF, flow, q = ligand_drift(cfg, x[..., 1], F)
        self.P += dt*q.sum(-1)
        self.D += dt*cfg['ligand_parameters']['kdf']*F.sum(-1)
        self.x, self.F = new, F+dt*dF
        self.steps += 1
        scale = np.maximum.reduce([self.initial_total, abs(self.P), abs(self.D)])
        residual = abs(self.F.sum(-1)-self.initial_total-self.P+self.D)/scale
        self.max_budget = max(self.max_budget, float(residual.max()))
        self.max_transport = max(self.max_transport, float(abs(flow.sum(-1)).max()))
        self.max_shared = max(self.max_shared, float(np.ptp(self.F[:, :, 0], axis=-1).max()))
        self.max_uniform = max(self.max_uniform, float(abs((self.x[0, 0]-cfg['initial_cell'])/self.B).max()))
        self.all_physical &= bool(np.isfinite(new).all() and np.isfinite(self.F).all() and (self.F >= 0).all() and
                                  (new >= 0).all() and (new[..., 3] <= 1).all())
        if not self.all_physical:
            raise FloatingPointError('Nonphysical/nonfinite state in formation ensemble')


def simulate(cfg, initial, batch, progress=None):
    ids = batch['ids']
    h = cfg['fine_step']
    steps = round(cfg['duration']/h)
    sample = round(cfg['sample_interval']/h)
    window = round(cfg['readout_window']/h)
    stop = round(cfg['noise_stop']/h)
    marks = {round(t/h): i for i, t in enumerate(cfg['readout_times'])}
    if cfg['coarse_factor'] != 2 or any(v % 2 for v in [steps, sample, window, stop, *marks]):
        raise ValueError('All clocks must align with both paired timesteps')
    fine, coarse = Ensemble(cfg, initial, ids), Ensemble(cfg, initial, ids)
    systems = [fine, coarse]
    rng = np.random.Generator(np.random.PCG64(batch['noise_seed']))
    shape = fine.F.shape
    samples = steps//sample
    out = dict(times=np.arange(1, samples+1)*cfg['sample_interval'], ids=np.array(ids),
               state=np.empty((2, samples)+shape+(4,)), ligand=np.empty((2, samples)+shape),
               block_GN=np.empty((2, samples)+shape+(2,)),
               production=np.empty((2, samples)+shape[:-1]), degradation=np.empty((2, samples)+shape[:-1]),
               window_GN=np.empty((2, len(marks))+shape+(2,)),
               old_state=np.empty((2, len(marks))+shape+(4,)), old_ligand=np.empty((2, len(marks))+shape),
               last_xi=np.empty((2, len(marks), len(ids), cfg['cells'], 3)),
               last_noise_on=np.empty((2, len(marks)), bool))
    block = np.zeros((2,)+shape+(2,))
    average = np.zeros_like(block)
    held = None
    for k in range(1, steps+1):
        xi = rng.standard_normal((len(ids), cfg['cells'], 3)) if k <= stop else np.zeros((len(ids), cfg['cells'], 3))
        oldx, oldF = fine.x, fine.F
        fine.step(h, xi, k <= stop)
        if k % 2:
            held = xi
        else:
            coarse_oldx, coarse_oldF = coarse.x, coarse.F
            coarse_xi = (held+xi)/np.sqrt(2)
            coarse.step(2*h, coarse_xi, k <= stop)
        block[0] += h*fine.x[..., :2]
        if k % 2 == 0:
            block[1] += 2*h*coarse.x[..., :2]
        mark = next((m for m in marks if 0 <= m-k < window), None)
        if mark is not None:
            average[0] += h*fine.x[..., :2]
            if k % 2 == 0:
                average[1] += 2*h*coarse.x[..., :2]
        if k in marks:
            i = marks[k]
            out['window_GN'][:, i] = average/cfg['readout_window']
            average.fill(0.)
            out['old_state'][:, i] = np.stack([oldx, coarse_oldx])
            out['old_ligand'][:, i] = np.stack([oldF, coarse_oldF])
            out['last_xi'][:, i] = np.stack([xi, coarse_xi])
            out['last_noise_on'][:, i] = k <= stop
        if k % sample == 0:
            i = k//sample-1
            for j, system in enumerate(systems):
                out['state'][j, i], out['ligand'][j, i] = system.x, system.F
                out['production'][j, i], out['degradation'][j, i] = system.P, system.D
            out['block_GN'][:, i] = block/cfg['sample_interval']
            block.fill(0.)
            if progress and k % (5*sample) == 0:
                progress(k*h)
    out.update(hits=np.stack([s.hits for s in systems]), correction=np.stack([s.correction for s in systems]),
               upper_hits=np.stack([s.upper_hits for s in systems]), steps=np.array([s.steps for s in systems]),
               max_budget=np.array([s.max_budget for s in systems]), max_transport=np.array([s.max_transport for s in systems]),
               max_shared=np.array([s.max_shared for s in systems]), max_uniform=np.array([s.max_uniform for s in systems]),
               all_physical=np.array([s.all_physical for s in systems]), dt=np.array([h, 2*h]))
    return out


def graph_K(cfg, context):
    n = cfg['cells']
    A = np.zeros((n, n))
    if context != 'shared':
        offsets = [1] if context == 'ring' else [1, 2, 3]
        for i in range(n):
            for o in offsets:
                A[i, (i+o) % n] = A[i, (i-o) % n] = cfg['edge_conductance']/len(offsets)
    return np.diag(A.sum(1))-A


def reference_equations(cfg, context, y, model=None, K=None):
    m = StateMap(cfg) if model is None else model
    n = cfg['cells']
    f, J = m.network(y, graph_K(cfg, context) if K is None else K)
    if context == 'shared':
        x, F = y[:4*n].reshape(n, 4), y[4*n:]
        f[4*n:] = m.source(x[:, 1]).mean()-m.l['kdf']*F
        J[4*n:, :4*n] = 0.
        J[4*n:, np.arange(n)*4+1] = m.source_derivative(x[:, 1])[None, :]/n
    return f, J


def references(cfg, initial):
    rows = []
    for pi in cfg['references']['population_ids']:
        for ai in range(len(cfg['initial_amplitudes'])):
            for ci, context in enumerate(cfg['contexts']):
                y = np.r_[initial['x'][ai, pi].ravel(), initial['F'][ai, pi]]
                model, K = StateMap(cfg), graph_K(cfg, context)
                equations = lambda v: reference_equations(cfg, context, v, model, K)
                for method in cfg['references']['methods']:
                    solution = solve_ivp(lambda t, v: equations(v)[0],
                        (0., cfg['duration']), y, method=method, t_eval=cfg['readout_times'],
                        jac=lambda t, v: equations(v)[1],
                        rtol=cfg['references']['rtol'], atol=cfg['references']['atol'])
                    rows.append(dict(population_id=pi, amplitude_index=ai, context_index=ci, method=method,
                                     success=solution.success, message=solution.message, times=solution.t.tolist(),
                                     state=solution.y.T.tolist(), evaluations=solution.nfev))
    return rows
