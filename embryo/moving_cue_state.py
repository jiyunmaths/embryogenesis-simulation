"""Opt-in finite-reservoir challenge of the unchanged moving N/G/F model.

Exchange is an additional conservative ligand flux, k_i(R/C-F_i), with
k_i=exchange_rate*eta*V_i. A finite reservoir is neither reset nor replenished.
The native production/bulk/uptake ledgers remain intact. The explicit extension
checkpoint format restores their original values and audits the signed exchange
ledger instead of repairing the production ledger to resemble a legacy state.
"""
import copy
import json
import math

import numpy as np
import torch

from .compensated_chemistry import torch_add
from .regulatory_torch import OnlineRegulatoryState, positive


CUE_SCHEMA = 1
REG_STATS = ('max_budget_error', 'max_event_error', 'max_birth_log',
             'max_volume_adjustment', 'max_substeps')
REG_ARRAYS = ('v', 'g', 'q', 'u', 'initial_ligand')
REG_PATH_ARRAYS = ('amounts', 'corrections', 'budgets', 'budget_corrections')
CUE_ARRAYS = ('reservoir', 'reservoir_corrections', 'transfers',
              'transfer_corrections', 'initial_reservoir')
CUE_STATS = ('max_tissue_budget_error', 'max_reservoir_budget_error',
             'max_total_budget_error')


def _specification(spec):
    out = dict(spec)
    defaults = dict(onset=24., withdrawal=27., reservoir_capacity_ratio=1000.,
                    reservoir_concentration=8., exchange_rate=200., delivery_start=25.)
    if set(out)-set(defaults):
        raise ValueError('Unknown finite-cue specification keys')
    out = {k: float(out.get(k, value)) for k, value in defaults.items()}
    if (not all(math.isfinite(x) for x in out.values()) or out['onset'] < 0 or
            out['withdrawal'] <= out['onset'] or
            not out['onset'] <= out['delivery_start'] <= out['withdrawal'] or
            min(out[k] for k in ('reservoir_capacity_ratio', 'reservoir_concentration', 'exchange_rate')) <= 0):
        raise ValueError('Invalid finite-cue specification')
    return out


def _empty_delivery():
    return dict(connected_stage_samples=0, minimum_ligand=None, maximum_ligand=None,
                minimum_reservoir_concentration=None, maximum_reservoir_concentration=None,
                minimum_flux=None, maximum_flux=None, delivery_stage_samples=0,
                delivery_minimum_ligand=None, delivery_maximum_ligand=None,
                postwithdraw_stage_samples=0, postwithdraw_minimum_ligand=None,
                postwithdraw_maximum_ligand=None)


def _bounds(stats, prefix, values):
    low, high = float(values.min()), float(values.max())
    lo, hi = prefix+'minimum_ligand', prefix+'maximum_ligand'
    stats[lo] = low if stats[lo] is None else min(stats[lo], low)
    stats[hi] = high if stats[hi] is None else max(stats[hi], high)


class MovingCueState(OnlineRegulatoryState):
    """Full native chemical state plus independently evolved finite reservoirs.

    Attach only at or before onset. Geometry calls must land on onset and
    withdrawal; intervals straddling either boundary are rejected. Consequently
    a sham uses exactly the parent chemistry arithmetic on the same input clock.
    """

    @classmethod
    def attach(cls, parent, spec=None, case='high'):
        if not isinstance(parent, OnlineRegulatoryState) or isinstance(parent, cls):
            raise ValueError('A native online regulatory state is required')
        cue_spec = _specification({} if spec is None else spec)
        if case not in ('high', 'sham') or parent.time > cue_spec['onset']+1e-12:
            raise ValueError('Attach a registered cue before or at onset')
        r = cls.__new__(cls)
        r.__dict__.update(copy.deepcopy(parent.__dict__))
        r.cue_spec, r.cue_case = cue_spec, case
        r.reservoir_capacity = cue_spec['reservoir_capacity_ratio']*float((r.c['eta']*r.v).sum())
        if not math.isfinite(r.reservoir_capacity) or r.reservoir_capacity <= 0:
            raise ValueError('Positive fixed reservoir capacity required')
        initial = torch.full_like(r.initial_ligand, r.reservoir_capacity*cue_spec['reservoir_concentration'])
        r.initial_reservoir = {k: initial.clone() for k in (1, 2)}
        r.reservoir = {k: initial.clone() for k in (1, 2)}
        r.reservoir_corrections = {k: torch.zeros_like(initial) for k in (1, 2)}
        r.transfers = {k: torch.zeros_like(initial) for k in (1, 2)}
        r.transfer_corrections = {k: torch.zeros_like(initial) for k in (1, 2)}
        r.delivery = {k: _empty_delivery() for k in (1, 2)}
        for key in CUE_STATS:
            setattr(r, key, 0.)
        r.audit()
        return r

    def _record_stages(self, parts, time, amounts, reservoir, model, connected):
        stats = self.delivery[parts]
        F = amounts[:, 2]/model.E
        if connected:
            R = reservoir/self.reservoir_capacity
            flux = self.cue_spec['exchange_rate']*model.E*(R[:, None]-F)
            stats['connected_stage_samples'] += 1
            _bounds(stats, '', F)
            for quantity, value in (('reservoir_concentration', R), ('flux', flux)):
                lo, hi = 'minimum_'+quantity, 'maximum_'+quantity
                low, high = float(value.min()), float(value.max())
                stats[lo] = low if stats[lo] is None else min(stats[lo], low)
                stats[hi] = high if stats[hi] is None else max(stats[hi], high)
            if time >= self.cue_spec['delivery_start']-1e-12:
                stats['delivery_stage_samples'] += 1
                _bounds(stats, 'delivery_', F)
        elif time >= self.cue_spec['withdrawal']-1e-12:
            stats['postwithdraw_stage_samples'] += 1
            _bounds(stats, 'postwithdraw_', F)

    def _advance_connected(self, parts, model, dt, start):
        a, e = self.amounts[parts], self.corrections[parts]
        R, re = self.reservoir[parts], self.reservoir_corrections[parts]
        T, te = self.transfers[parts], self.transfer_corrections[parts]
        k = self.cue_spec['exchange_rate']*model.E
        loss = max(model.loss+self.cue_spec['exchange_rate'], float(k.sum())/self.reservoir_capacity)
        count = max(1, math.ceil(dt*loss/.2))
        h = dt/count
        budget = torch.zeros_like(self.budgets[parts])
        budget_error = torch.zeros_like(budget)

        def rhs(amounts, reservoir):
            rate, costs = model.rhs_and_budget(amounts)
            flux = k*(reservoir[:, None]/self.reservoir_capacity-amounts[:, 2]/model.E)
            rate[:, 2] += flux
            transfer = flux.sum(-1)
            return rate, -transfer, transfer, costs

        for j in range(count):
            self._record_stages(parts, start+j*h, a, R, model, True)
            da, dR, dT, b = rhs(a, R)
            first, first_R = a+h*da, R+h*dR
            positive(first, 'Cue first Euler amounts')
            positive(first_R, 'Cue first Euler reservoir')
            self._record_stages(parts, start+(j+1)*h, first, first_R, model, True)
            da2, dR2, dT2, b2 = rhs(first, first_R)
            positive(first+h*da2, 'Cue second Euler amounts')
            positive(first_R+h*dR2, 'Cue second Euler reservoir')
            a, e = torch_add(a, e, (.5*h)*(da+da2))
            R, re = torch_add(R, re, (.5*h)*(dR+dR2))
            T, te = torch_add(T, te, (.5*h)*(dT+dT2))
            budget, budget_error = torch_add(budget, budget_error, (.5*h)*(b+b2))
            positive(a, 'Cue updated amounts')
            positive(R, 'Cue updated reservoir')
            self._record_stages(parts, start+(j+1)*h, a, R, model, True)
        self.amounts[parts], self.corrections[parts] = a, e
        self.reservoir[parts], self.reservoir_corrections[parts] = R, re
        self.transfers[parts], self.transfer_corrections[parts] = T, te
        self.budgets[parts], self.budget_corrections[parts] = torch_add(
            self.budgets[parts], self.budget_corrections[parts], budget)
        self.max_substeps = max(self.max_substeps, count)

    def advance_to(self, time, volumes, conductance):
        time = float(time)
        if not math.isfinite(time):
            raise ValueError('Finite online geometry clock required')
        dt = time-self.time
        if dt < -1e-12:
            raise ValueError('Online geometry cannot run backwards')
        if volumes.shape != self.v.shape or conductance.shape != self.g.shape:
            raise ValueError('Changing cell count requires an explicit division')
        for boundary in (self.cue_spec['onset'], self.cue_spec['withdrawal']):
            if self.time < boundary-1e-12 and time > boundary+1e-12:
                raise ValueError('A geometry interval straddles an exact cue boundary')
        connected = (self.cue_case == 'high' and dt > 1e-12 and
                     self.time >= self.cue_spec['onset']-1e-12 and
                     self.time < self.cue_spec['withdrawal']-1e-12)
        if not connected:
            # Preserve parent arithmetic exactly for disconnected native/sham.
            super().advance_to(time, volumes, conductance)
            if time >= self.cue_spec['withdrawal']-1e-12:
                model = self.model(self.v, self.g)
                for parts in (1, 2):
                    self._record_stages(parts, time, self.amounts[parts], self.reservoir[parts], model, False)
            return
        for parts in (1, 2):
            for j in range(parts):
                weight = (j+.5)/parts
                model = self.model((1-weight)*self.v+weight*volumes,
                                   (1-weight)*self.g+weight*conductance)
                self._advance_connected(parts, model, dt/parts, self.time+j*dt/parts)
        self.time, self.v, self.g = time, volumes.clone(), conductance.clone()
        self.audit()

    def audit(self):
        for parts, a in self.amounts.items():
            positive(a, 'Moving cue amounts')
            R, T, R0 = self.reservoir[parts], self.transfers[parts], self.initial_reservoir[parts]
            positive(R, 'Finite reservoir amount')
            for value in (T, R0, self.corrections[parts], self.budgets[parts],
                          self.budget_corrections[parts], self.reservoir_corrections[parts],
                          self.transfer_corrections[parts]):
                if not bool(torch.isfinite(value).all()):
                    raise FloatingPointError('Nonfinite moving cue amount/correction/ledger')
            P, B, U = self.budgets[parts].unbind(-1)
            Q = a[:, 2].sum(-1)
            one = torch.ones_like(P)
            tissue_scale = torch.maximum(one, torch.maximum(self.initial_ligand.abs(),
                torch.maximum(P.abs(), torch.maximum(T.abs(), B.abs()+U.abs()))))
            total_scale = torch.maximum(one, torch.maximum(self.initial_ligand.abs()+R0.abs(),
                torch.maximum(P.abs(), B.abs()+U.abs())))
            errors = ((Q-self.initial_ligand-P+B+U-T).abs()/tissue_scale,
                      (R-R0+T).abs()/torch.maximum(one, R0.abs()),
                      (Q+R-self.initial_ligand-R0-P+B+U).abs()/total_scale)
            for key, error in zip(CUE_STATS, errors):
                setattr(self, key, max(getattr(self, key), float(error.max())))
        self.max_budget_error = max(self.max_budget_error, *(getattr(self, k) for k in CUE_STATS))
        if self.max_budget_error > 1e-10:
            raise FloatingPointError('Moving tissue/reservoir/transfer ligand accounting failed')

    def summary(self):
        """JSON-safe evidence; reservoir stock is never copied into daughters."""
        return dict(schema=CUE_SCHEMA, case=self.cue_case, spec=dict(self.cue_spec),
            reservoir_capacity=self.reservoir_capacity,
            statistics={k: getattr(self, k) for k in CUE_STATS},
            paths={str(k): dict(reservoir=self.reservoir[k].detach().cpu().tolist(),
                reservoir_correction=self.reservoir_corrections[k].detach().cpu().tolist(),
                initial_reservoir=self.initial_reservoir[k].detach().cpu().tolist(),
                transfer=self.transfers[k].detach().cpu().tolist(),
                transfer_correction=self.transfer_corrections[k].detach().cpu().tolist(),
                reservoir_concentration=(self.reservoir[k]/self.reservoir_capacity).detach().cpu().tolist(),
                delivery=copy.deepcopy(self.delivery[k])) for k in (1, 2)})


def pack_cue_regulation(r):
    """Full native regulatory checkpoint plus mandatory explicit cue extension."""
    from .regulatory_checkpoint import pack_regulation
    if not isinstance(r, MovingCueState):
        raise ValueError('An explicit moving cue state is required')
    r.audit()
    out = pack_regulation(r)
    for key in CUE_ARRAYS:
        for parts in (1, 2):
            out[f'cue_{key}_{parts}'] = getattr(r, key)[parts].detach().cpu().numpy().copy()
    out['cue_metadata'] = np.array(json.dumps(dict(schema=CUE_SCHEMA, case=r.cue_case,
        spec=r.cue_spec, reservoir_capacity=r.reservoir_capacity,
        statistics={k: getattr(r, k) for k in CUE_STATS}, delivery=r.delivery), allow_nan=False))
    return out


def unpack_cue_regulation(data, device):
    """Validate and restore each ledger as saved; no resets or budget repair."""
    required = ({'reg_metadata', 'cue_metadata'} | {f'reg_{k}' for k in REG_ARRAYS} |
        {f'reg_{k}_{p}' for k in REG_PATH_ARRAYS for p in (1, 2)} |
        {f'cue_{k}_{p}' for k in CUE_ARRAYS for p in (1, 2)})
    if not required <= set(data):
        raise ValueError('Incomplete mandatory moving cue state')
    meta, cue = (json.loads(str(data[key])) for key in ('reg_metadata', 'cue_metadata'))
    if meta['schema'] != 1 or cue['schema'] != CUE_SCHEMA:
        raise ValueError('Unsupported moving cue schema')
    ids, time = meta['ids'], meta['time']
    n = len(ids)
    if (not ids or any(type(i) != int for i in ids) or len(set(ids)) != n or
            not math.isfinite(time) or time < 0):
        raise ValueError('Invalid regulatory clock/IDs')
    r = MovingCueState.__new__(MovingCueState)
    r.time, r.ids, r.c, r.events = time, ids, meta['config'], meta['events']

    def tensor(key, shape, positive=False, nonnegative=False):
        x = np.asarray(data[key])
        if x.dtype != np.float64 or x.shape != shape or not np.isfinite(x).all():
            raise ValueError('Invalid '+key)
        if (positive and np.any(x <= 0)) or (nonnegative and np.any(x < 0)):
            raise ValueError('Invalid sign in '+key)
        return torch.as_tensor(x.copy(), device=device)

    batch = np.asarray(data['reg_amounts_2']).shape
    if len(batch) != 3 or batch[0] < 1 or batch[1:] != (3, n):
        raise ValueError('Invalid regulatory batch')
    for key in ('v', 'q', 'u'):
        setattr(r, key, tensor('reg_'+key, (n,), positive=key == 'v', nonnegative=True))
    r.g = tensor('reg_g', (n, n), nonnegative=True)
    if not torch.equal(r.g, r.g.T) or bool(r.g.diagonal().any()):
        raise ValueError('Invalid symmetric conductances')
    r.initial_ligand = tensor('reg_initial_ligand', (batch[0],), positive=True)
    for key in REG_PATH_ARRAYS:
        shape = batch if key in ('amounts', 'corrections') else (batch[0], 3)
        setattr(r, key, {p: tensor(f'reg_{key}_{p}', shape, positive=key == 'amounts',
            nonnegative=key == 'budgets') for p in (1, 2)})
    for key in REG_STATS:
        value = meta['statistics'][key]
        if not math.isfinite(value) or value < 0 or (key == 'max_substeps' and type(value) != int):
            raise ValueError('Invalid regulatory statistic')
        setattr(r, key, value)
    r.model(r.v, r.g)
    r.cue_spec, r.cue_case = _specification(cue['spec']), cue['case']
    r.reservoir_capacity = float(cue['reservoir_capacity'])
    if r.cue_case not in ('high', 'sham') or not math.isfinite(r.reservoir_capacity) or r.reservoir_capacity <= 0:
        raise ValueError('Invalid retained reservoir specification')
    for key in CUE_ARRAYS:
        setattr(r, key, {p: tensor(f'cue_{key}_{p}', (batch[0],),
            positive=key in ('reservoir', 'initial_reservoir')) for p in (1, 2)})
    for key in CUE_STATS:
        value = cue['statistics'][key]
        if not math.isfinite(value) or value < 0:
            raise ValueError('Invalid cue statistic')
        setattr(r, key, value)
    r.delivery = {}
    for p in (1, 2):
        stats = cue['delivery'][str(p)]
        if set(stats) != set(_empty_delivery()):
            raise ValueError('Incomplete cue delivery statistics')
        for key, value in stats.items():
            if key.endswith('samples'):
                if type(value) != int or value < 0:
                    raise ValueError('Invalid cue sample count')
            elif value is not None and not math.isfinite(value):
                raise ValueError('Invalid cue delivery bound')
        r.delivery[p] = stats
    for p in (1, 2):
        pairs = ((r.amounts[p], r.corrections[p]), (r.budgets[p], r.budget_corrections[p]),
                 (r.reservoir[p], r.reservoir_corrections[p]), (r.transfers[p], r.transfer_corrections[p]))
        for value, correction in pairs:
            x, e = value.cpu().numpy(), correction.cpu().numpy()
            if np.any(abs(e) > 2*np.spacing(abs(x))):
                raise ValueError('Invalid retained moving cue correction')
        expected = r.reservoir_capacity*r.cue_spec['reservoir_concentration']
        if not bool((r.initial_reservoir[p] == expected).all()):
            raise ValueError('Invalid initial finite reservoir stock')
        if r.cue_case == 'sham' and (bool(r.transfers[p].any()) or bool(r.transfer_corrections[p].any()) or
                not torch.equal(r.reservoir[p], r.initial_reservoir[p]) or bool(r.reservoir_corrections[p].any())):
            raise ValueError('Disconnected sham exchanged ligand')
    try:
        r.audit()
    except FloatingPointError as exc:
        raise ValueError('Invalid retained moving cue ligand budget') from exc
    return r
