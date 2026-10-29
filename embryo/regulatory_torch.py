"""Float64 conservative N/G/F amounts on one extracellular site per cell.

The equations match AmountRegulatoryNetwork. SSP-RK2 uses a loss-rate positivity
bound and retained addition corrections. No clipping, fate labels or mechanics
feedback. Torch runs the same small-array kernel on CPU or CUDA.
"""
import math
import numpy as np
import torch

from .compensated_chemistry import torch_add


def positive(x, label):
    if not bool(torch.isfinite(x).all() & (x > 0).all()):
        raise FloatingPointError(label+' must remain finite and positive; no clipping')


class TorchAmountNetwork:
    def __init__(self, volumes, conductance, secretion, uptake, config):
        self.v, self.g, self.q, self.u = volumes, conductance, secretion, uptake
        self.n = len(volumes)
        for value, shape in ((volumes, (self.n,)), (conductance, (self.n, self.n)),
                             (secretion, (self.n,)), (uptake, (self.n,))):
            if value.dtype != torch.float64 or value.device != volumes.device or tuple(value.shape) != shape:
                raise ValueError('Matching float64 geometry, capacities and devices required')
            if not bool(torch.isfinite(value).all() & (value >= 0).all()):
                raise ValueError('Finite nonnegative geometry/capacities required')
        positive(volumes, 'Volumes')
        if not torch.allclose(conductance, conductance.T, atol=1e-12, rtol=1e-12) or bool(conductance.diagonal().any()):
            raise ValueError('Symmetric zero-diagonal conductances required')
        self.c = {k: float(config[k]) for k in ('eta', 'theta', 'alpha', 'K', 'tau_g', 'tau_f', 'length_squared')}
        c = self.c
        if (not all(math.isfinite(x) for x in c.values()) or
                min(c[k] for k in ('eta', 'alpha', 'K', 'tau_g', 'tau_f')) <= 0 or
                not 0 <= c['theta'] <= 1 or c['length_squared'] < 0):
            raise ValueError('Invalid regulatory parameters')
        self.E = c['eta']*volumes
        self.scale = torch.stack((volumes, volumes, self.E))
        self.laplacian = torch.diag(conductance.sum(1))-conductance
        self.loss = max(1., 1/c['tau_g'], float(((c['theta'] + uptake/self.E +
                         c['length_squared']*conductance.sum(1)/self.E)/c['tau_f']).max()))

    def rhs_and_budget(self, amounts):
        N, G, F = (amounts/self.scale).unbind(-2)
        c = self.c
        production = self.q*N/c['tau_f']
        bulk = c['theta']*self.E*F/c['tau_f']
        uptake = self.u*F/c['tau_f']
        dN = self.v*(c['alpha']/(1+(F*G/c['K']**2).square())-N)
        dG = self.v*(F/(1+N.square())-G)/c['tau_g']
        dQ = production-bulk-uptake-c['length_squared']*(F@self.laplacian.T)/c['tau_f']
        return torch.stack((dN, dG, dQ), -2), torch.stack(
            (production.sum(-1), bulk.sum(-1), uptake.sum(-1)), -1)

    def advance(self, amounts, correction, dt):
        if (not math.isfinite(dt) or dt <= 0 or amounts.shape != correction.shape or
                amounts.shape[-2:] != (3, self.n) or amounts.dtype != torch.float64 or
                correction.dtype != torch.float64 or amounts.device != self.v.device or
                correction.device != amounts.device):
            raise ValueError('Positive timestep and matching float64 amount/correction arrays required')
        positive(amounts, 'Initial amounts')
        if not bool(torch.isfinite(correction).all()):
            raise FloatingPointError('Nonfinite amount correction')
        count = max(1, math.ceil(dt*self.loss/.2))
        h = dt/count
        budget = torch.zeros((*amounts.shape[:-2], 3), dtype=amounts.dtype, device=amounts.device)
        budget_error = torch.zeros_like(budget)
        for _ in range(count):
            first_rhs, first_budget = self.rhs_and_budget(amounts)
            first = amounts+h*first_rhs
            positive(first, 'First Euler stage')
            second_rhs, second_budget = self.rhs_and_budget(first)
            positive(first+h*second_rhs, 'Second Euler stage')
            amounts, correction = torch_add(amounts, correction, (.5*h)*(first_rhs+second_rhs))
            budget, budget_error = torch_add(budget, budget_error, (.5*h)*(first_budget+second_budget))
            positive(amounts, 'Updated amounts')
        return amounts, correction, budget, count


def division_transfer(event, device):
    """Build the realized event map; no future lineage or daughter data required."""
    before, after, children = event['ids_before'], event['ids_after'], event['children']
    parent = event['parent']
    fraction = float(event['actual_fraction'])
    if (len(set(before)) != len(before) or len(set(after)) != len(after) or
            parent not in before or len(children) != 2 or set(children) & set(before) or
            set(after) != (set(before)-{parent}) | set(children) or not 0 < fraction < 1):
        raise ValueError('Invalid realized binary division')
    T = torch.zeros((len(after), len(before)), dtype=torch.float64, device=device)
    for i, cell in enumerate(before):
        if cell == parent:
            T[after.index(children[0]), i] = fraction
            T[after.index(children[1]), i] = 1-fraction
        else:
            T[after.index(cell), i] = 1.
    return T


class OnlineRegulatoryState:
    """Advance parallel chemical preparations as each new geometry arrives.

    Two paths (one/two geometry substeps) share mechanics; all arrays stay on
    the chosen Torch device. Future daughter fractions are never consulted.
    """
    def __init__(self, time, ids, volumes, conductance, concentrations, config):
        self.time, self.ids = float(time), list(ids)
        self.v, self.g, self.c = volumes.clone(), conductance.clone(), dict(config)
        self.q = config['eta']*volumes.clone()
        self.u = (1-config['theta'])*self.q
        model = self.model(self.v, self.g)
        if concentrations.ndim != 3 or concentrations.shape[-2:] != (3, len(ids)):
            raise ValueError('Batched N/G/F preparations required')
        positive(concentrations, 'Preparations')
        self.amounts = {k: concentrations.clone()*model.scale for k in (1, 2)}
        self.corrections = {k: torch.zeros_like(x) for k, x in self.amounts.items()}
        self.budgets = {k: torch.zeros((len(concentrations), 3), dtype=torch.float64, device=volumes.device) for k in (1, 2)}
        self.budget_corrections = {k: torch.zeros_like(x) for k, x in self.budgets.items()}
        self.initial_ligand = self.amounts[1][:, 2].sum(-1).clone()
        self.max_budget_error = self.max_event_error = self.max_birth_log = self.max_volume_adjustment = 0.
        self.max_substeps = 0
        self.events = []

    def model(self, volumes, conductance):
        return TorchAmountNetwork(volumes, conductance, self.q, self.u, self.c)

    def advance_to(self, time, volumes, conductance):
        dt = float(time)-self.time
        if dt < -1e-12:
            raise ValueError('Online geometry cannot run backwards')
        if volumes.shape != self.v.shape or conductance.shape != self.g.shape:
            raise ValueError('Changing cell count requires an explicit division')
        if dt > 1e-12:
            for parts in (1, 2):
                for j in range(parts):
                    weight = (j+.5)/parts
                    model = self.model((1-weight)*self.v+weight*volumes, (1-weight)*self.g+weight*conductance)
                    a, e, budget, count = model.advance(self.amounts[parts], self.corrections[parts], dt/parts)
                    self.amounts[parts], self.corrections[parts] = a, e
                    self.budgets[parts], self.budget_corrections[parts] = torch_add(
                        self.budgets[parts], self.budget_corrections[parts], budget)
                    self.max_substeps = max(self.max_substeps, count)
        self.time, self.v, self.g = float(time), volumes.clone(), conductance.clone()
        self.audit()

    def concentrations(self, parts):
        return self.amounts[parts]/torch.stack((self.v, self.v, self.c['eta']*self.v))

    def audit(self):
        for k, a in self.amounts.items():
            production, bulk, uptake = self.budgets[k].unbind(-1)
            residual = a[:, 2].sum(-1)-self.initial_ligand-production+bulk+uptake
            scale = torch.maximum(torch.ones_like(production), torch.maximum(
                self.initial_ligand.abs(), torch.maximum(production.abs(), bulk.abs()+uptake.abs())))
            self.max_budget_error = max(self.max_budget_error, float((residual.abs()/scale).max()))
            positive(a, 'Online amounts')
        if self.max_budget_error > 1e-10:
            raise FloatingPointError('Online ligand source/loss accounting failed')

    def divide(self, event, volumes, conductance):
        if event['ids_before'] != self.ids or abs(event['time']-self.time) > 1e-10:
            raise ValueError('Division must follow integration to its pre-event geometry')
        T = division_transfer(event, self.v.device)
        expected_v = T@self.v
        adjustment = float((expected_v/volumes-1).abs().max())
        self.max_volume_adjustment = max(self.max_volume_adjustment, adjustment)
        if adjustment > 1e-7:
            raise FloatingPointError('Abscission changes volume beyond the registered bound')
        record = dict(time=self.time, parent=event['parent'], ids_before=self.ids.copy(),
                      ids_after=event['ids_after'], transfer=T.cpu().tolist(), paths={})
        before_q, before_u = self.q, self.u
        self.q, self.u = T@self.q, T@self.u
        for k, a in self.amounts.items():
            before_y = self.concentrations(k)
            after = a@T.T
            correction = self.corrections[k]@T.T
            error = float(((after.sum(-1)-a.sum(-1)).abs()/a.sum(-1).abs().clamp_min(1)).max())
            self.max_event_error = max(self.max_event_error, error)
            scale = torch.stack((volumes, volumes, self.c['eta']*volumes))
            predicted = before_y@(T > 0).double().T
            birth = float(torch.log((after/scale)/predicted).abs().max())
            self.max_birth_log = max(self.max_birth_log, birth)
            record['paths'][str(k)] = dict(before=a.cpu().tolist(), after=after.cpu().tolist(),
                correction_before=self.corrections[k].cpu().tolist(), correction_after=correction.cpu().tolist())
            self.amounts[k], self.corrections[k] = after, correction
        record.update(q_before=before_q.cpu().tolist(), q_after=self.q.cpu().tolist(),
                      u_before=before_u.cpu().tolist(), u_after=self.u.cpu().tolist(),
                      volumes_before=self.v.cpu().tolist(), volumes_after=volumes.cpu().tolist())
        self.ids, self.v, self.g = list(event['ids_after']), volumes.clone(), conductance.clone()
        self.events.append(record)
        if self.max_event_error > 1e-10 or self.max_birth_log > 1e-7:
            raise FloatingPointError('Conservative birth accounting failed')
        self.audit()
