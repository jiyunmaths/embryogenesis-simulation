"""Energy-accounting timestep control for the unchanged free-vertex mechanics.

The compiled sibling supplies exactly the existing physical forces, volume
constraints, friction and physical-step guards. This subclass adds a local
energy-budget acceptance test; a rejected trial halves its actual timestep.
It changes temporal discretization only, never vertices by shape projection,
force formulas, clipping, tolerances in the scientific panel or fast-math.

The import cache fingerprints both the compiled sibling and its transitive
physical reference by path and content. This provenance safeguard changes no
mechanical equations or timestep-control rules; archived studies stay frozen.
"""
from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path
import sys

import numpy as np

_FAST_PATH = Path(__file__).with_name('vertex_mechanics_fast.py').resolve()
_FAST_SHA256 = hashlib.sha256(_FAST_PATH.read_bytes()).hexdigest()
_REFERENCE_PATH = Path(__file__).with_name('vertex_doublet.py').resolve()
_REFERENCE_SHA256 = hashlib.sha256(_REFERENCE_PATH.read_bytes()).hexdigest()
# The compiled wrapper inherits its physical class from this transitive
# sibling. A reference-only edit must invalidate the outer wrapper cache too.
_NAME = '_vertex_mechanics_budgeted_fast_'+hashlib.sha256(
    '\0'.join((str(_FAST_PATH), _FAST_SHA256,
               str(_REFERENCE_PATH), _REFERENCE_SHA256)).encode()).hexdigest()
if _NAME not in sys.modules:
    _spec = importlib.util.spec_from_file_location(_NAME, _FAST_PATH)
    _fast = importlib.util.module_from_spec(_spec)
    sys.modules[_NAME] = _fast
    _spec.loader.exec_module(_fast)
else:
    _fast = sys.modules[_NAME]

_reference = _fast._reference
VertexIntegrationError = _reference.VertexIntegrationError


class VertexDoublet(_fast.VertexDoublet):
    """The same mechanics with a prospective one-percent local budget guard."""

    energy_accounting_fraction = .01
    maximum_budget_halvings = 12

    @staticmethod
    def _attempts(records, requested_dt, next_cap, budget_halvings):
        # The inherited integrator serializes a common attempt schema. Keep
        # unchecked physical rejections and budget-checked trials compatible.
        return [dict(attempt, original_requested_dt=requested_dt,
            inner_requested_dt=next_cap, budget_halvings=budget_halvings,
            physical_step_accepted=bool(attempt['accepted']),
            energy_accounting_checked=False, energy_accounting_loss=-1.,
            energy_accounting_prediction=-1., energy_accounting_defect=-1.,
            energy_accounting_tolerance=-1., energy_accounting_roundoff=-1.)
            for attempt in records]

    def step(self, vertices, dt):
        requested_dt = _reference._positive(dt, 'dt')
        next_cap = requested_dt
        attempts = []
        for budget_halvings in range(self.maximum_budget_halvings+1):
            try:
                candidate, record = super().step(vertices, next_cap)
            except _reference._VertexStepError as error:
                # Physical guards already exhausted their own declared search.
                # Do not hide that failure with another outer retry.
                attempts.extend(self._attempts(error.attempts, requested_dt, next_cap, budget_halvings))
                raise _reference._VertexStepError(str(error), attempts) from error
            trial_attempts = self._attempts(record['attempts'], requested_dt, next_cap, budget_halvings)
            loss = record['energy_before']-record['energy_after']
            predicted = record['accepted_dt']*record['dissipation_rate']
            defect = abs(loss-predicted)
            roundoff = 128*np.finfo(float).eps*max(1., abs(record['energy_before']))
            tolerance = self.energy_accounting_fraction*max(abs(loss), abs(predicted))+roundoff
            accepted = defect <= tolerance
            trial_attempts[-1].update(accepted=accepted,
                physical_step_accepted=True, energy_accounting_checked=True,
                energy_accounting_loss=loss, energy_accounting_prediction=predicted,
                energy_accounting_defect=defect, energy_accounting_tolerance=tolerance,
                energy_accounting_roundoff=roundoff)
            if not accepted:
                trial_attempts[-1]['reason'] = 'energy_accounting'
            attempts.extend(trial_attempts)
            if accepted:
                record = dict(record)
                record.update(requested_dt=requested_dt, backtracks=sum(not a['accepted'] for a in attempts),
                    budget_halvings=budget_halvings, attempts=attempts,
                    energy_accounting_loss=loss, energy_accounting_prediction=predicted,
                    energy_accounting_defect=defect, energy_accounting_tolerance=tolerance,
                    energy_accounting_roundoff=roundoff,
                    energy_accounting_fraction=self.energy_accounting_fraction)
                return candidate, record
            next_cap = record['accepted_dt']/2
        raise _reference._VertexStepError(
            'constrained vertex step exhausted energy-accounting halvings', attempts)
