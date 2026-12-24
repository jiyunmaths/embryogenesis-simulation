"""Replay a deflation's absolute ligand losses while leaving water native."""

import math
from numbers import Real

import numpy as np

from benchmarks.coupled_lead_cavity_icm_hydraulics import CavityVolumeRestriction


TIME_TOL = 1e-10


def _amount(value):
    if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value) or value < 0.:
        raise ValueError("Source ligand withdrawal must be a finite nonnegative amount")
    return float(value)


class LigandOnlyCavityRestriction(CavityVolumeRestriction):
    """Apply the matched aspiration ledger to ligand alone."""

    def set_ligand_only_restriction(self, source_intervention):
        start = float(source_intervention["start"])
        stop = float(source_intervention["stop"])
        body = source_intervention["body"]
        source_events = source_intervention["events"]
        if body is None or len(source_events) < 2:
            raise ValueError("Ligand-only replay needs a complete source cavity ledger")

        events = []
        for index, event in enumerate(source_events):
            when, phase = float(event["t"]), event["phase"]
            expected = "branch_start" if index == 0 else "before_mechanical_refit"
            if (not math.isfinite(when) or event["body"] != body or phase != expected
                    or (events and when <= events[-1][0])):
                raise ValueError(f"Invalid source aspiration phase, order, or body at event {index}")
            events.append((when, phase, _amount(event["removed_ligand"])))
        if abs(events[0][0] - start) > TIME_TOL or abs(events[-1][0] - stop) > TIME_TOL:
            raise ValueError("Source aspiration events do not span the replay window")
        total = math.fsum(event[2] for event in events)
        if not math.isclose(total, _amount(source_intervention["removed_ligand"]), rel_tol=1e-12, abs_tol=1e-14):
            raise ValueError("Source aspiration events do not reproduce the withdrawal total")

        cap = float(source_intervention["target_water_pl"])
        super().set_cavity_restriction(cap, start, stop)
        self._ligand_only_events = tuple(events)
        self.cavity_restriction.update(
            ligand_only=True, target_kind="dominant_cavity_body_ligand_only",
            target_water_pl=None, source_target_water_pl=cap, source_body=body,
            max_cavity_volume_excess_pl=None, requested_ligand=total, applied_ligand=0.,
        )

    def _restrict_body(self, when, phase, fluid):
        summary = self.cavity_restriction
        if not summary.get("ligand_only", False):
            return super()._restrict_body(when, phase, fluid)

        index = len(summary["events"])
        if index >= len(self._ligand_only_events):
            raise ValueError(f"No source ligand withdrawal at t={when:.12g} ({phase})")
        expected_time, expected_phase, requested = self._ligand_only_events[index]
        if abs(when - expected_time) > TIME_TOL or phase != expected_phase:
            raise ValueError(
                f"Source ligand withdrawal {index} expects t={expected_time:.12g} ({expected_phase}), "
                f"got t={when:.12g} ({phase})"
            )
        if self.nb != 1 or not self.compartment or len(self.body_ligand) != 1:
            raise ValueError("Ligand-only replay needs one surviving ligand-holding body")
        if np.any(fluid[:, 1] != 0.):
            raise ValueError("Ligand-only replay requires the lead's water-only lens model")
        body = self.body_ids[0]
        if body != summary["source_body"]:
            raise ValueError(f"Source cavity {summary['source_body']} is missing at t={when:.12g} ({phase})")

        water = float(self.body_water[0])
        before = float(self.body_ligand[0])
        if not (math.isfinite(water) and water > 0. and math.isfinite(before) and before >= 0.):
            raise ValueError("Invalid cavity water or ligand inventory before replay")
        if requested > before:
            summary["failure"] = dict(t=float(when), phase=phase, body=body, source_event=index,
                                      requested_ligand=requested, available_ligand=before,
                                      shortfall_ligand=requested - before)
            raise ValueError(
                f"Insufficient lumen ligand at t={when:.12g} ({phase}, body {body}): "
                f"requested {requested:.17g}, available {before:.17g}, shortfall {requested - before:.17g}"
            )

        self.body_ligand[0] = before - requested
        after = float(self.body_ligand[0])
        water_pl = water * self.water_pl
        lens_water_pl = float(fluid[:, 0].sum()) * self.water_pl
        summary["body"] = body
        summary["applied_ligand"] += requested
        summary["removed_ligand"] += requested
        self._cavity_withdrawal_this_step += requested
        summary["max_withdrawal_ligand_residual"] = max(
            summary["max_withdrawal_ligand_residual"], abs((before - after) - requested),
        )
        summary["events"].append(dict(
            t=float(when), phase=phase, body=body, source_event=index, source_t=expected_time,
            water_before_pl=water_pl, water_after_pl=water_pl, lens_water_pl=lens_water_pl,
            total_water_after_pl=water_pl + lens_water_pl, removed_water_pl=0.,
            ligand_before=before, ligand_after=after, requested_ligand=requested,
            applied_ligand=requested, removed_ligand=requested,
        ))

    def finish(self, result, sites, affine):
        summary = self.cavity_restriction
        if summary is not None and summary.get("ligand_only", False):
            if len(summary["events"]) != len(self._ligand_only_events):
                raise ValueError("Ligand-only replay ended before applying every source withdrawal")
        return super().finish(result, sites, affine)
