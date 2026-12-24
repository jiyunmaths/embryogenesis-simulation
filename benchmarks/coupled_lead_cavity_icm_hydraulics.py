"""Volume restriction by aspiration in the lead model's water-only lens hydraulics."""

import math

import numpy as np


class CavityVolumeRestriction:
    """Mix into the lead class to drain a single established cavity over a fixed window.

    Keep native pumping and retain its native hydraulic ledger. Withdraw once at the
    opening of the window, then remove any excess above the cap after each native
    hydraulic step and before the step's mechanical refit and chemistry integration.
    The lens model has no dissolved-salt state; do not substitute an assumed amount.
    """

    cavity_restriction = None
    _cavity_withdrawal_this_step = 0.

    def set_cavity_restriction(self, target_pl=150., start=17., stop=20.):
        if self.cavity_restriction is not None:
            raise ValueError("Cavity restriction is already configured")
        if not all(map(math.isfinite, (target_pl, start, stop))) or not (target_pl > 0. and 0. <= start < stop):
            raise ValueError("Cavity restriction needs a positive volume and a finite time window")
        self.cavity_restriction = dict(
            start=float(start), stop=float(stop), target_water_pl=float(target_pl),
            target_kind="dominant_cavity_body", body=None, native_pump_active=True,
            salt_modeled=False, removed_salt_pl=None, removed_water_pl=0., removed_ligand=0.,
            max_withdrawal_water_residual_pl=0., max_withdrawal_ligand_residual=0.,
            max_cavity_volume_excess_pl=0., events=[],
        )

    def _restrict_body(self, when, phase, fluid):
        summary = self.cavity_restriction
        if self.nb != 1 or not self.compartment or len(self.body_ligand) != 1:
            raise ValueError("Cavity restriction needs one surviving ligand-holding body")
        if np.any(fluid[:, 1] != 0.):
            raise ValueError("This cavity restriction requires the lead's water-only lens model")
        body = self.body_ids[0]
        if summary["body"] is None:
            summary["body"] = body
        if body != summary["body"]:
            raise ValueError("The cavity present at the checkpoint did not persist")

        before = float(self.body_water[0])
        ligand = float(self.body_ligand[0])
        if not (math.isfinite(before) and before > 0. and math.isfinite(ligand) and ligand >= 0.):
            raise ValueError("Invalid cavity water or ligand inventory before aspiration")
        lens_water_pl = float(fluid[:, 0].sum()) * self.water_pl
        target = summary["target_water_pl"] / self.water_pl
        keep = min(before, target)
        removed_water_pl = (before - keep) * self.water_pl
        removed_ligand = ligand * ((before - keep) / before)
        self.body_water[0] = keep
        self.body_ligand[0] -= removed_ligand
        retained_water_pl = float(self.body_water[0]) * self.water_pl
        retained_ligand = float(self.body_ligand[0])

        summary["removed_water_pl"] += removed_water_pl
        summary["removed_ligand"] += removed_ligand
        self._cavity_withdrawal_this_step += removed_ligand
        summary["max_withdrawal_water_residual_pl"] = max(
            summary["max_withdrawal_water_residual_pl"],
            abs((before * self.water_pl - retained_water_pl) - removed_water_pl),
        )
        summary["max_withdrawal_ligand_residual"] = max(
            summary["max_withdrawal_ligand_residual"], abs((ligand - retained_ligand) - removed_ligand),
        )
        summary["max_cavity_volume_excess_pl"] = max(
            summary["max_cavity_volume_excess_pl"], retained_water_pl - summary["target_water_pl"],
        )
        summary["events"].append(dict(
            t=float(when), phase=phase, body=body, water_before_pl=before * self.water_pl,
            water_after_pl=retained_water_pl, lens_water_pl=lens_water_pl,
            total_water_after_pl=retained_water_pl + lens_water_pl, removed_water_pl=removed_water_pl,
            ligand_before=ligand, ligand_after=retained_ligand, removed_ligand=removed_ligand,
        ))

    def lens_step(self, t, graph, fluid, stress, supply, rho, seal, dt):
        self._cavity_withdrawal_this_step = 0.
        summary = self.cavity_restriction
        restricted = summary is not None and summary["start"] <= t < summary["stop"]
        if restricted:
            if t + dt > summary["stop"] + 1e-10:
                raise ValueError("Place the end of the cavity restriction on a mechanical step boundary")
            if summary["body"] is None:
                if abs(t - summary["start"]) > 1e-10:
                    raise ValueError("Place the start of the cavity restriction on a mechanical step boundary")
                self._restrict_body(t, "branch_start", fluid)
        out = super().lens_step(t, graph, fluid, stress, supply, rho, seal, dt)
        if restricted:
            # Native hydraulic diagnostics are measured before the external aspiration.
            # This state is used in the subsequent mechanical refit and gene integration.
            self._restrict_body(t + dt, "before_mechanical_refit", out[0])
        return out

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self._cavity_withdrawal_this_step:
            reaction = reaction.copy()
            # The native total ligand balance closes over all loss. Track the aspirated
            # part separately so downstream analysis can recover biologic clearance.
            reaction[1] += self._cavity_withdrawal_this_step
            self._cavity_withdrawal_this_step = 0.
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)

    def finish(self, result, sites, affine):
        out = super().finish(result, sites, affine)
        summary = self.cavity_restriction
        if summary is not None:
            final_water_pl = float(out["snapshots"][-1]["water"]) * self.water_pl
            native_loss_pl = (float(self.released_at_remap[0]) + self.lens_dropped) * self.water_pl
            native_change_pl = float(self.lens_ledger["volume_change"]) * self.water_pl
            # Initial fluid inventory in the lead trajectory is zero. Include discarded
            # native fragments and externally withdrawn fluid in the independent balance.
            summary.update(
                water_balance_error_pl=final_water_pl + native_loss_pl + summary["removed_water_pl"] - native_change_pl,
                max_ligand_residual=float(out["max_ligand_error"]),
                max_water_salt_residual=float(max(map(abs, out["water_salt_error"]))),
            )
        out["cavity_restriction"] = summary
        return out
