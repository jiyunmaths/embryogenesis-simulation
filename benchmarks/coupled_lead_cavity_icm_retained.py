"""A matched cavity-volume restriction that can retain aspirated ligand."""

from benchmarks.coupled_lead_cavity_icm_hydraulics import CavityVolumeRestriction


class RetainedLigandCavityRestriction(CavityVolumeRestriction):
    """Keep the native volume cap and optionally remove water without ligand."""

    def set_cavity_restriction(self, target_pl=150., start=17., stop=20., *, retain_ligand=False):
        super().set_cavity_restriction(target_pl, start, stop)
        if retain_ligand:
            self.cavity_restriction["retain_ligand"] = True

    def _restrict_body(self, when, phase, fluid):
        summary = self.cavity_restriction
        if not summary.get("retain_ligand", False):
            return super()._restrict_body(when, phase, fluid)

        prior_removed = summary["removed_ligand"]
        prior_residual = summary["max_withdrawal_ligand_residual"]
        prior_withdrawal = self._cavity_withdrawal_this_step
        super()._restrict_body(when, phase, fluid)

        # Restore the exact pre-event amount before the native model next uses it.
        # Adding the computed removal back could round to a different amount.
        event = summary["events"][-1]
        self.body_ligand[0] = event["ligand_before"]
        event.update(ligand_after=event["ligand_before"], removed_ligand=0.)
        summary["removed_ligand"] = prior_removed
        summary["max_withdrawal_ligand_residual"] = prior_residual
        self._cavity_withdrawal_this_step = prior_withdrawal
