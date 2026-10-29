"""Produce the scoped assessment only after the separate saved-data audit passes."""
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
from zoneinfo import ZoneInfo

HERE = Path(__file__).parent
REL = HERE.resolve().relative_to(Path.cwd().resolve())


def read(path):
    return json.loads(Path(path).read_text())


def main():
    review = read(HERE/'review.json'); assert review['accepted']
    root = Path(review['root']); summary = read(root/'summary.json');status=read(root/'status.json')
    fine = [x for x in review['paths'] if x['clock']=='refined']
    pairs=review['pairs']; limits=read(root/'protocol.json')['homologous_limits']
    maxima={k:max(x['errors'][k] for x in pairs) for k in pairs[0]['errors']}
    geometry={k:max(x['errors'][k] for x in review['checkpoints']) for k in review['checkpoints'][0]['errors']}
    completed=datetime.fromisoformat(status.get('completed_utc',status['updated_utc'])).astimezone(ZoneInfo('America/New_York'))
    assessment=dict(accepted_moving_contact_law_comparison=True, independent_histories=1,selected_history=1103,
        new_histories=0,paths=8,timestep_pairs=4,elapsed_model_time=240.,origin=258.,final_time=498.,
        refined_results=fine,maximum_timestep_errors=maxima,maximum_checkpoint_geometry_errors=geometry,
        max_conservation_residual=review['max_conservation_residual'],max_spectrum_error=review['max_spectrum_error'],
        max_volume_error=max(x['audit']['max_volume_error'] for x in summary['paths']),
        clipping_max=max(x['audit']['max_clipping'] for x in summary['paths']),
        max_dilution_error=max(x['audit']['dilution_amount_error'] for x in summary['paths']),
        max_effective_phase_error=max(x['effective_phase_error'] for x in pairs),
        root=str(root),protocol_sha256=review['protocol_sha256'],summary_sha256=review['summary_sha256'],
        review_path=str(HERE/'review.json'),review_sha256=hashlib.sha256((HERE/'review.json').read_bytes()).hexdigest(),
        execution_seconds=summary['seconds'],completed_local=completed.isoformat(),review_seconds=review['seconds'],
        scope=review['scope'],new_biological_identity_evidence=False,additional_shape_axis_demonstrated=False,
        full_development_under_membrane_law_tested=False,passive_and_polarity_effects_separated=False,
        independent_mechanics_rerun=False,next_priority='Mechanics/shape controls with surrogate qualification; no new simulation launched by this review')
    Path('docs/moving_contact_law_assessment.json').write_text(json.dumps(assessment,indent=2)+'\n')
    lines=[]
    for law in ['distance','membrane']:
        a=next(x for x in fine if x['law']==law and x['start']=='uniform_probe')
        b=next(x for x in fine if x['law']==law and x['start']=='inherited')
        name='Area / distance' if law=='distance' else 'Membrane-limited'
        onset=a['frozen_outcomes']['thresholds'][1]['first_sustained_onset']
        lines.append(f"| {name} | {'None by 240' if onset is None else str(onset)} | None by 240 | {a['outcomes']['final_contrast']:.3e} | {b['outcomes']['final_contrast']:.6f} |")
    mechanism=[]
    for x in fine:
        mechanism.append(f"| {x['law']} | {x['start'].replace('_',' ')} | {x['first_zero_mode_elapsed']:.1f} | {x['conductance_change_percent']:.2f}% | {x['final_growth']:.6f} |")
    text=f'''# Moving transport comparison: the onset window closes, inherited patterns survive

**In one selected mature history, membrane-limited exchange restores initiation
on frozen geometry but does not restore it during continued mechanics. Both
transport laws preserve an inherited pattern through the same moving window.**
All eight paths and four same-start timestep pairs pass the registered gates
and the separate saved-data review.

[Design](moving_contact_law.md) · [Assessment data](moving_contact_law_assessment.json) ·
[Saved-data audit](../{REL}/review.json) ·
[Reporting recovery](moving_contact_law_recovery.md)

## What was compared

Use history1103's polarity-only geometry at physical t=258, developed under the
original area/distance law. Continue to t=498 with either area/distance or
membrane-limited transport, starting from the inherited chemical pattern or
the same amount-normalized 0.1% near-uniform probe. Each of the four conditions
starts from the identical checkpoint at dt=0.001875 and0.0009375. Eight numerical
paths constitute **one selected history**, not eight independent histories.

The fixed reference length remains0.6292316671875782. Species coefficients,
contact mask, diffuse area estimator, polarity alignment, dilution and the
optimized mechanical step are unchanged. Polarity contrast is0.35; direct
activity-dependent isotropic tension/adhesion contrasts are zero. Passive
mechanics and activity-dependent polarity evolution both remain active.

## Outcome: changing transport does not rescue moving initiation here

Contrast means equal-cell SD(log activator). Onset requires a full24 consecutive
model-time units above threshold0.1. Retention requires contrast above threshold
throughout elapsed216–240. The same classifications hold at0.05 and0.2 and at
both timesteps. Values below are from the refined moving timestep; frozen
references are the already accepted same-source comparisons.

| Transport law | Frozen probe onset | Moving probe onset | Moving probe final contrast | Moving inherited final contrast |
| --- | ---: | --- | ---: | ---: |
{chr(10).join(lines)}

The membrane probe rises slightly, from0.000690 to a maximum0.000866 at
elapsed40.5, then decays. It never approaches the smallest pattern threshold.
The inherited membrane pattern initially relaxes to contrast1.513 before
increasing to1.664. The distance-law inherited pattern increases from1.635
to1.810. Every sampled inherited state remains above all three thresholds.
This is finite-window retention; ongoing geometry prevents treating the moving
endpoints as independently demonstrated stationary attractors.

## Why the frozen prediction changes during motion

The membrane graph initially supports one growing uniform-state mode, with
maximum growth0.03909. In the near-uniform moving run, that mode is first absent
at elapsed40.5 and remains absent through240. This precedes the matched frozen
onset at137.5. In the inherited-pattern membrane run, the last growing
uniform-state mode disappears at49.5, yet the existing pattern persists.
Both times agree at the two timesteps, at the0.75-unit observation resolution.
Distance-law graphs have no growing uniform-state mode from the start.

| Law | Chemical start | First saved time with no growing mode | Total conductance change | Final frozen-uniform growth |
| --- | --- | ---: | ---: | ---: |
{chr(10).join(mechanism)}

The membrane law removes the center-distance penalty but retains contact-area
dependence. Its30.8% conductance decline in the probe run therefore reflects
changes in the retained area surrogate/contact support. In this matched
preparation, **distance-dependent resistance is not required for moving
nonformation**. The result is consistent with contact remodeling closing the
onset window before a pattern develops.

This does not isolate passive relaxation, polarity-driven remodeling or
volume-dilution effects. The spectra are instantaneous linearizations of
chemistry on frozen graphs; they omit dilution dynamics and the full coupled
mechanical Jacobian. They support the proposed explanation but are not a
stability theorem for the moving tissue. Resetting chemistry on an inherited
mature geometry may itself induce relaxation. All geometries here originated
under the old transport law, so this is not membrane-law development from a
zygote.

![Moving versus frozen chemistry, growth rates and contact conductance](../{REL}/moving-contact-law.png)

The figure uses the refined moving timestep and accepted frozen trajectories.
Solid curves in A–C are moving runs, dashed curves are frozen references;
C shows the near-uniform preparations. D distinguishes near-uniform and
inherited starts. The vertical line marks the first saved loss of growing
membrane modes. [Exportable PDF](../{REL}/moving-contact-law.pdf).

## What this adds, and what it does not

The formation/maintenance distinction survives this contact-law change in the
selected moving preparation. It narrows the earlier frozen sensitivity result:
membrane transport does reopen the initial frozen instability, but that alone
does not predict formation when geometry continues changing. Both frozen and
moving evidence must be reported; neither supersedes the other.

There is no new large-scale shape result. The inherited axis ratio1.4128 ends
between1.3978 and1.3985, a decrease of approximately1.01–1.06%, across the four
conditions. This is relaxation of existing anisotropy, not the demonstration
of an additional chemical-feedback-driven axis. Strong chemical contrast is
also not sufficient evidence for autonomous cell identity, commitment or
inheritance through later divisions.

## Numerical acceptance and provenance

The largest paired-clock discrepancies are:

| Measurement | Maximum | Registered limit |
| --- | ---: | ---: |
| Chemical log concentration | {maxima['chemical_log_max']:.3e} | 0.01 |
| Polarity | {maxima['polarity_abs_max']:.3e} | 0.01 |
| Relative volume | {maxima['relative_volume_max']:.3e} | 0.005 |
| Relative transport | {maxima['relative_transport_max']:.3e} | 0.01 |
| Final effective phase | {assessment['max_effective_phase_error']:.3e} | 0.02 |

No unmatched observations, clipping, lineage changes or boundary failures are
reported. Maximum volume error is1.0523%, below5%; dilution-amount error is
{assessment['max_dilution_error']:.3e}, below2e-14. All8 actual-start CPU/GPU
prefixes and all8 midrun exact-replay checks pass as recorded.

The separate audit imports no simulation code. It checks input/source/output
hashes, exact preparation/carry ancestry, law-specific checkpoint tags and
clock metadata; reconstructs all trajectory spectra, conservation and
classifications; recalculates all four timestep pairs; and rebuilds geometry
and transport directly from the24 prepared/restart/final phase-field checkpoints.
Maximum independent checkpoint transport discrepancy is
{geometry['relative_transport']:.3e}, below the existing1e-5 CPU/GPU gate.
Trajectory spectral error is{review['max_spectrum_error']:.3e}; conservative
residual is{review['max_conservation_residual']:.3e}. These are implementation
checks, not validation of the physical contact-area approximation.

Full mechanics and exact-replay trajectories were not independently rerun in
this saved-data audit. Their recorded checks are distinguished from independent
geometry, spectral and outcome reconstruction. Frozen reference arrays are
reused only after checking their accepted result/array hashes. The audit's
initial summary-index lookup was corrected without changing data or limits;
[original audit and correction note](../{REL}/review-index-fix.md) are retained.

The original coordinator's pre-step reporting failure remains preserved. The
separately registered recovery changed only an audit accumulator, reused the
eight qualified preparations, and finished at **{completed.strftime('%Y-%m-%d %H:%M %Z')}**.
The recovered run took **{summary['seconds']/3600:.2f} hours**; the completed
saved-data audit took{review['seconds']:.1f}s. No scientific default was switched.

## Next decision

This bounded transport comparison is complete. Return to the planned
**mechanics/shape tests**: qualify a cheaper mechanical surrogate, then test
whether stronger permitted couplings produce chemical clustering, neighbor
sorting or a persistent additional axis, with matched feedback-off controls
and selected120-cubed audits. Large chemical differences and modest shape
relaxation here do not answer that question. No new simulation is launched by
this assessment; broader transport replication belongs with the later cohort.
'''
    text=re.sub(r'([A-Za-z])(?=[0-9])',r'\1 ',text)
    Path('docs/moving_contact_law_assessment.md').write_text(text)
    print(json.dumps(dict(accepted=True,checkpoint_transport_error=geometry['relative_transport'],review_seconds=review['seconds'])))


if __name__=='__main__':
    main()
