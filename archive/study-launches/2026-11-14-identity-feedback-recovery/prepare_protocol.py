"""Prepare the fixed two-question protocol from qualified parent inputs."""
import hashlib
import json
from pathlib import Path

REPO=Path(__file__).resolve().parents[3]
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def main():
    old=json.loads((REPO/'docs/communication_identity_protocol.json').read_text())
    end=json.loads((REPO/'docs/endogenous_identity_protocol.json').read_text())
    cfg={key:old[key] for key in ['parameters','ligand_parameters','initial_cell','common_signal']}
    refs={}
    for label,folder,extra in [
        ('fresh','fresh-identity-v1',['formation.npz','initial.npz']),
        ('endogenous','endogenous-identity-v1',['initial.npz']),
        ('communication','communication-identity-v1',['formation/common.npz','formation/result.json',
            'formation/reference-shared-BDF.npz','formation/reference-shared-Radau.npz'])]:
        root=BASE/folder
        names=['registration.json','result.json','independent_audit.json','verification.json','manifest.json',*extra]
        refs[label]=dict(root=str(root),hashes={name:sha(root/name) for name in names})
    history=dict(old['formation'])
    history.pop('contexts');history.pop('root_reference')
    history.update(roles=['donor_closed_shared','self_replay','cross_replay'],
        permutation=[i^1 for i in range(24)],pair_ids=[i//2 for i in range(24)],
        pair_clusters=12)
    recovery={k:end[k] for k in ['cells','populations','workers','solvers','primary_solver',
        'duration','division_times','division_fractions','amount_fractions','rewire_start',
        'rewire_end','permutation','sample_interval','readout_window','diffusivity']}
    recovery.update(contexts=['restore_birth','restore_no_birth','maintain_birth',
        'maintain_no_birth','native_birth','native_no_birth'],
        segments=[100.,125.,200.],readout_times=[100.,150.,200.],
        prechallenge_window=[65.,75.],prefix_time=100.,second_birth=125.,
        maximum_case_paths=576,maximum_segments=1152,
        prefix_eligible_G_preparations=[1,6,8,10,16,17,23],
        prefix_eligible_G_families=8,prefix_eligible_N_preparations=[],
        primary_effect_units='prefix_eligible_preparations')
    hlimits=dict(old['formation_limits'])
    hlimits.update(pair_effect_decision_disagreements=0,self_replay=1e-11,
                   donor_signal_mapping=1e-12)
    rlimits=dict(end['limits'])
    rlimits.update(parent_path=1e-6,parent_window=1e-6,
                   paired_effect_decision_disagreements=0,checkpoint_equality=0.)
    cfg.update(version='identity-feedback-recovery-v1',date='2026-11-14',
        question='Does a cross-preparation temporal signal suffice for formation, and do contact restoration and a second birth independently change recovery after a local challenge?',
        scope='Two fixed tests reuse all24 qualified chemical preparations. Formation comparisons have12 independent pair clusters; recovery contrasts retain24 preparation units. No new zygote history, fitted kinetics, transport tuning or physical movement.',
        references=refs,history_replay=history,recovery=recovery,
        history_replay_limits=hlimits,recovery_limits=rlimits,
        resources=dict(workers=4,threads_per_worker=1,address_space_per_worker_gib=8),
        readouts=dict(
          formation='Unchanged strictN/G normalized bands and opposing>=2N+>=2G at windows100/150/200; all24receivers, allC/Other and bothstepdifferences retained. CommonS0 is reused from immutable communication parent. Newlycomputed donor/self are validation only.',
          replay='At each pre-update EM state, donor pool reads its own cells; recipientpi reads donorpi^1. Both directions occur within each fixed pair. Physical receiver ligand secretion/decay/shareddynamics continue, but reception is donor-driven. Same recipient rawPCG64/bridge draws in own and cross arms; state-dependent amplitudes can differ. No sampled-waveform interpolation.',
          formation_effects='Primarycross_replay-minus-closed_shared, secondarycross_replay-minus-common. Reportpairedmeans and SE of12pair-clustermeans, full24recipientIDs and cellprofiles. Resolvedoperationally if absdifference>=.25 and>2pairclusterSE, samedirection/decision acrosssteps. Not significance/equivalence or24 independent crossed outcomes.',
          recovery_risk='Freeze fromprefixonly: stableformationN/G; ALLnative descendants strictoriginal in65to75window and at100; EVERYchallenged descendant GN RMS displacement>=.01fromnativeat100; ANYchallenged descendant losesoriginalstrictbandat100. All-loss issecondary. No selection byfuture sham survival or knownfourrecoveries. List allorigins andexclusions.',
          recovery='At150and200 everydescendant inoriginalstrictband; stricterreturn also requires matchednativebirth/no-birth sham originalband and maxdescendant normalizedGNRE RMS<=.01. Reportbandrecovery, proximity, late-shamfailure and regenerationseparately. ReturndoesNOTrequireprofile retentionduringchallengeat100.',
          regeneration='Subtract inherited production counters to measure actualnewdominantmarkeramounts after100 and125; require>=10correspondingcheckpointactualmarkeramounts for registeredregeneratedreturn. Birth125allocates measurement origins with the unchanged amount law. No counterreset.',
          recovery_effects='PrimaryGpreparationflag: ALLprefixeligibleGfamiliesregeneratedreturn. Primary mechanistic effects use the fixed7PREFIX-ELIGIBLE preparationunits(8familiesnested); all24unconditionalcounts/effects aresecondary with emptyriskfalseandexpliciteligibility. NoeligibleNpreparation means N recovery effect is not estimable, not zero. Compare restoration-minus-maintenance separatelybybirth, birthminusnobirth separatelybyrestoration, andrestoration×birthinteraction. PairedSE overactual7riskpreps, absdifference>=.25 and>2SE,agreementacrossbothsourceclocks/solvers; not significance/equivalence. Eligibility was source-only measured before new restoration/birth interventions and is not selected from future recoverers.',
          limitations='Signalreplay uses an independently generated realized input, not closed receiver support; selfreplay follows uniqueness. Birth changes partition, capacity and transport together. Rewiring is adjacency, not physical motion. No biological identity or new independent history claim.'),
        forecasts=dict(
          formation='Crossed shared waveforms may retain formation if a population-generated temporal cue suffices; exactcounts and effect unknown. A deficit versus closedsharing would support recipient-specific feedback/noise-input alignment in this fixed protocol. A match would show closedrecipientfeedback unnecessary under these supplied waveforms, not universal communicationindependence. Donor/self/common matches are numerical forecasts, not new scientific outcomes.',
          recovery='Previous4/8lateGreturns followed restoration100 andbirth125; source evidence doesnotseparatethem. Directionandinteraction unknown. Maintainedrewiringmayallow delayedrecovery, andbirthmayhelp orhinder. Source-only prefix riskset is8Gfamiliesin7preps,N0; discovered before new suffixes. All24 prevalence remains visible; conditional7-preparation effect is the mechanistic estimand.'),
        stopping='Complete and assess these two bounded comparisons before designing authorized growing-population challenge and robustness studies. No additional dose, seed, waveform permutation, diffusion, kinetic or horizon rescue afteroutcomes. Ifone stage fails, preserveit andassessotherindependently fromqualifiedparents. Freeze scientificsource/precheck beforeproduction; independent saved-state reconstruction and falsified-count detection before claims.')
    target=REPO/'docs/identity_feedback_recovery_protocol.json'
    if target.exists():raise FileExistsError(target)
    target.write_text(json.dumps(cfg,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(protocol=str(target),reference_manifest_hashes={k:v['hashes']['manifest.json'] for k,v in refs.items()})))


if __name__=='__main__':main()
