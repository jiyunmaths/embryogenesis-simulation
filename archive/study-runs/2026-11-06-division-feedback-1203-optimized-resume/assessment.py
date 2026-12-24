"""Independent saved-data factorial assessment; no outcome-positive gate."""
from copy import deepcopy
from pathlib import Path
import numpy as np
from run import R, ROOT, ON_ROOT, ON_BASE, HERE, ENTRY, HISTORY, ORIGIN, END, ADDRESSES, DUE, write
from embryo.division_feedback_assays import family_measurement, interaction
from embryo.proliferation_assays import whole_generation_overlap


def main():
    p = R.read(ROOT/'protocol.json'); R.verify(p)
    assert R.sha(ROOT/'protocol.json') == R.read(ROOT/'launch.json')['protocol_sha256']
    validation = R.read(ROOT/'source-validation.json'); assert validation['passed']; R.verify(validation)
    pins = {}; measured = {}; numerical = {}; overlaps = {}; uncertainties = {}
    key = 'moran_excluding_original_sisters'
    for feedback in ('on', 'off'):
        for branch in ('no_division', 'division'):
            root = (ON_BASE if branch == 'no_division' else ON_ROOT/'division') if feedback == 'on' else ROOT/branch
            reviewed = R.read(root/'review.json'); assert reviewed['aggregate_accepted']; pins[str(root/'review.json')] = R.sha(root/'review.json')
            numerical[feedback+'_'+branch] = dict(aggregate_accepted=True,
                cell_specific_claims_qualified=reviewed['cell_specific_claims_qualified'])
            rp = R.read(root/'references/protocol.json')
            for clock in ('fine', 'refined'):
                folder = root/f'h{HISTORY}_{branch}_{clock}'; history = R.read(folder/'history.json')
                endpoint = history[-1]; entry = R.read(ENTRY/clock/'history.json')[-1]
                assert endpoint['time'] == END
                assert R.sha(folder/'history.json') == reviewed['pinned_sha256'][str(folder/'history.json')]
                pins[str(folder/'history.json')] = R.sha(folder/'history.json')
                measured.setdefault(clock, {})[feedback+'_'+branch] = family_measurement(endpoint, entry)
                if feedback == 'off':
                    result = R.read(folder/'result.json')
                    with np.load(folder/'final.npz') as checkpoint:
                        import json
                        spec = json.loads(str(checkpoint['feedback_spec']))
                        assert spec['cg'] == spec['ca'] == spec['chi'] == 0.
                    mechanical = R.read(folder/'mechanical-events.json'); new = [e for e in mechanical if e['time'] > ORIGIN]
                    assert len(new) == (32 if branch == 'division' else 0)
                    if branch == 'division':
                        assert {e['parent_address'] for e in new} == set(ADDRESSES)
                        assert all(DUE[e['parent_address']] <= e['time'] <= p['config']['cleavage_deadline'] for e in new)
                        assert result['visited_counts'] == list(range(32, 65))
                        assert set(result['required_probes']) == {'initial', 'final', 'active-early', 'active-mid', 'active-late', 'count40', 'count48', 'count56', 'count64'}
                    else: assert result['required_probes'] == ['final', 'initial'] and result['visited_counts'] == [32]
                    overlaps.setdefault(clock, {})[branch] = whole_generation_overlap(history, mechanical)
                estimates = []
                for ref in [j for j in rp['jobs'] if j['source'] == folder.name]:
                    rf = root/'references'/ref['key']; rr = R.read(rf/'result.json'); assert rr['passed']
                    assert R.sha(rf/'samples.json') == rr['files']['samples.json']
                    pins[str(rf/'result.json')] = R.sha(rf/'result.json'); pins[str(rf/'samples.json')] = R.sha(rf/'samples.json')
                    samples = R.read(rf/'samples.json'); sample = next(s for s in samples if s['time'] == END and s['ids'] == endpoint['ids'])
                    row = deepcopy(endpoint); row['paths']['2']['concentrations'] = [sample['concentrations']]
                    estimates.append(family_measurement(row, entry)[key])
                assert len(estimates) == 4
                online = measured[clock][feedback+'_'+branch][key]
                uncertainties.setdefault(clock, {})[feedback+'_'+branch] = None if online is None or None in estimates else max(abs(v-online) for v in estimates)
    resumed=R.read(ROOT/'no_division'/f'h{HISTORY}_no_division_refined'/'result.json')['continuation']
    assert resumed['overlap_checked']==[row['time'] for row in resumed['overlap_rows']]
    assert max(resumed['overlap_maximum'].values())<=p['overlap_limit']
    values = {clock: {arm: m[key] for arm, m in rows.items()} for clock, rows in measured.items()}
    effects = {clock: interaction(v) for clock, v in values.items()}
    finite = all(v is not None for rows in values.values() for v in rows.values()) and all(v is not None for rows in uncertainties.values() for v in rows.values())
    decision = 'undefined_primary_metric'; threshold = timing_error = solver_error = None; resolved = False
    if finite:
        timing_error = sum(abs(values['fine'][a]-values['refined'][a]) for a in values['fine'])
        solver_error = max(sum(v.values()) for v in uncertainties.values())
        threshold = max(p['primary']['floor'], p['primary']['uncertainty_multiplier']*max(timing_error, solver_error))
        resolved = bool(effects['fine']*effects['refined'] > 0 and min(abs(v) for v in effects.values()) > threshold)
        decision = ('feedback_increases_wave_associated_organization' if effects['refined'] > 0 else 'feedback_reduces_wave_associated_organization') if resolved else 'no_resolved_feedback_interaction'
    out = dict(execution_backend_schedule=p['backend_schedule'],
        resumed_checkpoint_time=resumed['checkpoint_time'],baseline_overlap_checked=resumed['overlap_checked'],
        baseline_overlap_maximum=resumed['overlap_maximum'],completed_off_paths_reused=1,
        prefix_extrema_reporting=p['prefix_extrema_reporting'],
        complete=True, aggregate_accepted=True, independent_histories=[HISTORY], new_histories=0,
        new_gpu_paths=4, reused_gpu_paths=4, new_cpu_references=16, reused_cpu_references=16,
        numerical_acceptance=numerical, family_measurements=measured, primary_values=values,
        primary_interaction=effects, primary_resolved=resolved, decision=decision,
        primary_threshold=threshold, conservative_timestep_uncertainty=timing_error,
        conservative_solver_uncertainty=solver_error, reference_metric_errors=uncertainties,
        formation_overlap=overlaps, inherited_prior_feedback=True, chemistry_reset=False,
        biological_identity_established=False, sorting_established=False, new_axis_established=False,
        protocol_sha256=R.sha(ROOT/'protocol.json'), source_validation_sha256=R.sha(ROOT/'source-validation.json'),
        pinned_sha256=pins, script_sha256=R.sha(__file__), completed_utc=R.now(), next_history_queued=False)
    write(ROOT/'assessment.json', out)
    print(dict(aggregate_accepted=True, primary=effects, decision=decision, histories=[HISTORY]), flush=True)


if __name__ == '__main__': main()
