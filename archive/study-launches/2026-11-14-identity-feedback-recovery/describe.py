"""Extract qualified saved counts and measurements; no model import or solves.

This helper writes only the local launch archive. It does not classify new
trajectories, select thresholds or add interpretations to the audited results.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np


ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-feedback-recovery-v1')
ARCHIVE=Path(__file__).resolve().parent
INPUTS=['registration.json','result.json','independent_audit.json','verification.json',
        'history_replay/result.json','history_replay/anchors.json','recovery/result.json']
FLAGS=['own_band_late','native_sham_late','proximity','return_to_native',
       'regeneration100','regeneration125','regenerated_return','eligible_band_recovery',
       'eligible_return','eligible_regenerated_return','late_sham_failure','retained_through_challenge']


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):digest.update(block)
    return digest.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def require(condition,message):
    if not condition:raise ValueError(message)


def stats(values):
    values=np.asarray(values,float)
    require(np.isfinite(values).all(),'Nonfinite qualified saved measurement')
    return dict(n=int(values.size),minimum=float(values.min()) if values.size else None,
        median=float(np.median(values)) if values.size else None,
        maximum=float(values.max()) if values.size else None)


def validate_inputs(root,archive,saved):
    result,audit,verification=[saved[name] for name in INPUTS[1:4]]
    require(result['complete'] and result['numerical_pass'] and audit['qualified']
            and verification['passed'],'Complete independently qualified and verified results required')
    require(sha(root/'verification.json')==sha(archive/'verification.json'),
            'Archived and study verification receipts differ')
    hashes={name:sha(root/name) for name in INPUTS}
    for name,pin in hashes.items():
        if name!='verification.json':
            require(verification['verified_artifacts'].get(name)==pin,'Verified input changed: '+name)
    require(audit['registration_sha256']==hashes['registration.json']
            and audit['result_sha256']==hashes['result.json']
            and verification['result_sha256']==hashes['result.json']
            and verification['independent_audit_sha256']==hashes['independent_audit.json'],
            'Qualification receipts bind different evidence')
    require(audit['passed'] and not audit['failed_checks'],'Independent numerical checks did not all pass')
    require(verification['saved_check_count']==audit['check_count'],'Verified independent check count differs')
    for field in ['repeated_audit_identical_except_elapsed_seconds','repeat_qualified',
                  'original_artifacts_unchanged','original_inventory_coverage_unchanged',
                  'frozen_sources_unchanged','preflight_and_production_sources_identical']:
        require(verification[field],'Verification requirement failed: '+field)
    expected={'history_replay':'history_replay/reported/observations/cross_replay/rows/0/retained_opposing_count',
              'recovery':'recovery/reported/robust_rows/0/both_source_solver_count'}
    challenges=verification['false_count_challenges']
    require(len(challenges)==2 and {row['stage'] for row in challenges}==set(expected),
            'Both stage-specific false-count challenges required')
    for row in challenges:
        require(row['rejected'] and row['specific_path']==expected[row['stage']],
                'Exact false-count rejection differs: '+row['stage'])
    for stage in ['history_replay','recovery']:
        outcome=saved[stage+'/result.json'];independent=audit['stages'][stage]
        require(outcome['complete'] and outcome['numerical_pass'] and independent['qualified']
                and independent['complete'] and independent['producer_pass'],
                'Stage did not qualify: '+stage)
        require(result['stages'][stage]['result_sha256']==hashes[stage+'/result.json']
                and independent['result_sha256']==hashes[stage+'/result.json'],
                'Stage result changed: '+stage)
    require(saved['history_replay/anchors.json']['complete']
            and saved['history_replay/anchors.json']['passed']
            and saved['history_replay/result.json']['anchors_sha256']==hashes['history_replay/anchors.json'],
            'History source/self replay anchors did not qualify')
    return hashes


def recovery_details(protocol,recovery):
    """Summarize saved family flags/ratios without redefining any criterion."""
    cfg=protocol['recovery'];records=recovery['records'];groups=[];eligible_rows=[]
    for ci in range(2):
      for solver in cfg['solvers']:
       for context in cfg['contexts']:
        selected=[records[f'c{ci}-{pi:02d}-{context}-{solver}'] for pi in range(cfg['populations'])]
        require(len(selected)==24,'All24 qualified recovery preparations required')
        profiles={}
        for code,label in [(0,'N'),(1,'G')]:
            origins=[(row,origin) for row in selected for origin,old in enumerate(row['source_codes']) if old==code]
            risk=[(row,origin) for row,origin in origins if row['eligible'][origin]]
            flag_counts={field:sum(bool(row[field][origin]) for row,origin in origins) for field in FLAGS}
            eligible_counts={field:sum(bool(row[field][origin]) for row,origin in risk) for field in FLAGS}
            measurements={name:stats([row[name][origin] for row,origin in origins]) for name in
                ['min_post100_production_ratio','min_post125_production_ratio','max_descendant_GNRE_RMS']}
            eligible_measurements={name:stats([row[name][origin] for row,origin in risk]) for name in measurements}
            profiles[label]=dict(stable_source_origins=len(origins),prefix_eligible_origins=len(risk),
                all_origin_flag_counts=flag_counts,eligible_origin_flag_counts=eligible_counts,
                all_stable_origin_measurements=measurements,eligible_origin_measurements=eligible_measurements)
            for row,origin in risk:
                eligible_rows.append(dict(source_clock=ci,solver=solver,context=context,
                    preparation=row['preparation'],origin=origin,profile=label,
                    flags={field:bool(row[field][origin]) for field in FLAGS},
                    **{name:row[name][origin] for name in measurements}))
        groups.append(dict(source_clock=ci,solver=solver,context=context,profiles=profiles))
    disagreements=[]
    fields=['source_codes','eligible','eligible_all_loss',*FLAGS,'bands_by_window',
            'G_preparation_flag','N_preparation_flag','all_preparation_flag']
    for solver in cfg['solvers']:
      for context in cfg['contexts']:
       for pi in range(cfg['populations']):
        first,second=[records[f'c{ci}-{pi:02d}-{context}-{solver}'] for ci in range(2)]
        for field in fields:
            a,b=first[field],second[field]
            equal=(all(np.array_equal(x,y) for x,y in zip(a,b)) if field=='bands_by_window'
                   else np.array_equal(a,b))
            if not equal:disagreements.append(dict(solver=solver,context=context,preparation=pi,field=field))
    return dict(groups=groups,eligible_family_records=eligible_rows,
                source_clock_categorical_differences=disagreements,
                source_clock_categorical_difference_count=len(disagreements))


def describe(root=ROOT,archive=ARCHIVE):
    root,archive=Path(root),Path(archive)
    destination=archive/'assessment_metrics.json'
    if destination.exists():raise FileExistsError(destination)
    saved={name:read(root/name) for name in INPUTS}
    hashes=validate_inputs(root,archive,saved)
    protocol=saved['registration.json'];result=saved['result.json'];audit=saved['independent_audit.json']
    history=saved['history_replay/result.json'];recovery=saved['recovery/result.json']
    history_counts={role:obs['rows'] for role,obs in history['observations'].items()}
    history_errors={role:dict(individual_clock_mismatch_count=len(obs['individual_clock_mismatches']),
        individual_clock_mismatches=obs['individual_clock_mismatches'],
        maximum_individual_normalized_GN_clock_difference=obs['maximum_individual_normalized_GN_clock_difference'])
        for role,obs in history['observations'].items()}
    metrics=dict(version='identity-feedback-recovery-description-v1',qualified=True,input_hashes=hashes,
        completion=dict(stages=result['stages'],elapsed_seconds=result['elapsed_seconds'],
            history_seconds=history['seconds'],recovery_elapsed_seconds=recovery['elapsed_seconds'],
            recovery_integration_seconds=recovery['integration_seconds']),
        history_replay=dict(rows=history_counts,robust_rows=history['robust_rows'],effects=history['effects'],
            paired_effect_decision_disagreements=history['paired_effect_decision_disagreements'],
            pair_effect_decision_disagreements=history['pair_effect_decision_disagreements'],
            clock_readout_errors=history_errors,checks=history['checks'],
            anchors=saved['history_replay/anchors.json'],
            receiver_preparations=history['receiver_preparations'],independent_pair_clusters=history['independent_pair_clusters'],
            scientific_sources=history['scientific_sources'],donor_map=protocol['history_replay']['permutation'],
            pair_ids=protocol['history_replay']['pair_ids']),
        recovery=dict(rows=recovery['rows'],robust_rows=recovery['robust_rows'],
            paired_effects=recovery['paired_effects'],robust_paired_effects=recovery['robust_paired_effects'],
            risk_preparations=recovery['risk_preparations'],N_effect_status=recovery['N_effect_status'],
            solver_decision_disagreements=recovery['solver_decision_disagreements'],
            solver_mismatches=recovery['solver_mismatches'],
            paired_effect_decision_disagreements=recovery['paired_effect_decision_disagreements'],
            paired_effect_mismatches=recovery['paired_effect_mismatches'],
            numerical=recovery['numerical'],case_count=recovery['case_count'],segment_count=recovery['segment_count'],
            **recovery_details(protocol,recovery)),
        numerical=dict(independent_check_count=audit['check_count'],checks=audit['checks'],failed_checks=audit['failed_checks']),
        provenance=dict(audit=audit['provenance'],source_count=result['source_count'],
            registered_parent_roots={name:ref['root'] for name,ref in protocol['references'].items()},
            registered_parent_manifest_hashes={name:ref['hashes']['manifest.json'] for name,ref in protocol['references'].items()},
            history_preparations=protocol['history_replay']['populations'],history_independent_pair_clusters=protocol['history_replay']['pair_clusters'],
            recovery_preparations=protocol['recovery']['populations'],
            recovery_prefix_eligible_G_preparations=protocol['recovery']['prefix_eligible_G_preparations'],
            recovery_prefix_eligible_G_families=protocol['recovery']['prefix_eligible_G_families'],
            recovery_prefix_eligible_N_preparations=protocol['recovery']['prefix_eligible_N_preparations']),
        new_integrations=0,new_root_searches=0,new_chemical_preparations=0,new_developmental_histories=0,
        scope='Saved qualified counts, declared effects and recorded numerical measurements only. No new integration, root search, classifier, threshold selection or biological interpretation. All24 receivers remain descriptive units; history uncertainty uses12 independent donor-recipient pairs. Recovery primary risk consists of the registered prefix-eligible preparations, with all24 prevalence separately retained.')
    # Never write into the study root, alter an earlier receipt, or overwrite a
    # different metrics file. Packaging may later copy these exact bytes.
    with destination.open('x') as stream:stream.write(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
    return metrics


if __name__=='__main__':
    metrics=describe()
    print(json.dumps(dict(qualified=metrics['qualified'],independent_check_count=metrics['numerical']['independent_check_count'],
        history=metrics['history_replay']['robust_rows'],recovery=metrics['recovery']['robust_rows'],new_integrations=0)))
