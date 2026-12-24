"""Extract verified saved readouts; do not integrate, classify or select cases."""
import hashlib
import json
from pathlib import Path
import math

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/growing-identity-challenge-v1')
ARCHIVE=Path(__file__).resolve().parent
INPUTS=['registration.json','result.json','independent_audit.json','verification.json',
        'prefix_qualification.json','targets100.npz','reference_index.json','case_index.json']


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def read(path):return json.loads(Path(path).read_text())


def wilson(count,total):
    if total==0:return dict(count=count,total=0,fraction=None,interval=None)
    z=1.959963984540054;p=count/total;d=1+z*z/total
    center=(p+z*z/(2*total))/d
    radius=z*math.sqrt(p*(1-p)/total+z*z/(4*total*total))/d
    return dict(count=count,total=total,fraction=p,interval=[max(0.,center-radius),min(1.,center+radius)],
        interpretation='Descriptive95%Wilson simulation-sampling interval; preparations, not cells, are units. Not biological sampling or multiplicity-adjusted inference.')


def describe(root=ROOT,archive=ARCHIVE):
    root,archive=Path(root),Path(archive);cfg=read(root/'registration.json');result=read(root/'result.json')
    audit=read(root/'independent_audit.json');verification=read(root/'verification.json')
    if not(result['complete'] and result['numerical_pass'] and audit['qualified'] and verification['passed']):
        raise ValueError('Complete independently qualified and verified evidence required')
    hashes={name:sha(root/name) for name in INPUTS}
    for name,pin in hashes.items():
        if name!='verification.json' and verification['verified_artifacts'].get(name)!=pin:
            raise ValueError('Verified input changed: '+name)
    if verification['result_sha256']!=hashes['result.json'] or verification['independent_audit_sha256']!=hashes['independent_audit.json']:
        raise ValueError('Verification binds different evidence')
    if sha(archive/'verification.json')!=hashes['verification.json']:raise ValueError('Archived verification differs')
    if audit['failed_checks'] or not audit['passed']:raise ValueError('Independent audit contains failed gates')
    for key in ['repeated_audit_identical_except_elapsed_seconds','repeat_qualified','original_artifacts_unchanged',
                'original_inventory_coverage_unchanged','frozen_sources_unchanged','preflight_and_production_sources_identical']:
        if not verification[key]:raise ValueError('Verification did not pass: '+key)
    flags=['prefix_opposing','eligible','effective_instruction','recovered','persistent_instruction',
           'formation_to_recovery','formation_to_persistent_instruction','context_alignment']
    rates=[]
    for row in result['grouped_rows']:
        rates.append(dict(context=row['context'],population=row['population'],source_clock=row['source_clock'],solver=row['solver'],
            unconditional={name:wilson(row[name+'_count'],row['preparations']) for name in flags},
            prefix_eligible_denominator=row['eligible_count'],actual_switches=row['effective_instruction_count'],
            interpretation='All24 protocol yields primary; conditional rates must retain their explicit risk set. A future sham or cue response never selects eligibility.'))
    metrics=dict(version=cfg['version']+'-assessment-metrics',qualified=True,input_hashes=hashes,
        producer={key:result[key] for key in ['complete','numerical_pass','elapsed_seconds','suffix_cases','segments','reference_count','preparations','new_independent_preparations','new_developmental_histories']},
        frozen_scientific_files=len(read(root/'sources.json')),independent_check_count=audit['check_count'],
        prefix_observations=result['prefix_observations'],grouped_rows=result['grouped_rows'],rates=rates,
        effects=result['prespecified_effects'],target_response_disagreements=result['target_response_disagreements'],
        paired_effect_decision_disagreements=result['paired_effect_decision_disagreements'],
        numerical_checks=result['checks'],response_rows=result['rows'],parent_manifest_counts=verification['parent_manifest_counts'],
        new_integrations=0,new_root_searches=0,
        scope='Derived exclusively from saved verified counts and measurements. Wilson intervals describe simulated preparation sampling, not empirical embryonic rates. No biological identity, causal neighbor-adoption or 3D mechanics inference is added.')
    path=archive/'assessment_metrics.json'
    with path.open('x') as out:out.write(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
    return metrics


if __name__=='__main__':
    out=describe();print(json.dumps(dict(qualified=True,producer=out['producer'],independent_check_count=out['independent_check_count'],grouped_rows=out['grouped_rows'])))
