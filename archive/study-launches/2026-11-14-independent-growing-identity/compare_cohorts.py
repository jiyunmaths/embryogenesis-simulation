"""Compare qualified reported yields without reclassifying cells or pooling cohorts."""
import json
from common import ARCHIVE, REPO, ROOT, V1_ROOT, read, sha


def compare():
    cfg=read(ROOT/'registration.json')
    if cfg['cohort']['kind']!='independent' or cfg['cohort']['new_independent_preparations']!=24:
        raise ValueError('The fixed independent cohort is required')
    pin=cfg['references']['growing_challenge']['hashes']['manifest.json']
    if pin!=sha(V1_ROOT/'manifest.json'):raise ValueError('Parent manifest differs')
    parent_manifest=read(V1_ROOT/'manifest.json')['files']
    records={};evidence={}
    for label,root in [('reused',V1_ROOT),('independent',ROOT)]:
        result,audit,verified=[read(root/name) for name in
            ('result.json','independent_audit.json','verification.json')]
        if not(result['complete'] and result['numerical_pass'] and audit['qualified']
               and audit['passed'] and not audit['failed_checks'] and verified['passed']):
            raise ValueError('Qualified and verified evidence required: '+label)
        evidence[label]={name:sha(root/name) for name in
            ['registration.json','result.json','independent_audit.json','verification.json','sources.json']}
        for name,value in evidence[label].items():
            if name!='verification.json' and verified['verified_artifacts'].get(name)!=value:
                raise ValueError('Verified evidence changed: '+label+'/'+name)
            if label=='reused':
                expected=parent_manifest[name]
                expected=expected['sha256'] if isinstance(expected,dict) else expected
                if expected!=value:raise ValueError('Parent evidence differs from manifest: '+name)
        for name,value in read(root/'sources.json').items():
            if sha(REPO/name)!=value or sha(root/'source'/name)!=value:
                raise ValueError('Frozen live/snapshot source changed: '+label+'/'+name)
        if verified['result_sha256']!=evidence[label]['result.json']:
            raise ValueError('Verification binds another result: '+label)
        if verified['independent_audit_sha256']!=evidence[label]['independent_audit.json']:
            raise ValueError('Verification binds another audit: '+label)
        records[label]=result
    table=[]
    for context in cfg['contexts']:
      for count in cfg['counts']:
        row=dict(context=context,population=count,cohorts={})
        for label,result in records.items():
            selected=[r for r in result['grouped_rows'] if r['context']==context
                and r['population']==count and r['solver']==cfg['primary_solver']]
            byclock={r['source_clock']:r for r in selected};fine=byclock[0]
            if len(byclock)!=2:raise ValueError('Both source clocks are required')
            row['cohorts'][label]=dict(preparations=fine['preparations'],
                opposing_h=fine['prefix_opposing_count'],opposing_2h=byclock[1]['prefix_opposing_count'],
                targets=fine['eligible_count'],opposing_responses=fine['opposing_response_count'],
                verified_instructions=fine['effective_instruction_count'],
                G_returns=fine['recovered_count'],original_G_band_late=fine['original_band_late_count'],
                persistent_N=fine['persistent_instruction_count'],
                sham150_losses=fine['sham150_loss_count'],late_sham_losses=fine['late_sham_loss_count'],
                formation_to_persistent_N_h=fine['formation_to_persistent_instruction_count'],
                formation_to_persistent_N_2h=byclock[1]['formation_to_persistent_instruction_count'],
                context_alignment=fine['context_alignment_count'] if context=='local' else None,
                persistence_given_instruction=dict(count=fine['persistent_instruction_count'],
                    denominator=fine['effective_instruction_count']),
                individual_prefix_band_discrepancies=len(result['prefix_observations'][context+'-'+count]['individual_clock_mismatches']),
                maximum_normalized_window_GN_difference=result['prefix_observations'][context+'-'+count]['maximum_individual_normalized_GN_clock_difference'])
        table.append(row)
    out=dict(qualified=True,evidence_hashes=evidence,parent_manifest_sha256=pin,table=table,
        new_integrations=0,new_root_searches=0,new_classifications=0,pooled_estimates=False,
        scope='Separate same-method chemical cohorts. All24 yields and conditional risk sets remain '
              'distinct. Target response is not whole-population pattern survival, isolated-cell '
              'autonomy, established-N inheritance, moving3D development or a biological sampling rate.')
    path=ARCHIVE/'cohort_comparison.json'
    if path.exists():raise FileExistsError(path)
    path.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    return out


if __name__=='__main__':print(json.dumps(compare()))
