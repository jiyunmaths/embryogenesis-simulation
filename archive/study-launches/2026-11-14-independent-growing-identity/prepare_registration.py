"""Pin the completed parent without changing the prospective replication settings."""
import json
from common import (ARCHIVE, REPO, V1_ROOT, PROTOCOL, SEED_FIELDS, read, sha,
                    allowed_protocol_changes, require_reference_extension)


def main():
    path=REPO/PROTOCOL
    draft_sha=sha(path);cfg=read(path);parent=read(V1_ROOT/'registration.json')
    result,audit,verification,documentation=[read(V1_ROOT/name) for name in
        ('result.json','independent_audit.json','verification.json','documentation_review.json')]
    if not(result['complete'] and result['numerical_pass'] and audit['qualified']
           and verification['passed'] and documentation['passed']):
        raise ValueError('Completed, qualified, verified and documented parent required')
    if not allowed_protocol_changes(parent,cfg)['allowed']:
        raise ValueError('Replication changes scientific settings')
    require_reference_extension(parent,cfg)
    ref=cfg['references']['growing_challenge']
    if ref['root']!=str(V1_ROOT) or ref['hashes']:
        raise ValueError('Expected the unpinned prospective parent reference')
    before_seeds=[{key:batch[key] for key in SEED_FIELDS} for batch in cfg['batches']]
    ref['hashes']={name:sha(V1_ROOT/name) for name in
        ['registration.json','result.json','independent_audit.json','verification.json',
         'documentation_review.json','manifest.json']}
    manifest=read(V1_ROOT/'manifest.json')['files']
    for name,pin in ref['hashes'].items():
        if name=='manifest.json':continue
        value=manifest[name];expected=value['sha256'] if isinstance(value,dict) else value
        if expected!=pin:raise ValueError('Parent manifest does not bind '+name)
    differences=allowed_protocol_changes(parent,cfg)
    if not differences['allowed']:raise ValueError('Unexpected final protocol changes')
    require_reference_extension(parent,cfg)
    receipt_path=ARCHIVE/'registration_preparation.json'
    if receipt_path.exists():raise FileExistsError(receipt_path)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(cfg,indent=2,allow_nan=False)+'\n');tmp.replace(path)
    if before_seeds!=[{key:batch[key] for key in SEED_FIELDS} for batch in read(path)['batches']]:
        raise ValueError('Prospective seed table changed')
    receipt=dict(passed=True,draft_protocol_sha256=draft_sha,final_protocol_sha256=sha(path),
        parent_manifest_sha256=sha(V1_ROOT/'manifest.json'),reference_pins=ref['hashes'],
        prospective_seed_table=before_seeds,protocol_differences=differences,
        frozen_parent_sources=len(read(V1_ROOT/'sources.json')),
        method_sha256=sha(REPO/cfg['registration_paths']['method']),
        new_integrations=0,new_root_searches=0,
        decision='Repeat formation opportunity and rewritable/persistent state choice with independent '
                 'chemical streams. Preserve missing targets, sham failures, zero G recovery in the '
                 'parent and every new cohort outcome; no model, dose, target, threshold or horizon rescue.')
    receipt_path.write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(passed=True,protocol_sha256=sha(path),parent_manifest_sha256=receipt['parent_manifest_sha256'])))


if __name__=='__main__':main()
