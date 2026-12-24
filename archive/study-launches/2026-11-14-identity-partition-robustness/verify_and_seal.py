"""Solve-free integrity verification and additive partition-evidence sealing.

This imports no model, producer, auditor, integrator or equilibrium solver.
Only the exact consumed parents are read; unrelated archives are not rehashed.
Existing scientific files are never overwritten. The mutable combined battery
assessment is deliberately excluded from this partition-only evidence seal.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import time
import xml.etree.ElementTree as ET

REPO=Path(__file__).resolve().parents[3]
ARCHIVE=Path(__file__).resolve().parent
DEFAULT_ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-partition-robustness-v1')


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(2**20),b''):h.update(block)
    return h.hexdigest()


def read(path):return json.loads(Path(path).read_text())


def write_new(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('x') as stream:json.dump(value,stream,indent=2,allow_nan=False);stream.write('\n')


class Checks:
    def __init__(self):self.rows=[]
    def equal(self,name,actual,expected):
        passed=actual==expected
        self.rows.append(dict(name=name,passed=passed))
        if not passed:raise ValueError('Verification failed: '+name)
    def file(self,name,path,pin):self.equal(name,sha(path),pin)


def inventory(root):
    root=Path(root)
    return {str(p.relative_to(root)):sha(p) for p in sorted(root.rglob('*')) if p.is_file() and p!=root/'manifest.json'}


def held_inventory(root,pins,checks,label):
    for name,pin in pins.items():checks.file(label+'/'+name,Path(root)/name,pin)


def identity(row):return tuple(row[k] for k in ('context','source_clock','pi','origin','solver','arm'))


def verify_cases(root,cfg,index,checks,expected_count=288):
    """Bind every raw byte and every complete per-case receipt to the index."""
    expected=set(itertools.product(cfg['contexts'],cfg['source_clocks'],cfg['preparations'],cfg['origins'],cfg['solvers'],cfg['arms']))
    checks.equal('case_count',len(index),expected_count)
    checks.equal('case_identity_count',len({identity(row) for row in index}),expected_count)
    checks.equal('case_coverage',set(map(identity,index)),expected)
    checks.equal('case_files',set(p.name for p in (root/'cases').glob('*.npz')),{Path(row['file']).name for row in index})
    checks.equal('case_receipt_files',set(p.name for p in (root/'case_receipts').glob('*.json')),{row['key']+'.json' for row in index})
    source_map={identity(dict(row,arm='source'))[:-1]:row for row in cfg['inputs']}
    for row in index:
        key=row['key'];source=source_map[identity(row)[:-1]]
        checks.equal(key+'/source_file',row['source_file'],source['file'])
        checks.equal(key+'/source_sha256',row['source_sha256'],source['sha256'])
        checks.equal(key+'/target_parent',row['target_parent'],source['target_parent'])
        checks.equal(key+'/segment_count',len(row['segments']),2)
        checks.equal(key+'/segment_phases',[s['phase'] for s in row['segments']],[0,1])
        checks.equal(key+'/segment_completion',all(s['success'] and s['reached_end'] for s in row['segments']),True)
        checks.equal(key+'/segment_cells',[s['cells'] for s in row['segments']],[64,64 if row['arm']=='native_no_birth' else 128])
        checks.equal(key+'/numerical_pass',row['numerical_pass'],True)
        checks.equal(key+'/checks',all(v['passed'] for v in row['checks']),True)
        checks.file(key+'/raw',root/row['file'],row['sha256'])
        checks.equal(key+'/receipt',read(root/'case_receipts'/f'{key}.json'),row)


def expected_summary(rows):
    out=[]
    for context,origin in [('shared','sham'),('local','sham'),('shared','pulse'),('local','pulse')]:
        for arm in ('copy_birth','biased_birth'):
            for pi in range(6):
                alt=[r for r in rows if (r['context'],r['origin'],r['arm'],r['pi'])==(context,origin,arm,pi)]
                if len(alt)!=4:raise ValueError('Every summary point needs four alternatives')
                distance=lambda r:max(max(window) for window in r['selected_distances_to_no_birth'])
                primary=next(r for r in alt if r['source_clock']==1 and r['solver']=='Radau')
                out.append(dict(context=context,origin=origin,arm=arm,preparation=pi,
                    established_inheritance=all(r['established_inheritance'] for r in alt),
                    no_birth_profile_fidelity=all(r['no_birth_profile_fidelity'] for r in alt),
                    maximum_distance_primary=distance(primary),numerical_range=[min(map(distance,alt)),max(map(distance,alt))]))
    return out


def copy_equal(source,destination):
    source,destination=Path(source),Path(destination)
    if destination.exists():
        if sha(source)!=sha(destination):raise ValueError('Refuse to overwrite different existing bytes: '+str(destination))
        return
    destination.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source,destination)


def verify(root=DEFAULT_ROOT,seal=False):
    root=Path(root);start=time.perf_counter();checks=Checks()
    if seal and ((root/'verification.json').exists() or (root/'manifest.json').exists()):
        raise ValueError('An existing verification or manifest is immutable; do not silently reseal')
    cfg=read(root/'registration.json');result=read(root/'result.json');audit=read(root/'independent_audit.json');index=read(root/'case_index.json')
    sources=read(root/'sources.json');precheck=read(root/'precheck.json');parent=Path(cfg['parent']['root'])
    checks.equal('producer_complete',result['complete'],True);checks.equal('producer_numerical_pass',result['numerical_pass'],True)
    checks.equal('producer_check_count',len(result['checks']),10129);checks.equal('producer_checks',all(r['passed'] for r in result['checks']),True)
    checks.equal('audit_passed',audit['passed'],True);checks.equal('audit_check_count',audit['check_count'],120346)
    checks.equal('audit_checks',len(audit['checks']),audit['check_count']);checks.equal('audit_all_checks',all(r['passed'] for r in audit['checks']),True)
    checks.equal('audit_failures',audit['failures'],[]);checks.equal('false_count_rejected',audit['false_count_rejected_at_exact_field'],True)
    for key in ('new_integrations','new_root_searches'):checks.equal('audit/'+key,audit[key],0)
    for name in ('registration','result','case_index'):checks.file('audit_binding/'+name,root/(name+'.json'),audit[name+'_sha256'])
    checks.equal('source_count',len(sources),50)
    checks.equal('sources_precheck',sources,{**precheck['scientific_source_hashes'],'docs/identity_partition_robustness_precheck.json':sha(root/'precheck.json')})
    held_inventory(REPO,sources,checks,'live_source');held_inventory(root/'source',sources,checks,'frozen_source')
    checks.file('precheck_exact_repo',root/'precheck.json',sha(REPO/'docs/identity_partition_robustness_precheck.json'))
    checks.file('protocol',root/'registration.json',precheck['protocol_sha256'])
    checks.equal('precheck_passed',precheck['passed'],True)
    for name,pin in cfg['parent']['hashes'].items():checks.file('parent_receipt/'+name,parent/name,pin)
    for name in ('independent_audit.json','verification.json','documentation_review.json'):checks.equal('parent_passed/'+name,read(parent/name)['passed'],True)
    manifest=read(parent/'manifest.json')['files'];parent_index={r['file']:r for r in read(parent/'case_index.json')}
    checks.equal('consumed_sources',len(cfg['inputs']),96)
    checks.equal('consumed_unique_sources',len({r['file'] for r in cfg['inputs']}),96)
    for row in cfg['inputs']:
        name=row['file'];original=parent_index[name]
        checks.equal('parent_manifest/'+name,manifest[name],row['sha256']);checks.file('parent_raw/'+name,parent/name,row['sha256'])
        checks.equal('parent_arm/'+name,(original['panel'],original['arm']),('inheritance','native_no_birth'))
        for key in ('context','source_clock','pi','origin','solver','target_parent'):checks.equal('parent_identity/'+name+'/'+key,original[key],row[key])
    runtime=cfg['runtime_dependency'];runtime_path=Path(runtime['path'])/runtime['module']
    checks.file('runtime_dependency',runtime_path,runtime['sha256'])
    checks.equal('result_paths',result['suffix_cases'],288);checks.equal('result_segments',result['segments'],576)
    checks.equal('reported_coverage',set(map(identity,result['rows'])),set(map(identity,index)))
    checks.equal('reported_row_count',len(result['rows']),288)
    for key in ('new_formation_trajectories','new_independent_preparations','new_developmental_histories'):checks.equal(key,result[key],0)
    verify_cases(root,cfg,index,checks)
    summary=read(ARCHIVE/'summary.json')
    checks.file('summary_result',root/'result.json',summary['result_sha256']);checks.file('summary_audit',root/'independent_audit.json',summary['audit_sha256'])
    checks.file('summary_recipe',ARCHIVE/'summarize.py',summary['source_sha256'])
    checks.equal('summary_new_integrations',summary['new_integrations'],0);checks.equal('summary_primary',summary['primary'],dict(source_clock=1,solver='Radau'))
    checks.equal('summary_rows',summary['rows'],expected_summary(result['rows']))
    review=read(ARCHIVE/'figure_review.json');checks.equal('figure_review_passed',review['passed'],True)
    checks.file('figure_review_summary',ARCHIVE/'summary.json',review['summary_sha256'])
    for name,pin in review['figure_hashes'].items():checks.file('figure/'+name,REPO/name,pin)
    checks.equal('svg_root',ET.parse(REPO/'docs/images/identity-partition-robustness.svg').getroot().tag,'{http://www.w3.org/2000/svg}svg')
    original=inventory(root)
    copies={
        **{name:ARCHIVE/Path(name).name for name in ['archive/preflight.py','archive/preflight.json','archive/tests.log','archive/run.log','archive/summarize.py','archive/summary.json','archive/verify_and_seal.py','archive/test_verify_and_seal.py','archive/figure_review.json']},
        'analysis/summary.json':ARCHIVE/'summary.json',
        'figures/identity-partition-robustness.png':REPO/'docs/images/identity-partition-robustness.png',
        'figures/identity-partition-robustness.svg':REPO/'docs/images/identity-partition-robustness.svg',
        'runtime_dependency/threadpoolctl.py':runtime_path}
    copy_hashes={name:sha(path) for name,path in copies.items()}
    for name,pin in copy_hashes.items():
        if (root/name).exists():checks.file('existing_copy/'+name,root/name,pin)
    if not seal:
        return dict(passed=True,check_count=len(checks.rows),checks=checks.rows,original_files=len(original),planned_copies=copy_hashes,seconds=time.perf_counter()-start,new_integrations=0,new_root_searches=0)
    for name,path in copies.items():copy_equal(path,root/name)
    held_inventory(root,original,checks,'after_copy_original');held_inventory(root,copy_hashes,checks,'after_copy_assets')
    verify_cases(root,cfg,index,checks)
    held_inventory(REPO,sources,checks,'final_live_source');held_inventory(root/'source',sources,checks,'final_frozen_source')
    for row in cfg['inputs']:checks.file('final_parent_raw/'+row['file'],parent/row['file'],row['sha256'])
    for name,pin in cfg['parent']['hashes'].items():checks.file('final_parent_receipt/'+name,parent/name,pin)
    report=dict(version='identity-partition-robustness-verification-v1',passed=True,check_count=len(checks.rows),checks=checks.rows,
        source_files=50,consumed_parent_files=96,parent_receipts=len(cfg['parent']['hashes']),cases=288,segments=576,
        producer_checks=10129,independent_checks=120346,original_file_hashes=original,added_asset_hashes=copy_hashes,
        source_hashes=sources,registration_sha256=sha(root/'registration.json'),result_sha256=sha(root/'result.json'),
        audit_sha256=sha(root/'independent_audit.json'),case_index_sha256=sha(root/'case_index.json'),
        summary_sha256=sha(ARCHIVE/'summary.json'),figure_hashes=review['figure_hashes'],helper_sha256=sha(Path(__file__)),
        new_integrations=0,new_root_searches=0,mutable_overall_assessment_sealed=False,seconds=time.perf_counter()-start)
    write_new(root/'verification.json',report)
    files=inventory(root);write_new(root/'manifest.json',dict(version='identity-partition-robustness-manifest-v1',files=files,file_count=len(files)))
    held_inventory(root,files,Checks(),'after_manifest_all_files')
    verify_cases(root,cfg,index,Checks())
    held_inventory(REPO,sources,Checks(),'after_manifest_live_source')
    for row in cfg['inputs']:Checks().file('after_manifest_parent_raw',parent/row['file'],row['sha256'])
    for name,pin in cfg['parent']['hashes'].items():Checks().file('after_manifest_parent_receipt',parent/name,pin)
    receipt=dict(version='identity-partition-robustness-seal-receipt-v1',passed=True,root=str(root),
        manifest_sha256=sha(root/'manifest.json'),verification_sha256=sha(root/'verification.json'),manifest_files=len(files),
        original_files=len(original),check_count=report['check_count'],seconds=time.perf_counter()-start,
        helper_sha256=sha(Path(__file__)),new_integrations=0,new_root_searches=0,mutable_overall_assessment_sealed=False)
    write_new(ARCHIVE/'verification_receipt.json',receipt)
    return receipt


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,default=DEFAULT_ROOT);parser.add_argument('--seal',action='store_true')
    args=parser.parse_args();print(json.dumps(verify(args.root,args.seal),indent=2))
