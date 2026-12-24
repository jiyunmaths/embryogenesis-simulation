"""Read-only repeat, exact count challenges and additional transport certificates.

Run only after the registered producer and independent audit have completed.
This helper performs no integration, continuation, root search or outcome
selection. The only study-output mutation is its final verification receipt.
"""
from __future__ import annotations

import argparse
from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import time

for _thread_variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[_thread_variable]='1'

import numpy as np

REPO=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO))


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path,value):
    temporary=Path(str(path)+'.tmp')
    temporary.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    temporary.replace(path)


def inventory(root,excluded=()):
    root=Path(root);excluded=set(excluded)
    return {str(path.relative_to(root)):sha(path) for path in sorted(root.rglob('*'))
            if path.is_file() and str(path.relative_to(root)) not in excluded}


def frozen_sources(root):
    sources=read(Path(root)/'sources.json')
    for name,pin in sources.items():
        for base in (REPO,Path(root)/'source'):
            if sha(base/name)!=pin:
                raise ValueError('Frozen scientific source changed: '+str(base/name))
    return dict(count=len(sources),sources_sha256=sha(Path(root)/'sources.json'))


def parents(cfg):
    direct=cfg['parent'];parent_cfg=read(Path(direct['root'])/'registration.json')
    entries=[('independent_growing',direct),*parent_cfg.get('references',{}).items()]
    output=[];seen=set()
    for label,entry in entries:
        root=Path(entry['root'])
        if str(root) in seen:continue
        seen.add(str(root))
        for name,pin in entry['hashes'].items():
            if sha(root/name)!=pin:
                raise ValueError('Pinned parent evidence changed: '+str(root/name))
        files=read(root/'manifest.json')['files']
        actual=inventory(root)
        wanted=dict(files);wanted['manifest.json']=sha(root/'manifest.json')
        if actual!=wanted:
            raise ValueError('A sealed parent inventory differs from its manifest: '+str(root))
        output.append(dict(label=label,root=str(root),manifest_sha256=sha(root/'manifest.json'),
                           manifest_files=len(files),unique_files=len(actual),inventory=actual))
        print(f'parent inventory verified: {label} ({len(actual)} files)',flush=True)
    return output


def without_elapsed(value):
    if isinstance(value,dict):
        return {key:without_elapsed(item) for key,item in value.items()
                if key not in ('seconds','elapsed_seconds')}
    if isinstance(value,list):return [without_elapsed(item) for item in value]
    return value


def additional_certificates(root,cfg,index):
    """Exact inherited budget normalizers and donor-history equality checks."""
    from benchmarks.stage_response import identity_next_audit as independent
    root=Path(root);checks=independent.Checks()
    maxima=dict(relative_gene_budget=0.,relative_ligand_budget=0.,transport_sum=0.,
                donor_path_difference=0.,donor_window_difference=0.)
    lookup={independent._task_key(row):row for row in index}
    history_pairs=0;budget_phase_arrays=0
    for count,row in enumerate(index):
        with np.load(root/row['file'],allow_pickle=False) as handle:
            data={key:handle[key] for key in handle.files}
        for stem in ('','d_'):
            for phase in range(len(row['segments'])):
                p=f'{stem}phase{phase}_'
                if p+'state' not in data:continue
                V=data[p+'capacities'];n=len(V)
                for field in ('state','internal_state'):
                    z=data[p+field];x=z[:,:4*n].reshape(-1,n,4)
                    P=z[:,7*n:10*n].reshape(-1,n,3);D=z[:,10*n:13*n].reshape(-1,n,3)
                    origin=data[p+'GNR_origin'];noise=data[p+'noise_amount'];projection=data[p+'projection_amount']
                    residual=V[:,None]*x[:,:,:3]-origin-P+D-noise-projection
                    denominator=np.maximum.reduce([np.broadcast_to(np.abs(origin),P.shape),np.abs(P),np.abs(D),np.full_like(P,1e-300)])
                    relative=float(np.max(np.abs(residual)/denominator))
                    checks.bound(row['key']+'/'+p+field+'/exact_gene_budget',relative,cfg['limits']['relative_gene_budget'])
                    maxima['relative_gene_budget']=max(maxima['relative_gene_budget'],relative)
                    FP=z[:,13*n:14*n];FD=z[:,14*n:15*n];T=z[:,15*n:16*n];FO=data[p+'F_origin']
                    fres=V*z[:,4*n:5*n]-FO-FP+FD-T
                    fden=np.maximum.reduce([np.broadcast_to(np.abs(FO),FP.shape),np.abs(FP),np.abs(FD),np.full_like(FP,1e-300)])
                    relative=float(np.max(np.abs(fres)/fden))
                    checks.bound(row['key']+'/'+p+field+'/exact_ligand_budget',relative,cfg['limits']['relative_ligand_budget'])
                    maxima['relative_ligand_budget']=max(maxima['relative_ligand_budget'],relative)
                    net=float(np.max(np.abs(T.sum(axis=1))))
                    checks.bound(row['key']+'/'+p+field+'/exact_transport_counter_sum',net,cfg['limits']['transport_sum'])
                    maxima['transport_sum']=max(maxima['transport_sum'],net)
                    budget_phase_arrays+=1
        if row['panel']=='replay' and row['receiver_origin']=='sham':
            task=independent._task_key(row);partner=lookup[task[:5]+('pulse',row['donor_origin'])]
            with np.load(root/partner['file'],allow_pickle=False) as handle:
                d=handle['d_phase0_state'];donor_window=[handle[f'd_w{wi}_GN'] for wi in (0,1)]
            n=len(data['d_phase0_capacities']);_,scale=independent.physical_scales(cfg,n)
            difference=float(np.max(np.abs(data['d_phase0_state'][:,:5*n]-d[:,:5*n])/scale))
            checks.bound(row['key']+'/same_donor_different_receiver_path',difference,cfg['limits']['solver_path'])
            maxima['donor_path_difference']=max(maxima['donor_path_difference'],difference)
            B,_=independent.physical_scales(cfg,1)
            for wi in (0,1):
                error=float(np.max(np.abs(data[f'd_w{wi}_GN']-donor_window[wi])/B[:2]))
                checks.bound(row['key']+f'/same_donor_window{wi}',error,cfg['limits']['solver_window'])
                maxima['donor_window_difference']=max(maxima['donor_window_difference'],error)
            history_pairs+=1
        if count%200==0:print(f'auxiliary certificates: {count+1}/{len(index)} paths',flush=True)
    return dict(passed=checks.passed,checks=checks.rows,maxima=maxima,
                paired_donor_histories=history_pairs,budget_phase_arrays=budget_phase_arrays,
                new_thresholds=0,new_integrations=0)


def private_false_counts(original,expected):
    from benchmarks.stage_response import identity_next_audit as independent
    results=[]
    for panel,field in [('replay','conditional_memory_count'),('reverse','persistent_G_count')]:
        private=deepcopy(original);groups=private.get('reported',private)['grouped']
        position=next(i for i,value in enumerate(groups) if value['panel']==panel)
        value=groups[position][field]
        groups[position][field]=value-1 if value else value+1
        pointer=['grouped',position,field]
        with tempfile.TemporaryDirectory(prefix='identity-next-false-count-') as directory:
            copy=Path(directory)/'result.json';write(copy,private)
            reread=read(copy);check=independent.Checks()
            independent.compare_report(reread.get('reported',reread),expected,check)
            failed=[row for row in check.rows if not row['passed']]
            exact='reported/grouped/'+str(position)+'/'+field
            rejected=(len(failed)==1 and failed[0]['name']==exact)
            if not rejected:
                raise ValueError('The exact private count alteration was not rejected: '+str(pointer))
            private_sha=sha(copy)
        results.append(dict(panel=panel,path=pointer,original=value,altered=groups[position][field],
                            rejected=True,exact_rejection=exact,private_copy_sha256=private_sha,
                            private_copy_deleted=True))
    return results


def verify(root,output=None):
    from benchmarks.stage_response import identity_next_audit as independent
    started=time.perf_counter();root=Path(root);output=Path(output) if output else root/'verification.json'
    if output.exists():raise ValueError('Refuse to overwrite an existing verification receipt')
    cfg=read(root/'registration.json');producer=read(root/'result.json');official=read(root/'independent_audit.json')
    if not producer.get('complete') or not producer.get('numerical_pass') or not official.get('passed'):
        raise ValueError('Completed qualified producer and independent audit are required')
    source_before=frozen_sources(root);parent_before=parents(cfg)
    excluded={'verification.json','verification.log'}
    try:excluded.add(str(output.relative_to(root)))
    except ValueError:pass
    original=inventory(root,excluded)
    print('Repeating independent saved-array audit',flush=True)
    repeated=independent.audit(root,write_report=False)
    if not repeated['passed'] or without_elapsed(repeated)!=without_elapsed(official):
        raise ValueError('Independent saved-data audit did not reproduce exactly apart from elapsed time')
    tampering=private_false_counts(producer,repeated['reported_reconstructed'])
    auxiliary=additional_certificates(root,cfg,read(root/'case_index.json'))
    if not auxiliary['passed']:raise ValueError('Additional registered-limit certificates failed')
    if source_before!=frozen_sources(root):raise ValueError('Frozen source changed during verification')
    parent_after=parents(cfg)
    if parent_before!=parent_after:raise ValueError('A sealed parent changed during verification')
    if original!=inventory(root,excluded):raise ValueError('Original study files changed during read-only verification')
    # Bind the complete inspected study, including every raw NPZ and receipt.
    # Six summary hashes alone would leave a gap between verification and the
    # final archive seal if a raw trajectory changed in that interval.
    artifacts=dict(original)
    result=dict(version='identity-next-readonly-verification-v1',passed=True,
                seconds=time.perf_counter()-started,new_integrations=0,new_root_searches=0,
                repeated_audit_exact_except_elapsed=True,repeated_audit_passed=True,
                repeated_audit_check_count=repeated['check_count'],private_false_counts=tampering,
                original_files_unchanged=True,original_inventory_file_count=len(original),
                frozen_source_file_count=source_before['count'],frozen_sources_unchanged=True,
                parent_inventories=[{k:v for k,v in row.items() if k!='inventory'} for row in parent_after],
                parents_unchanged=True,additional_certificates=auxiliary,verified_artifacts=artifacts,
                scope='Read-only repeat and deliberate private count changes; zero new scientific integrations or preparations.')
    write(output,result)
    print(json.dumps({k:result[k] for k in ('passed','seconds','original_inventory_file_count','frozen_source_file_count','parents_unchanged')}),flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',required=True);parser.add_argument('--output')
    args=parser.parse_args();verify(args.root,args.output)
