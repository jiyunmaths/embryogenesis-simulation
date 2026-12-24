"""Run exact source preparation, gated formation paths and registered audits."""
import subprocess
import sys
import types
from pathlib import Path
from run import C,R,ROOT,HERE,REPO,write


def inherited_code_files():
    """Include dynamically loaded equation/read/audit modules, not only imports."""
    found=set();seen=set();pending=[C,R,R.REF]
    def include(path):
        if path:
            p=Path(path).resolve()
            if p.is_file() and p.is_relative_to(REPO):found.add(p)
    while pending:
        module=pending.pop()
        if id(module) in seen:continue
        seen.add(id(module));include(getattr(module,'__file__',None))
        for value in vars(module).values():
            if isinstance(value,types.ModuleType):
                path=getattr(value,'__file__',None)
                if path and Path(path).resolve().is_relative_to(REPO):pending.append(value)
            elif isinstance(value,types.FunctionType):include(value.__code__.co_filename)
            elif isinstance(value,type) and value.__module__!='builtins':
                for member in vars(value).values():
                    if isinstance(member,(classmethod,staticmethod)):member=member.__func__
                    if isinstance(member,types.FunctionType):include(member.__code__.co_filename)
    return sorted(found)


def launch():
    if not ROOT.exists():subprocess.run([sys.executable,str(HERE/'run.py'),'prepare'],cwd=REPO,check=True)
    p=R.read(ROOT/'protocol.json');R.verify(p);assert R.read(ROOT/'status.json')['state']=='prepared'
    # Finalize provenance before any service starts. No equations or gates change.
    dependencies={str(f):R.sha(f) for f in inherited_code_files()}
    for f,h in dependencies.items():
        if f in p['pinned_sha256']:assert p['pinned_sha256'][f]==h
    p['pinned_sha256'].update(dependencies);p['manifest_finalized_utc']=R.now()
    write(ROOT/'sources/inherited-code.json',dependencies)
    p['pinned_sha256'][str(ROOT/'sources/inherited-code.json')]=R.sha(ROOT/'sources/inherited-code.json')
    write(ROOT/'protocol.json',p)
    for branch in ('no_division','division'):
        write(ROOT/branch/'protocol.json',dict(p,jobs=[j for j in p['jobs'] if j['branch']==branch]))
    status=R.read(ROOT/'status.json');status['protocol_sha256']=R.sha(ROOT/'protocol.json');write(ROOT/'status.json',status)
    R.verify(p)
    unit='embryo-whole-generation-h1203-20261104';log=HERE/'run.log'
    command=['systemd-run','--user','--unit='+unit,'--service-type=exec',
        '--property=WorkingDirectory='+str(REPO),'--property=StandardOutput=append:'+str(log),
        '--property=StandardError=inherit','--property=Restart=no','--property=MemoryAccounting=yes',
        '--property=MemoryMax=48G','--property=MemorySwapMax=0','--property=OOMPolicy=stop',
        '--property=KillMode=control-group','--setenv=OPENBLAS_NUM_THREADS=1',
        '--setenv=OMP_NUM_THREADS=1','--setenv=MKL_NUM_THREADS=1','--setenv=NUMEXPR_NUM_THREADS=1',
        '--setenv=CUDA_VISIBLE_DEVICES='+p['config']['gpu_uuid'],sys.executable,'-u',str(HERE/'run.py'),'run']
    subprocess.run(command,cwd=REPO,check=True)
    output=subprocess.check_output(['systemctl','--user','show',unit+'.service',
        '-p','MainPID','-p','ActiveState','-p','SubState','-p','MemoryMax'],text=True)
    service=dict(line.split('=',1) for line in output.splitlines() if '=' in line)
    assert service['ActiveState']=='active' and int(service['MainPID'])>0
    record=dict(started_utc=R.now(),unit=unit+'.service',pid=int(service['MainPID']),root=str(ROOT),log=str(log),
        command=command,service=service,independent_histories=[1203],new_histories=0,
        source_preparations=0,new_gpu_paths=4,new_cpu_references=16,cpu_workers=2,concurrent_gpu_paths=1,
        protocol_sha256=R.sha(ROOT/'protocol.json'),queued_actual_source_validation=True,
        queued_saved_data_review=True,next_history_queued=False,
        division_due=p['config']['due'],
        source_cell_specific_claims_qualified=p['config']['source_cell_specific_claims_qualified'])
    write(ROOT/'launch.json',record);write(REPO/'docs/whole_generation_formation_launch.json',record);print(record,flush=True)


if __name__=='__main__':launch()
