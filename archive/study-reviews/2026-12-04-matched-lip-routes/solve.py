"""One symmetric-indefinite in-core Stokes solve at a time with bounded address space."""
from pathlib import Path
import os, resource, subprocess,sys,json,time
P=Path(__file__).resolve().parent.parent/'2026-12-04-transverse-lip'
S=Path(sys.argv[1])
def limit():resource.setrlimit(resource.RLIMIT_AS,(38*2**30,38*2**30))
for name in sys.argv[2:] or ['r0','r1']:
    avail=int(next(l.split()[1] for l in open('/proc/meminfo') if l.startswith('MemAvailable:')))/2**20
    assert avail>40,(name,avail)
    env=dict(os.environ,UCX_TLS='self',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',PETSC_OPTIONS='-mat_mumps_icntl_22 0')
    env['TMPDIR']=str(S)
    print(time.ctime(),'starting',name,flush=True)
    with (S/f'{name}.log').open('w') as log:
        subprocess.run([sys.executable,str(P/'flow.py'),str(S),name],env=env,preexec_fn=limit,stdout=log,stderr=subprocess.STDOUT,check=True)
    print(time.ctime(),'completed',name,flush=True)
