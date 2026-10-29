"""Run the registered live stage, then the independent audit and report."""
from pathlib import Path
import json,os,subprocess,sys,traceback
from datetime import datetime,timezone

here=Path(__file__).resolve().parent
c=json.loads(Path('docs/online_regulation_config.json').read_text());root=Path(c['root'])
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
try:
    for stage,script,args in [('online','run.py',['run','--root',str(root)]),
                              ('audit','review.py',['--root',str(root)]),('report','report.py',[])]:
        with (here/(stage+'.log')).open('x') as log:
            subprocess.run([sys.executable,'-u',str(here/script),*args],env=env,
                           stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,check=True)
except BaseException as error:
    failure=dict(state='stopped',stage=stage,error=repr(error),traceback=traceback.format_exc(),
                 updated_utc=datetime.now(timezone.utc).isoformat())
    (here/'pipeline-failure.json').write_text(json.dumps(failure,indent=2)+'\n')
    (root/'pipeline-status.json').write_text(json.dumps(failure,indent=2)+'\n')
    raise
