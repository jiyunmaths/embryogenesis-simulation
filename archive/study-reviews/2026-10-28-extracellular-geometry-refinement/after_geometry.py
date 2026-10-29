"""Run the authorized CPU replay and audit after successful GPU recording."""
from pathlib import Path
import json,subprocess,sys,time,hashlib,traceback
from datetime import datetime,timezone

here=Path(__file__).resolve().parent
root=Path(json.loads(Path('docs/extracellular_geometry_refinement_config.json').read_text())['root'])
read=lambda f:json.loads(Path(f).read_text())
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
def write(path,value):
    path=Path(path);tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)

def main():
    started=time.monotonic()
    pinned={str(here/name):sha(here/name) for name in ('after_geometry.py','replay.py','review.py','report.py')}
    write(here/'queue-protocol.json',dict(created_utc=datetime.now(timezone.utc).isoformat(),files=pinned,root=str(root)))
    while not (root/'geometry-summary.json').exists():
        state=read(root/'status.json')['state']
        if state=='stopped':raise RuntimeError('Geometry recording stopped; chemistry not launched')
        if time.monotonic()-started>4*3600:raise TimeoutError('Geometry wait exceeded four hours')
        time.sleep(30)
    assert read(root/'geometry-summary.json')['passed']
    for path,h in pinned.items():assert sha(path)==h,path
    for name,args,stage in [
        ('replay.py',['prepare','--root',str(root)],'chemical_preparation'),
        ('replay.py',['run','--root',str(root)],'chemical_replay'),
        ('review.py',['--root',str(root/'chemistry'),'--output',str(here/'review.json')],'independent_review'),
        ('report.py',[],'assessment')]:
        write(root/'status.json',dict(state=stage,updated_utc=datetime.now(timezone.utc).isoformat()))
        with open(here/(stage+'.log'),'x') as log:
            subprocess.run([sys.executable,'-u',str(here/name),*args],stdin=subprocess.DEVNULL,stdout=log,stderr=subprocess.STDOUT,check=True)
    review=read(here/'review.json')
    write(root/'status.json',dict(state='complete_reviewed',passed=review['all_gates_passed'],updated_utc=datetime.now(timezone.utc).isoformat(),assessment='docs/extracellular_geometry_refinement_assessment.json'))

if __name__=='__main__':
    try:main()
    except BaseException as error:
        write(here/'queue-failure.json',dict(error=repr(error),traceback=traceback.format_exc()))
        write(root/'status.json',dict(state='stopped',error=repr(error)));raise
