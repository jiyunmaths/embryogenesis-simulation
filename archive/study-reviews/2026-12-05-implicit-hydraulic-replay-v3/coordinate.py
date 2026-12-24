"""Run registered audits after the numerical workers finish; no acceptance of partial runs."""
import json
from pathlib import Path
import subprocess
import sys
import time

P=Path(__file__).resolve().parent
folders=[P/f'BDF-{h:g}-{f:g}-48' for h,f in ((.01,1),(.005,1),(.0025,1),(.005,.1))]
def write(value):
 target=P/'pipeline-status.json';temp=P/'pipeline-status.tmp';temp.write_text(json.dumps(value,indent=2)+'\n');temp.replace(target)

def read(path):
 try: return json.loads(path.read_text())
 except (FileNotFoundError,json.JSONDecodeError): return None

def ready(folder):
 value=read(folder/'summary.json')
 return bool(value and value.get('complete') and value.get('runner_sha256'))

def main():
 started=time.monotonic()
 while not all(ready(x) for x in folders):
  status=[]
  for folder in folders:
   row=read(folder/'progress.json') or dict(state='updating or queued')
   row['branch']=folder.name;status.append(row)
  if 'Traceback (most recent call last)' in (P/'run.log').read_text():
   write(dict(state='failed',stage='replay',branches=status));raise RuntimeError('Replay failed; audits not qualified')
  if time.monotonic()-started>6*3600:
   write(dict(state='incomplete',stage='replay',branches=status));raise TimeoutError('Six-hour coordinator limit')
  write(dict(state='running',stage='replay',branches=status));time.sleep(20)
 write(dict(state='running',stage='final audits'))
 try:
  subprocess.run([sys.executable,str(P/'finish.py')],check=True)
 except Exception as error:
  write(dict(state='failed',stage='final audits',error=repr(error)));raise
 print('Registered replay and audit pipeline finished',flush=True)

if __name__=='__main__':main()
