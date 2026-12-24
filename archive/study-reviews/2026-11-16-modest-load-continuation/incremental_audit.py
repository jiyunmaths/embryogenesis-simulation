"""Audit immutable per-case files as they complete; bounded 20-minute watcher."""
import importlib.util,json,sys,time
from pathlib import Path
here=Path(__file__).resolve().parent;path=here/'independent_audit.py';spec=importlib.util.spec_from_file_location('continuation_auditor',path);a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
root=Path(sys.argv[1]); labels=[f'load{load}_dt{den}' for den in (8192,16384) for load in (0,1)]; done=set();start=time.monotonic()
while len(done)<len(labels) and time.monotonic()-start<1200:
 for label in labels:
  if label in done:continue
  record=root/(label+'.json');array=root/(label+'.npz')
  if not record.exists() or not array.exists():continue
  started=time.monotonic(); print('audit started',label,flush=True)
  try:
   rec=json.loads(record.read_text());r=a.audit_case(label,rec,root)
   r.pop('start');r.pop('end');r['signature']={'auditor':a.sha(path),'array':a.sha(array),'record':a.sha(record)}
   (here/('case-'+label+'.json')).write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
   print('audit finished',label,'passed',not r['errors'],'steps',r['midpoints'],'seconds',round(time.monotonic()-started,2),'errors',r['errors'],flush=True)
  except Exception as e:
   print('audit exception',label,repr(e),flush=True)
  done.add(label)
 time.sleep(2)
print('completed cases',len(done),'elapsed',round(time.monotonic()-start,2),flush=True)
if len(done)<len(labels):sys.exit(1)
