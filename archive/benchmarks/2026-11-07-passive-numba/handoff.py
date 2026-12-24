"""Drain current paths before an explicitly qualified CPU backend handoff."""
import argparse,json,os,signal,subprocess,sys,time,traceback
from pathlib import Path
import dispatch_unchanged as d

def service(unit):
 r=subprocess.run(['systemctl','--user','show',unit,'--property=ActiveState,MainPID'],check=True,capture_output=True,text=True)
 return dict(x.split('=',1) for x in r.stdout.splitlines() if '=' in x)

def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--old-unit',required=True);p.add_argument('--validation',type=Path,required=True);p.add_argument('--qualification',type=Path,required=True);p.add_argument('--timeout',type=float,default=2400);a=p.parse_args()
 root=a.root.resolve();original=d.load_module('handoff_original',d.ORIGINAL);protocol=d.read(root/'protocol.json');original.verify(protocol);original.previous_code(protocol['config'])
 st=service(a.old_unit);pid=int(st['MainPID'])
 if st['ActiveState']!='active' or pid<=1:raise RuntimeError('Original service is not active with a valid main PID')
 cmd=(Path('/proc')/str(pid)/'cmdline').read_bytes().split(b'\0')
 if not (str(d.ORIGINAL).encode() in cmd and str(root).encode() in cmd and b'run' in cmd):raise RuntimeError('Original main PID identity differs')
 validation=d.read(a.validation)
 if validation.get('passed') is not True:raise ValueError('Dispatcher validation has not passed')
 for path in (Path(d.__file__).resolve(),Path(d.__file__).with_name('test_dispatch.py').resolve()):
  if validation.get('files',{}).get(str(path))!=d.sha(path):raise ValueError('Dispatcher validation source differs')
 record=dict(schema='passive-numba-safe-handoff-v1',created_utc=d.now(),old_unit=a.old_unit,old_main_pid=pid,old_cmdline=[x.decode() for x in cmd if x],protocol_sha256=d.sha(root/'protocol.json'),handoff_sha256=d.sha(__file__),timeout_seconds=a.timeout)
 d.exclusive_json(root/'handoff-request.json',record)
 stopped=killed=False;t=time.monotonic()
 def terminated(signum,frame):raise SystemExit('Handoff terminated by signal '+str(signum))
 signal.signal(signal.SIGTERM,terminated);signal.signal(signal.SIGINT,terminated);signal.signal(signal.SIGHUP,terminated)
 try:
  stopped=True;os.kill(pid,signal.SIGSTOP)
  while True:
   if (root/'handoff-cancel').exists():raise RuntimeError('Explicit handoff cancellation')
   if time.monotonic()-t>a.timeout:raise TimeoutError('Qualification/drain timeout; restore original coordinator')
   if d.sha(root/'protocol.json')!=record['protocol_sha256']:raise ValueError('Protocol changed during drain')
   original.verify(protocol)
   others=[x for x in d.original_processes(root) if x['pid']!=pid]
   qualified=a.qualification.exists()
   if qualified:
    # Revalidate report, allowed threads, exact original protocol and allpins.
    d.worker_configuration(root,protocol,[],Path(__file__).with_name('worker_numba.py').resolve(),2,a.qualification.resolve())
   d.atomic_json(root/'handoff-status.json',dict(state='draining',old_main_stopped=True,active_old_worker_pids=[x['pid'] for x in others],qualification_available=qualified,seconds=time.monotonic()-t,updated_utc=d.now()))
   if not others and qualified:break
   time.sleep(5)
  # Refuse incomplete directories and establish every saved oldcase isvalid.
  prepared,previous,complete,pending=d.preflight(root,original,2,a.validation.resolve())
  if not pending:
   os.kill(pid,signal.SIGCONT);stopped=False
   d.atomic_json(root/'handoff-status.json',dict(state='resumed_original_for_final_audit',updated_utc=d.now()))
   return 0
  for name in ('execution-amendment.json','execution-status.json','review-execution.json','execution-failure.json','execution-provenance','execution-logs'):
   if (root/name).exists():raise FileExistsError('Previous handoff evidence exists: '+name)
  d.worker_configuration(root,prepared,pending,Path(__file__).with_name('worker_numba.py').resolve(),2,a.qualification.resolve())
  blocked=signal.pthread_sigmask(signal.SIG_BLOCK,{signal.SIGTERM,signal.SIGINT,signal.SIGHUP})
  try:
   os.kill(pid,signal.SIGKILL);killed=True
  finally:signal.pthread_sigmask(signal.SIG_SETMASK,blocked)
  for _ in range(40):
   if service(a.old_unit).get('MainPID')=='0':break
   time.sleep(.25)
  d.old_service_inactive(a.old_unit)
  if d.original_processes(root):raise RuntimeError('Original processes survived termination')
  d.atomic_json(root/'handoff-status.json',dict(state='dispatching',old_main_stopped=False,old_coordinator_terminated=True,updated_utc=d.now()))
  result=d.dispatch(root,a.old_unit,2,a.validation.resolve(),publish_final=True,worker_script=Path(__file__).with_name('worker_numba.py').resolve(),threads=2,qualification=a.qualification.resolve())
  d.atomic_json(root/'handoff-status.json',dict(state='complete',passed=result['passed'],updated_utc=d.now()))
  return 0 if result['passed'] else 1
 except BaseException:
  restored=False
  if stopped and not killed:
   try:os.kill(pid,signal.SIGCONT);restored=True
   except ProcessLookupError:pass
  d.atomic_json(root/'handoff-status.json',dict(state='failed',original_coordinator_restored=restored,old_coordinator_terminated=killed,error=traceback.format_exc(),updated_utc=d.now()))
  raise
if __name__=='__main__':sys.exit(main())
