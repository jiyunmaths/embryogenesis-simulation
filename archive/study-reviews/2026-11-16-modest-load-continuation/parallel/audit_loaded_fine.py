"""Independent concurrent execution of the unchanged continuation auditor."""
import hashlib,importlib.util,json,resource,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent; audit=HERE.parent/'independent_audit.py'; spec=importlib.util.spec_from_file_location('existing_auditor',audit);a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
root=Path(sys.argv[1]);label='load1_dt16384';array=root/(label+'.npz');record=root/(label+'.json');pins={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in (array,record,audit,Path(__file__).resolve())}
start=time.monotonic(); result=a.audit_case(label,json.loads(record.read_text()),root); result.pop('start');result.pop('end');result['elapsed_seconds']=time.monotonic()-start;result['source_hashes']=pins;result['pins_unchanged']=all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in pins.items());result['rlimit_as']=resource.getrlimit(resource.RLIMIT_AS)[0];result['scope']='All saved clocks, energies, work and midpoint dissipation; all reaction/multiplier and stored residual checks; independent force/retraction and embedding sampled at stride 16, boundaries and near-release.'
(HERE/(label+'-audit.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2),flush=True);sys.exit(bool(result['errors']) or not result['pins_unchanged'])
