"""Same-physics finer-clock follow-up to the loaded bonded doublet panel."""
import argparse
import json
from pathlib import Path
import traceback
import numpy as np
from benchmarks.deformable_loaded_contact import one, sha, write_json

ROOT=Path(__file__).resolve().parents[1]
OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-loaded-contact-v1')
PROTOCOL=ROOT/'docs/deformable_loaded_contact_finer_protocol.md'

def run(output, audit_path):
    out=Path(output); out.mkdir(parents=True,exist_ok=False)
    old=json.loads((OLD/'result.json').read_text()); audited=json.loads(Path(audit_path).read_text())
    audit_script=Path(audit_path).with_name('independent_audit.py')
    if (audited.get('producer_sha256')!=sha(OLD/'result.json') or not isinstance(audited.get('cases'),dict)
        or audited.get('auditor_sha256')!=sha(audit_script)):
        raise ValueError('initial panel independent audit required before reuse')
    if old['pins_before']!=old['pins_after'] or any(sha(p)!=h for p,h in old['pins_before'].items()):
        raise ValueError('initial panel provenance changed')
    paths=[Path(__file__).resolve(),PROTOCOL,OLD/'result.json',Path(audit_path),audit_script]
    rows={};sources={}
    for n in (16,32):
        for enabled in (False,True):
            name=f'load{int(enabled)}_n{n}_dt16384';p=OLD/(name+'.npz')
            row=old['cases'][name]
            check=audited['cases'].get(name,{})
            if (not all(row['gates'].values()) or sha(p)!=row['sha256'] or
                not check.get('audit_passed') or not check.get('reconstructed') or
                not check.get('producer_gates_reproduced') or check.get('array_sha256')!=sha(p)):
                raise ValueError('reused case is unqualified: '+name)
            paths.append(p);rows[name]=row;sources[name]=str(OLD)
    pins=dict(old['pins_before']);pins.update({str(p):sha(p) for p in paths})
    errors={}
    for n in (16,32):
        for enabled in (False,True):
            name=f'load{int(enabled)}_n{n}_dt32768'
            try: rows[name]=one(n,32768,enabled,out,pins);sources[name]=str(out.resolve())
            except Exception as exc:errors[name]={'message':str(exc),'traceback':traceback.format_exc()}
            write_json(out/'progress.json',{'cases':rows,'errors':errors,'sources':sources})
    pairs={}
    for n in (16,32):
        for den in (16384,32768):
            names=[f'load{i}_n{n}_dt{den}' for i in (0,1)]
            if not all(name in rows and rows[name]['gates']['complete'] for name in names):continue
            with np.load(Path(sources[names[0]])/(names[0]+'.npz')) as a, np.load(Path(sources[names[1]])/(names[1]+'.npz')) as b:
                rim=a['rim']; response=float((b['areas'][-1]-a['areas'][-1])/a['areas'][0])
                d=b['states'][-1,rim]-a['states'][-1,rim];distance=float(np.sqrt(np.mean(np.sum(d*d,axis=1))))
            pairs[f'{n}_{den}']={'response':response,'rim_rms':distance,'passed':bool(abs(response)>=1e-7 and distance>=1e-6)}
    checks={}
    for n in (16,32):
        if all(f'{n}_{d}' in pairs for d in (16384,32768)):
            error=abs(pairs[f'{n}_16384']['response']-pairs[f'{n}_32768']['response'])
            checks[f'time_{n}']={'difference':error,'passed':error<=1e-5}
    for den in (16384,32768):
        if all(f'{n}_{den}' in pairs for n in (16,32)):
            a,b=(pairs[f'{n}_{den}']['response'] for n in (16,32));smaller=min(abs(a),abs(b));rel=abs(a-b)/smaller if smaller else None
            checks[f'space_{den}']={'relative_difference':rel,'same_sign':a*b>0,'passed':bool(smaller>=1e-7 and a*b>0 and rel<=.5)}
    after={p:sha(p) for p in pins};result={'pins_before':pins,'pins_after':after,'cases':rows,'sources':sources,'errors':errors,'pairs':pairs,'checks':checks}
    result['passed']=bool(after==pins and not errors and len(rows)==8 and len(pairs)==4 and len(checks)==4 and all(all(row['gates'].values()) for row in rows.values()) and all(p['passed'] for p in pairs.values()) and all(c['passed'] for c in checks.values()))
    write_json(out/'result.json',result)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--audit',required=True);args=p.parse_args();run(args.output,args.audit)
