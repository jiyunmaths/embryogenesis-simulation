"""Check saved Euler trials and accepted volume-retraction metadata."""
import hashlib,json
from pathlib import Path
import numpy as np

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-shared-gap-moving-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    result=json.loads((ROOT/'result.json').read_text());cases={}
    for label,row in result['cases'].items():
        p=ROOT/(label+'.npz');z=np.load(p);t=z['time'];x=z['x'];v=z['velocity'];gap=z['gap'];records=row['retractions'];dt=np.diff(t)
        mismatch=[];maxcorr=0.
        if len(records)!=len(dt):mismatch.append('record count')
        else:
            for i,(h,r) in enumerate(zip(dt,records)):
                err=x[i+1]-x[i]-h*v[i,:-1].reshape(x[i].shape)
                maxcorr=max(maxcorr,float(np.linalg.norm(err)))
                if abs(r['time']-t[i+1])>1e-15 or abs(np.linalg.norm(err)-r['correction_norm'])>1e-12 or abs(np.linalg.norm(err,axis=1).max()-r['maximum_vertex_correction'])>1e-12:
                    mismatch.append(f'retraction {i}')
                if abs(gap[i+1]-gap[i]-h*v[i,-1])>1e-12:mismatch.append(f'gap trial {i}')
        cases[label]={'passed':not mismatch,'mismatches':mismatch,'maximum_correction_norm':maxcorr,
                      'producer_sha256':sha(p),'steps':len(dt)}
    payload={'passed':all(v['passed'] for v in cases.values()),'cases':cases,'producer_sha256':sha(ROOT/'result.json'),'auditor_sha256':sha(__file__)}
    Path(__file__).with_name('step-reconstruction-audit.json').write_text(json.dumps(payload,indent=2)+'\n');print(json.dumps(payload,indent=2))
if __name__=='__main__':main()
