"""Read-only final verification independent of the evolution driver."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main(S):
    for name in ['receipt','short_clock_receipt','near_receipt']:
        data=json.loads((S/(name+'.json')).read_text())
        for file,expected in data['files'].items():assert digest(file)==expected,file
    raw=json.loads((S/'near_comparison.json').read_text())
    pairs=[('spatial','near-middle-0.0015625','near-fine-0.0015625'),('clock','near-fine-0.003125','near-fine-0.0015625')]
    out={}
    for name,k1,k2 in pairs:
        r1,r2=raw[k1],raw[k2];v={}
        for a,b in zip(r1['windows'],r2['windows']):
            assert a['time']==b['time']
            v[str(a['time'])]=dict(path_agrees=a['path']==b['path'],touch_agrees=(a['dry_sites']>0)==(b['dry_sites']>0),dry_area_agrees=(a['dry_area']>0)==(b['dry_area']>0))
            for f,atol in dict(left_volume=.01,right_volume=.01,through_transfer=.01,peak_gap=.01,min_area=.01,relative_conductance=.001).items():
                e=abs(a[f]-b[f]);tol=max(atol,.05*max(abs(a[f]),abs(b[f])));v[str(a['time'])][f]=dict(difference=e,tolerance=tol,passes=e<=tol)
        out[name]=v
    for lab in ['coarse','middle','fine','clock']:
        z=np.load(S/(lab+'.npz'));t=z['trace'];p=z['probes'];n,m,k=map(int,z['grid'][:3])
        assert t[-1,0]==16 and np.all(np.diff(t[:,0])>0) and np.all(np.isfinite(t)) and np.all(np.isfinite(p))
        assert len(t)==round(9/z['grid'][3])+1 and t[:,15].max()<1e-8
        assert np.all(t[:,1:4]>0) and np.all(t[:,10]==1) and np.all(t[:,9]==0) and np.min(t[1:,16])>=0
        # Ends, chamber, and geometry facts assessed independently of the scoring report.
        gap=z['geom'][-1][:(n+1)*(m+1)].reshape(n+1,m+1)
        assert np.min(gap)==0 and np.all(gap[1:-1,1:-1]>0)
        assert ((gap[0,1:-1]>0).sum(),(gap[-1,1:-1]>0).sum())==(1,1)
    (S/'near_refinement.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]))
