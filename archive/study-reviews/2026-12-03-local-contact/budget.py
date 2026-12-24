"""Post-hoc diagnostic. Decompose, do not correct, the registered chamber discrepancy."""
from study import *
import study
def diagnose(args):
    S,lab=args;out=S/'budget-replay';out.mkdir(exist_ok=True)
    base=Wet.geom;hist=[];curvs=[]
    def observe(self,h,r):
        result=base(self,h,r);L=self.layout
        pair=(h.copy(),r.copy());sides=result[1]-result[3]
        if hist:
            H,R,V=hist[-1]
            if np.array_equal(h,H) and np.array_equal(r,R):return result
            v=L.coords((H+h)/2,(R+r)/2)[L.t]
            vmid=(np.linalg.det(v[:,1:]-v[:,:1])*L.orient/6).reshape(2,-1).sum(axis=1)
            # On a step axial coordinates are fixed, width and height linear. Volume is quadratic.
            curvs.append(2*(V+sides-2*vmid))
        hist[:]=[(*pair,sides)];return result
    Wet.geom=observe
    try:label,reason,last,err=worker((out,lab,7.5))
    finally:Wet.geom=base
    assert last==7.5 and err is None
    a=np.load(out/(lab+'.npz'))['trace'];ref=np.load(S/(lab+'.npz'))['trace'][:len(a)]
    np.testing.assert_allclose(a,ref,rtol=0,atol=1e-11)
    q=np.diff(a[:,0])[:,None]*a[1:,[11,13]]
    err=a[0,2:4]+q.sum(axis=0)*[-1,1]-(a[-1,23:25]-a[0,23:25])-a[-1,2:4]
    b=np.sum(curvs,axis=0)
    return label,dict(end_errors=err,finite_step_swept_volume=b,instantaneous_half_residual=err-b,sum_errors=err.sum(),sum_swept_volume=b.sum(),steps=len(curvs))
if __name__=='__main__':
    S=Path(sys.argv[1])
    with ProcessPoolExecutor(max_workers=2) as pool:v=dict(pool.map(diagnose,[(S,l) for l in ['middle','clock','fine']]))
    put(S/'budget_diagnostic.json',v)
