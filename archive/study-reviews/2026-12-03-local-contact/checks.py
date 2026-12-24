from study import *
from direct import metrics
from stokes import mesh,solve
from scipy.sparse import eye
def run():
    n,m,k=6,12,4;s=np.linspace(-1,1,m+1);h=np.tile(.33*(1-s*s),(n+1,1));r=np.full((n+1,2),.83);L=Layout(n,m,k)
    out={}
    for name in ['open','corner','patch','bypass','plug']:
        y=h.copy()
        if name=='corner':y[0,1]=0
        if name=='patch':y[2:5,2:6]=0
        if name in ['bypass','plug']:y[3,:]=0
        if name=='bypass':y[3,2:5]=h[3,2:5]
        W=Wet(L,y);x,stores,ports,sh,dv,areas=W.geom(y,r);M,_=assemble(x,W.t,MU);q=W.probe(M,ports)
        print(name,W.path,W.nc,q,flush=True)
        assert W.path==(name!='plug') and np.isclose(q[-1],q[0],atol=1e-10)
        assert (q[0]>1e-6 if name!='plug' else max(abs(q))<1e-10)
        if name=='open':
            args=(y,r,y*0,r*0);orig=solve(args,(n,m,k))['static']['flow'];np.testing.assert_allclose(q,orig,rtol=1e-10)
            x0,t,tr,nv,*_=mesh(*args,n,m,k);other=metrics(x0,t,tr,nv,n)
            np.testing.assert_allclose(stores,other[0]);np.testing.assert_allclose(sh,other[2])
        if name=='patch':assert L.dry_area(y,r)>0
        out[name]=dict(conductance=q[0],connected=W.path,components=W.nc)
    v,a,re,_=bound(eye(3,format='csc'),np.array([-3.,1.,-2.]),np.array([0,1]),np.array([.1,0.]),.1)
    np.testing.assert_allclose(v,[-1,0,-2]);np.testing.assert_allclose(re,[2,-1])
    return out
if __name__=='__main__':put(Path(sys.argv[1])/'checks.json',run())
