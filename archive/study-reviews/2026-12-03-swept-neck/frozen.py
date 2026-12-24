from kernel import *
from ordered import Ordered
from math import factorial
from scipy.sparse import vstack
def slice_parts(G,a):
    W=G.W;L=W.layout;t=W.t;hi=G.ii[t]!=G.sl[:,None];b=hi.sum(1);lo=4-b
    density=np.array([0]+[6*a**(j-1)*(1-a)**(3-j)/(factorial(j-1)*factorial(3-j)) for j in (1,2,3)])[b]
    area=G.vol*density/np.diff(L.xx)[G.sl]
    w=np.where(hi,a/b[:,None],(1-a)/lo[:,None])
    lin=coo_matrix(((area[:,None]*w).ravel(),(np.repeat(G.sl,4),t.ravel())),shape=(L.n,W.N)).tocsr()
    bb=area*256*np.array([0]+[(a**j)*((1-a)**(4-j))*factorial(j-1)/factorial(2*j-1)*factorial(3-j)/factorial(7-2*j) for j in (1,2,3)])[b]
    return lin,bb
def held(W,G):
    N=W.N;L=W.layout;n=L.n;M=assemble(G.x,W.t,MU)[0]
    if not W.path or W.nc!=1:raise ValueError('requires a connected test geometry')
    lin,bb=slice_parts(G,.5)
    kb=G.vol*(256*6/5040)/G.bubble_scale
    V=lin-csc_matrix(G.ports[:-1]);pg=coo_matrix(((-bb[:,None]*G.bubble_scale[:,None]*G.g[:,:,0]).ravel(),(np.repeat(G.sl,4),W.t.ravel())),shape=(n,N)).tocsr()
    C=hstack([V,csc_matrix((n,2*N)),pg],format='csc');B=G.B;D=diags(-np.bincount(G.sl,bb*bb/kb,minlength=n))
    A=bmat([[M,B.T,C.T],[B,None,csc_matrix((B.shape[0],n))],[C,csc_matrix((n,B.shape[0])),D]],format='csc')
    free=np.r_[np.tile(~W.wall,3),np.ones(N+B.shape[0]+n,bool)]
    rhs=np.zeros(A.shape[0]);rhs[:N]=(G.ports[0]+G.ports[-1])*.5
    u=np.zeros_like(rhs);u[free]=Ordered(A[free][:,free].tocsc(),B.shape[0]+n).solve(rhs[free])
    q=G.ports@u[:N];bub=-G.bubble_scale*(u[3*N:4*N][W.t]*G.g[:,:,0]).sum(1)-bb*u[-n:][G.sl]/kb
    def measure(a):
        w,b=slice_parts(G,a);return w@u[:N]+np.bincount(G.sl,b*bub,minlength=n)
    return q,measure(.5),np.array([measure(.25),measure(.75)])
def main(S):
    z=np.load(S/'end3.npz');L=Grid(z['x'],z['s'],int(z['k']));result={}
    for t in (7.6,8,16):
        rows=np.where(z['shape_time']==t)[0]
        if not len(rows):continue
        h,r=z['h'][rows[0]],z['r'][rows[0]];W=Wet(L,h)
        if not W.path or W.nc!=1:result[str(t)]={'not_eligible':True};continue
        G=Geometry(W,h,r);p,m,c=held(W,G);g=(p[0]+p[-1])/2
        orig=z['probe'][np.where(z['probe_time']==t)[0][0],:];g0=(orig[0]+orig[L.n])/2
        result[str(t)]=dict(G=g,original_G=g0,change=(g-g0)/g0,mesh=p,imposed_half=m,independent_quarters=c,max_relative_quarter_discrepancy=float(np.max(abs(c-g))/max(abs(g),1e-300)),pass_quarters=bool(np.max(abs(c-g))<=max(1e-12,.05*abs(g))))
    put(S/'frozen_checks.json',result)
if __name__=='__main__':main(Path(sys.argv[1]))
