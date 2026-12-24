from kernel import *
def tests():
    dic={}
    for name in ['ellipse','plug','bypass']:
        n,m,k=8,16,5
        x=np.linspace(-1,1,n+1);s=np.sin(np.linspace(-1,1,m+1)*np.pi/2)
        L=Grid(x,s,k);h=np.tile(.44*np.sqrt(np.maximum(0,1-s*s)),(n+1,1));r=np.full((n+1,2),.85)
        if name!='ellipse':
            h[n//2]=0
            if name=='bypass':h[n//2,4:9]=.2
        W=Wet(L,h);G=Geometry(W,h,r);p,c=probe(G,assemble(G.x,W.t,MU)[0])
        g=np.mean(p[[0,-1]])
        dic[name]=dict(path=W.path,G=g,mesh_spread=np.ptp(p),half_spread=max(abs(c-g)),p=p,c=c)
        assert max(abs(p-g))<1e-10
        if name=='ellipse':
            exact=np.pi*.85**3*.22**3/(4*MU*2*(.85**2+.22**2));dic[name]['exact']=exact
            assert abs(g/exact-1)<.10 and max(abs(c/g-1))<.05
        if name=='plug':assert not W.path and max(abs(np.r_[p,c]))<1e-10
        if name=='bypass':assert W.path and g>0
    return dic
if __name__=='__main__':put(Path(sys.argv[1])/'checks.json',tests())
