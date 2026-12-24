"""Known truth independent of the movie backgrounds. Also verify every count from the trial files."""
from assay import *
from observe import lead,brackets
def reference():
    # Hard, uniform ellipsoids sampled at native voxel centers, independent of the injection generator.
    sh=(25,64,67);zz,yy,xx=np.indices(sh)*SP[:,None,None,None];cent=np.array([[24,19,14],[24,19,30]])
    def scene(kind):
        layers=[]
        for k in range(6):
            a=[.35,.32,.18,-.18,-.32,-.35][k]; a=abs(a) if kind=='no_cross' else a
            f=np.full(sh,30.,np.float32)
            for j,(z,y,x) in enumerate(cent.copy()):
                if kind=='single' and j:continue
                x=(14+(k if j==0 else -k)*1.5 if j==0 else 30-k*1.5) if kind=='merge' else x
                if kind=='clip' and j==1:z=24 if k<2 else 0
                kk=(1+[1,-1][j]*a)**(1/3);mask=((zz-z)/(4.7*kk))**2+((yy-y)/(5.2*kk))**2+((xx-x)/(5.2*kk))**2<1
                f[mask]=3
            layers.append(segment(f))
        tr,v,_,why=track(layers,cent);return dict(frames=len(tr),events=brackets(v),reason=why)
    result={a:scene(a) for a in ['cross','no_cross','merge','clip','single']}
    assert result['cross']['events']==[(2,3,-1)] and result['cross']['frames']==6
    assert result['no_cross']['events']==[] and result['no_cross']['frames']==6
    assert all(result[k]['frames']<6 and not result[k]['events'] for k in ['merge','clip','single'])
    assert brackets([(4,2),(2,2),(2,4),(4,2)])==[] and brackets([(4,2),(2,2),(2,4),(2,4)])==[(0,2,-1)]
    return result
def main(S):
    q=[];cen=np.array([20.65,18.33,17.77])
    for r,d in GEOMS:
        b,p,_=lens((23,64,64),cen,r,d,.95,2);b2,p2,_=lens((23,64,64),cen,r,d,.95,6);assert b==b2
        q.append(dict(r=r,d=d,l2=float(np.linalg.norm(p-p2)/np.linalg.norm(p2)),integrated_signal_relative=float(abs(np.sum(p2)*SP.prod()/volume(r,d)-1))))
    put(S/'independent_controls.json',dict(clean=reference(),forward=q))
if __name__=='__main__':main(Path(sys.argv[1]))
