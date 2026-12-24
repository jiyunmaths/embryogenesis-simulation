import numpy as np
def integrate(xyz,vel,pos):
    # Polygonal intersection on each tetrahedron. Evaluate its own affine velocity.
    xx=xyz[:,:,0];ids=(xx.min(1)<pos)&(xx.max(1)>pos);v=xyz[ids];u=vel[ids,:,0];low=v[:,:,0]<pos;total=area=0.
    for n in (1,2,3):
        mask=low.sum(1)==n
        if not np.any(mask):continue
        a=np.argsort(~low[mask],axis=1);j=np.arange(len(a))[:,None];p=v[mask][j,a];w=u[mask][j,a]
        p0=p[:,:n,None];p1=p[:,None,n:];d=(pos-p0[:,:,:,0])/(p1[:,:,:,0]-p0[:,:,:,0]);pts=(p0[:,:,:,1:]+d[:,:,:,None]*(p1[:,:,:,1:]-p0[:,:,:,1:])).reshape(len(p),-1,2)
        val=(w[:,:n,None]+d*(w[:,None,n:]-w[:,:n,None])).reshape(len(p),-1)
        pts-=pts.mean(1,keepdims=True);order=np.argsort(np.arctan2(pts[:,:,1],pts[:,:,0]),axis=1);pts=pts[j,order];val=val[j,order];nxt=np.roll(pts,-1,axis=1)
        tri=np.abs(pts[:,:,0]*nxt[:,:,1]-pts[:,:,1]*nxt[:,:,0])/2;area+=tri.sum()
        total+=np.sum(tri*(val.mean(1,keepdims=True)+val+np.roll(val,-1,axis=1))/3)
    return total,area
def port(xyz,vel,pos):
    on=xyz[:,:,0]==pos;valid=on.sum(1)==3;k=np.argsort(~on[valid],axis=1)[:,:3];j=np.arange(len(k))[:,None];p=xyz[valid][j,k];u=vel[valid][j,k,0]
    area=np.abs((p[:,1,1]-p[:,0,1])*(p[:,2,2]-p[:,0,2])-(p[:,2,1]-p[:,0,1])*(p[:,1,2]-p[:,0,2]))/2
    return area@u.mean(1),area.sum()
