"""Independent physical-coordinate mesh and enclosed-volume readback."""
import sys
from pathlib import Path
import numpy as np
old=Path(__file__).resolve().parent.parent/'2026-12-03-shape-readiness'
sys.path.insert(0,str(old))
from fixture import solid

def measure(h,r,V,Xvol,res=12,check=False):
    x=np.linspace(-6,6,12*res+1);z=np.linspace(-1.5,1.5,8*res+1)
    X,Z=np.meshgrid(x,z,indexing='ij');k=len(h)-1;s=np.linspace(-1,1,h.shape[1]);ids=(np.clip(x,-1,1)+1)*k/2
    gap=np.zeros_like(X)
    for i,idx in enumerate(ids):
        j=int(np.floor(idx));u=idx-j;j2=min(k,j+1)
        # Interpolate the material surface, then read the height in physical coordinates.
        rad=(1-u)*r[j]+u*r[j2];depth=(1-u)*h[j]+u*h[j2]
        gap[i]=np.interp(z,np.where(s<0,s*rad[0],s*rad[1]),depth,left=0,right=0)*np.clip((2.5-abs(x[i]))/1.5,0,1)
    bell=np.where((abs(X)>1)&(abs(X)<5.5),np.sin(np.pi*(abs(X)-1)/4.5)**2,0.)
    gap+=np.where(X<=0,V[0],V[1])*bell*np.maximum(0,1-(Z/1.05)**2)/(2.25*4*1.05/3)
    pillow=1-(Z/1.5)**2
    top=3+.5*np.sin(np.pi*(X+6)/12)**2*pillow
    bottom=-3-np.where(X<0,6-Xvol,6+Xvol)/12*np.sin(np.pi*X/6)**2*pillow
    cells=[solid(x,z,gap/2,top,check)]
    for side in [x<=0,x>=0]:cells.append(solid(x[side],z,bottom[side],-gap[side]/2,check))
    fluid=solid(x,z,-gap/2,gap/2,False);envelope=solid(x,z,bottom,top,check)
    return dict(cells=cells,water=fluid,partition=abs(envelope-sum(cells)-fluid)/envelope,
        cell_error=np.max(abs(np.array(cells)/[108,54,54]-1)),water_error=abs(fluid/12-1),
        clearance=min((top-gap/2).min(),(-gap/2-bottom).min()),dry=bool(np.max(np.abs(np.r_[gap[0],gap[-1],gap[:,0],gap[:,-1]]))<1e-14))
