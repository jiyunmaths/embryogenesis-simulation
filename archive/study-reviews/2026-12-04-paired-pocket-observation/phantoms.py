"""Generate moving pairs independently of the image detector. Coordinates z,y,x in micrometres."""
from prepare import SP,SITE
from scipy.ndimage import gaussian_filter
from scipy.special import ndtr
import numpy as np
GEOMS=[(1.6,2),(2.4,2),(2.4,4),(4,2),(4,4),(4,8),(6,2),(6,4),(6,8),(9,10),(12,14)]
GAPS=(.5,2,5); AXES=('lateral','axial')
def volume(r,d):
    h=d/2
    return np.pi*h*(3*r*r+h*h)/3
def positions(site,r,d,g,axis,k):
    iz,iy,ix=SITE[site];center=np.array([iz,iy-64,ix-64])*SP
    center+=np.array([[-.8,-.45,-.25,.25,.45,.8][site],.22*(site%2),.31*(site%3)])
    sep=np.array([0,0,2*r+g]) if axis=='lateral' else np.array([d+g,0,0])
    drift=k*np.array([.10*(-1)**site,.18*(-1)**(site//2),.13])
    return np.array([center+drift-sep/2,center+drift+sep/2])
def amplitudes(site,k,kind,sign):
    boundary=1+site%3
    amp=np.clip(.36*(boundary+.5-k),-.35,.35)
    return sign*(amp if kind=='cross' else abs(amp))
def lens(shape,c,r,d,blur=.95,sub=2):
    # Exact axial PSF integral for the two spherical caps and midpoint lateral quadrature.
    ext=np.array([d/2+4*blur+SP[0],r+2.2,r+2.2]);b=tuple(slice(max(0,int(np.floor(lo))),min(n,int(np.ceil(hi))+1)) for lo,hi,n in zip((c-ext)/SP,(c+ext)/SP,shape))
    nz,ny,nx=[s.stop-s.start for s in b];assert min(nz,ny,nx)>0
    y=(np.arange(ny*sub)/sub+.5/sub-.5+b[1].start)*SP[1]-c[1];x=(np.arange(nx*sub)/sub+.5/sub-.5+b[2].start)*SP[2]-c[2]
    z=((np.arange(nz)+b[0].start)*SP[0]-c[0])[:,None,None];h=d/2;R=(r*r+h*h)/(2*h);hh=np.maximum(0,np.sqrt(np.maximum(0,R*R-y[:,None]**2-x[None,:]**2))-(R-h))
    pat=(ndtr((hh[None]-z)/blur)-ndtr((-hh[None]-z)/blur)).astype('f4')
    pat=gaussian_filter(pat,(0,.3*sub/SP[1],.3*sub/SP[2]))
    block=lambda a:a.reshape(nz,ny,sub,nx,sub).mean((2,4))
    prop=block(np.maximum(0,np.minimum(hh,z+SP[0]/2)-np.maximum(-hh,z-SP[0]/2))/SP[0])
    return b,block(pat),prop>=.25
