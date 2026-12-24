from common import *
import csv
import xml.etree.ElementTree as ET
from scipy.ndimage import gaussian_filter
from scipy.special import ndtr
import tifffile
from benchmarks import blastocyst_september_screen as old
from functools import lru_cache
DX=0.173333333333333; P=DX*2; Z=2.; RAD=np.sqrt(np.array([8.3973412112,17.459379616])/np.pi)
angles=[45,60,90]; orient=[0,45,90]; phases=[-.75,-.25,.25,.75]; blurs=[.95,.65,1.30]
BASE=B/'blastocyst-september-screen-v1'
def selection():
    with (BASE/'september_measurements.csv').open() as f: rr=list(csv.DictReader(f))
    out=[]
    for r in rr:
        if float(r['time_h']) not in (0,.5,1):continue
        h=r['embryo'];directory=old.locate_embryo_dir(h,B/'blastocyst-first-tests-v1',BASE)
        s=directory/(r['burst']+'__t0001_Channel_1.tif');xml=directory/(r['burst']+'__companion.ome')
        out.append((r,s,xml))
    assert len(out)==12
    return out
def prep(inputs):
    sites=[];real=[]
    for r,path,xml in inputs:
        old.guard_holdout(path);assert sha(path)==r['sha256']
        meta=ET.parse(xml).find('.//{*}Pixels')
        assert all(meta.attrib['PhysicalSize'+axis+'Unit']=='µm' for axis in 'XYZ')
        np.testing.assert_allclose([float(meta.attrib['PhysicalSize'+axis]) for axis in 'XYZ'],[DX,DX,Z])
        with tifffile.TiffFile(path) as tf:raw=np.stack([p.asarray() for p in tf.pages])
        assert raw.shape==(41,1024,1024);sig=np.stack([old.preprocess_plane(p) for p in raw])
        vox=(4*DX)**2*Z
        vv=[old.enclosed_cavities(sig,t,vox)[0] for t in old.THRESHOLDS]
        assert [len(v) for v in vv]==[int(r['t'+k+'_n_enclosed']) for k in ('1p5','1p8','2p1')]
        real.append(dict(embryo=r['embryo'],time=float(r['time_h']),clear=r['axially_untruncated']=='True',counts=[len(v) for v in vv]))
        # Sample three central sectors; try nearest grid neighbors in this fixed order.
        for o,(cy,cx) in zip(orient,[(462,462),(512,558),(567,491)]):
            for dy,dx in [(0,0),(-30,0),(30,0),(0,-30),(0,30)]:
                y,x=cy+dy,cx+dx
                # Per-row camera background taken from the bath strips used by the published screen.
                slab=raw[17:24,y-31:y+31]
                bg=np.median(np.concatenate([slab[:,:,:100],slab[:,:,-100:]],axis=2),axis=2)
                im=(slab[:,:,x-31:x+31].astype(float)-bg[:,:,None]).reshape(7,31,2,31,2).mean((2,4))
                if np.median(im)>2:break
            else:continue
            sites.append((r['embryo'],float(r['time_h']),o,im,y,x))
    return sites,real
@lru_cache(None)
def coords(n):
    xx=(np.arange(31*n)+.5-31*n/2)*P/n
    return np.meshgrid(xx,xx)
def template(a,d,o,z0,blur,n):
    # Intersection of opposed spheres; integrate the Gaussian axial PSF exactly over each axial chord.
    h=d/2;R=(a*a+h*h)/(2*h);c=R-h
    x,y=coords(n);s=np.sin(np.deg2rad(o));t=np.cos(np.deg2rad(o))
    ap=R*R-(x-c*s)**2-y*y;am=R*R-(x+c*s)**2-y*y
    xp=np.sqrt(np.maximum(ap,0));xm=np.sqrt(np.maximum(am,0))
    hi=z0+np.minimum(c*t+xp,-c*t+xm);lo=z0+np.maximum(c*t-xp,-c*t-xm)
    good=(am>0)&(ap>0)&(hi>lo);z=(np.arange(7)-3)[:,None,None]*Z
    im=(ndtr((hi-z)/blur)-ndtr((lo-z)/blur))*good
    im=gaussian_filter(im,(0,.30*n/P,.30*n/P))
    return im.reshape(7,31,n,31,n).mean((2,4)).astype('f')
def project(a):return (a-a.mean(axis=(-1,-2),keepdims=True)).reshape(-1)
def noise(a):
    v=np.diff(a,axis=2);return max(.25,np.median(abs(v-np.median(v)))/(.67449*np.sqrt(2)))
def main(S):
    inp=selection();lock(S,'imaging',[Path(__file__),Path(old.__file__),BASE/'september_measurements.csv']+[i[2] for i in inp],
      dict(input_digests=[r['sha256'] for r,_,_ in inp],sites_yx=[[462,462],[512,558],[567,491]],grid='r=.875:0.125:3.125, full depth=0.75:0.25:5.5 (d<=2r), z=-1:0.25:1; true image 4 and fitting image 2 subpixels per binned axis',score=5))
    sites,real=prep(inp);put(S/'early_stacks.json',real)
    rows=[];qc=[]
    for o in orient:
        params=[(r,d,z) for r in np.arange(.875,3.13,.125) for d in np.arange(.75,5.51,.25) if d<=2*r for z in np.arange(-1,1.01,.25)]
        bank=np.stack([project(template(r,d,o,z,.95,2)) for r,d,z in params]);bank/=np.linalg.norm(bank,axis=1)[:,None]
        keys=[(r,d,o,z,b) for r in RAD for d in [2*r*np.tan(np.deg2rad(ang/2)) for ang in angles] for z in phases for b in blurs]
        templates=[template(*k,4) for k in keys]
        for idx in (0,17,37,60):
            other=template(*keys[idx],8);qc.append(float(np.linalg.norm(templates[idx]-other)/np.linalg.norm(other)))
        def score(images,labels):
            mat=bank@np.ascontiguousarray(np.stack(images,axis=1),dtype='f')
            inds=np.argmax(mat,axis=0)
            for i,k in enumerate(inds):
                label=labels[i];a,d,z=params[k]
                rows.append(dict(**label,fit_r=a,fit_d=d,fit_z=z,score=float(mat[k,i])/label['sigma']))
        for emb,t,ori,im,y,x in sites:
            if ori!=o:continue
            imgs=[];labs=[]
            for k,pat in zip(keys,templates):
                r,d,_,z,b=k
                image=im-.75*np.maximum(im,0)*pat
                imgs.append(-project(image));labs.append(dict(embryo=emb,t=t,orientation=o,x=x,y=y,truth_r=r,truth_d=d,z=z,blur=b,kind='injected',sigma=noise(im)))
            imgs.append(-project(im));labs.append(dict(embryo=emb,t=t,orientation=o,x=x,y=y,truth_r=0,truth_d=0,z=0,blur=0,kind='blank',sigma=noise(im)))
            score(imgs,labs)
        imgs=[];labs=[]
        for k,pat in zip(keys,templates):
            r,d,_,z,b=k
            if b==.95:
                imgs.append(project(40*pat));labs.append(dict(embryo='clean',t=0,orientation=o,x=0,y=0,truth_r=r,truth_d=d,z=z,blur=b,kind='noiseless',sigma=.25))
        score(imgs,labs)
        print('imaging orientation',o,'completed',flush=True)
    with (S/'image_trials.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    put(S/'image_qc.json',dict(sites=len(sites),stacks=len(real),max_template_refinement_relative_l2=max(qc),
        radii=RAD,depth_range=[min(k[1] for k in keys),max(k[1] for k in keys)],lens_volumes_um3=[np.pi*(r*np.tan(np.deg2rad(ang/2)))*(3*r*r+(r*np.tan(np.deg2rad(ang/2)))**2)/3 for r in RAD for ang in angles]))
if __name__=='__main__':main(Path(sys.argv[1]))
