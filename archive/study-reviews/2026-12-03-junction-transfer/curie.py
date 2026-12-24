"""Screen the independent movie using only ordered start images before a forecast."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np
from scipy import ndimage
import tifffile
from forecast import HERE, PREV, digest, record, LOCK
import sys
sys.path.insert(0,str(PREV))
from test_movie import map_ids,track
from curie_screen import qc

URL='https://ressources.curie.fr/frackening/Fig%201-4%20-%20S3-4-5/170907_e1.tif'
ETAG='"5cab07e8-e4dd6582"'
LENGTH=3839714690

def geometry(raw):
    head=raw/'170907_e1.header_full'
    with tifffile.TiffFile(head) as tif:
        p=tif.pages[0]; ij=tif.imagej_metadata
        assert ij['frames']==158 and ij['slices']==26 and ij['finterval']==600.06 and ij['spacing']==2
        assert p.shape==(721,648) and p.dataoffsets==(468428,) and p.databytecounts==(934416,)
        assert p.compression==1 and p.dtype==np.uint16 and tif.byteorder=='>'
        labels=ij['Labels']; assert len(labels)==4108
        for t in (0,1,157):
            for z in (0,25):
                assert f'z:{z+1}/26;' in labels[t*26+z] and f't:{t+1}/' in labels[t*26+z]
        spacing=np.array([ij['spacing']]+[4*p.tags[a+'Resolution'].value[1]/p.tags[a+'Resolution'].value[0] for a in 'YX'])
        return p.dataoffsets[0],26*p.databytecounts[0],spacing

def fetch(raw,i):
    offset,size,_=geometry(raw)
    dest=raw/f'curie{i:03d}.bin'
    if dest.exists():
        assert dest.stat().st_size==size
        return dest
    lo=offset+i*size; hi=lo+size-1
    for trial in range(3):
        try:
            req=Request(URL,headers={'Range':f'bytes={lo}-{hi}','If-Match':ETAG})
            with urlopen(req,timeout=90) as r:
                assert r.status==206 and r.headers['Content-Range']==f'bytes {lo}-{hi}/{LENGTH}' and r.headers['ETag']==ETAG
                data=r.read(size+1);assert len(data)==size
            tmp=dest.with_suffix('.part');tmp.write_bytes(data);tmp.replace(dest);return dest
        except OSError:
            if trial==2:raise

def measure(raw,i):
    p=fetch(raw,i);_,_,s=geometry(raw)
    a=np.memmap(p,dtype='>u2',mode='r',shape=(26,721,648))
    sig=a[:,:720].reshape(26,180,4,162,4).mean(axis=(2,4))
    sig=ndimage.gaussian_filter(sig,(0,1.2,1.2))
    ny,nx=sig.shape[1:]; y,x=np.ogrid[:ny,:nx]
    corners=((y<ny//8)|(y>=ny-ny//8))&((x<nx//8)|(x>=nx-nx//8))
    sig-=np.median(sig[:,corners],axis=1)[:,None,None]
    noise=max(.5,1.4826*np.median(abs(sig[:,corners])))
    labs={}
    for t in (2,3,4):
        v=track.ranked_components(sig,t*noise,s.prod())
        keep=[r for r in range(1,int(v.max())+1) if np.any(v==r,axis=(1,2)).sum()>=3]
        lut=np.zeros(int(v.max())+1,int);lut[keep]=np.arange(1,len(keep)+1)
        labs[str(t)]=lut[v].astype(np.min_scalar_type(len(keep)))
    ids={k:map_ids(labs['3'],v,[1,2],np.zeros(3,int),s) for k,v in labs.items()}
    return dict(index=i,sha256=digest(p),spacing=s,signal=sig,labels=labs,ids=ids,noise=float(noise))

def screen(raw):
    from curie_screen import record as row
    rows=[]
    # Stage opaque files ahead for throughput. Only measure in registered order.
    with ThreadPoolExecutor(6) as ex:
        series=list(range(0,153,3))
        for k in range(0,len(series),6):
            batch=series[k:k+6]
            futures=[ex.submit(fetch,raw,i) for i in batch]
            for i,fu in zip(batch,futures):
                fu.result();f=measure(raw,i)
                f['eligible']=all(None not in p for p in f['ids'].values())
                r=row(f); rows.append(r)
                print(i,r['n_by_threshold'],flush=True)
                if f['eligible']:
                    g=measure(raw,i+1);s=f['spacing']
                    pairs={key:map_ids(f['labels'][key],v,f['ids'][key],np.zeros(3,int),s) for key,v in g['labels'].items()}
                    r['second_ids']=pairs;r['second_sha256']=g['sha256']
                    if all(None not in p for p in pairs.values()):
                        qc(f,raw/f'curie_candidate{i:03d}.png')
                        g['labels']['3']=np.select([g['labels']['3']==p for p in pairs['3']],[1,2],0)
                        qc(g,raw/f'curie_second{i+1:03d}.png')
                        r['candidate_needs_visual_check']=True
                        record(HERE/'curie_screen.json',dict(protocol=LOCK,url=URL,etag=ETAG,header_sha256=digest(raw/'170907_e1.header_full'),rows=rows))
                        return
            (raw/'curie-progress.txt').write_text(str(i))
    record(HERE/'curie_screen.json',dict(protocol=LOCK,url=URL,etag=ETAG,header_sha256=digest(raw/'170907_e1.header_full'),rows=rows))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=Path);args=p.parse_args();assert digest(HERE/'protocol.md')==LOCK
    screen(args.directory)
