"""Screen untouched Dumortier e8 stacks in chronological order. All times are frame indices."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from urllib.request import Request,urlopen

import matplotlib.pyplot as plt
import numpy as np
from scipy import ndimage
import tifffile
from test_movie import HERE, track, map_ids

URL='https://ressources.curie.fr/frackening/Fig%201-4%20-%20S3-4-5/180124_e8.tif'
LOCK='ba6b24dc8580b12d8598a62dac15736cfc9efa085a8e9cfb285c5621c5312fd5'
HEADER_HASH='2a430077b31573bf3d5e6d63689c3aa041e4aacf88bb1804fd0013c89fb0498e'
ETAG='"5a6b2730-6186c69b"'


def source(raw):
    header=raw/'180124_e8.header'
    if not header.is_file():
        with urlopen(Request(URL,headers={'Range':'bytes=0-65535','If-Match':ETAG}),timeout=35) as response:
            assert response.status==206 and response.headers['Content-Range'].startswith('bytes 0-65535/')
            buf=response.read(65537)
            assert hashlib.sha256(buf).hexdigest()==HEADER_HASH
            header.write_bytes(buf)
    assert track.digest(header)==HEADER_HASH
    with tifffile.TiffFile(header) as tf:
        page=tf.pages[0]
        ij=tf.imagej_metadata
        assert ij['frames']==78 and ij['tunit']=='min' and ij['finterval']==5 and ij['slices']==26
        assert ij['unit']=='micron' and ij['spacing']==2 and page.compression==1 and page.dtype=='uint8'
        assert len(page.dataoffsets)==1 and page.databytecounts[0]==np.prod(page.shape)
        spacing=[ij['spacing']]
        for axis in 'YX':
            n,d=page.tags[axis+'Resolution'].value
            spacing.append(4*d/n)
        return page.dataoffsets[0],page.databytecounts[0],page.shape,np.array(spacing)


def stage(i,raw):
    offset,page_bytes,shape,s=source(raw)
    path=raw/f'frame{i:02d}.bin'
    size=26*page_bytes
    if path.exists():
        if path.stat().st_size!=size: raise ValueError('Wrong cached length')
        return path
    start=offset+i*size
    chunks=list(range(0,size,2**20))
    def transfer(j):
        end=min(size,j+2**20)-1
        bounds=f'{start+j}-{start+end}'
        for attempt in range(3):
            try:
                with urlopen(Request(URL,headers={'Range':'bytes='+bounds,'If-Match':ETAG}),timeout=35) as r:
                    assert r.status==206 and r.headers['ETag']==ETAG and r.headers['Content-Range'].startswith('bytes '+bounds+'/')
                    data=r.read(end-j+2)
                    assert len(data)==end-j+1
                    return data
            except OSError:
                if attempt==2: raise
    with ThreadPoolExecutor(5) as pool, path.with_suffix('.part').open('wb') as f:
        for data in pool.map(transfer,chunks): f.write(data)
    path.with_suffix('.part').replace(path)
    return path


def measure(i,raw):
    _,_,shape,spacing=source(raw)
    path=stage(i,raw)
    plane=np.fromfile(path,'u1').reshape(26,*shape)
    ny,nx=np.array(shape)//4
    binned=plane[:,:4*ny,:4*nx].reshape(26,ny,4,nx,4).mean(axis=(2,4))
    smooth=ndimage.gaussian_filter(binned,(0,1.2,1.2))
    y,x=np.ogrid[:ny,:nx]
    corners=((y<ny//8)|(y>=ny-ny//8))&((x<nx//8)|(x>=nx-nx//8))
    smooth-=np.median(smooth[:,corners],axis=1)[:,None,None]
    noise=max(.5,1.4826*np.median(np.abs(smooth[:,corners])))
    labels={}
    for t in (2,3,4):
        ranks=track.ranked_components(smooth,t*noise,spacing.prod())
        keep=[r for r in range(1,int(ranks.max())+1) if np.count_nonzero(np.any(ranks==r,axis=(1,2)))>=3]
        lookup=np.zeros(int(ranks.max())+1,int);lookup[keep]=np.arange(1,len(keep)+1)
        labels[str(t)]=lookup[ranks].astype(np.min_scalar_type(len(keep)))
    ids={k:map_ids(labels['3'],v,[1,2],np.zeros(3,int),spacing) for k,v in labels.items()}
    return dict(index=i,source=URL,sha256=track.digest(path),spacing=spacing,labels=labels,signal=smooth,
                ids=ids,noise=float(noise),eligible=all(all(r is not None for r in pair) for pair in ids.values()))


def record(f):
    return dict(index=f['index'],noise=f['noise'],sha256=f['sha256'],eligible=f['eligible'],
                n_by_threshold={k:int(v.max()) for k,v in f['labels'].items()},ids=f['ids'])


def qc(f,path):
    sig=f['signal']
    labs=f['labels']['3']
    fig,axs=plt.subplots(2,3,figsize=(10,6),layout='constrained')
    for rank,axes in enumerate(axs,1):
        z,y,x=np.rint(ndimage.center_of_mass(labs==rank)).astype(int)
        for ax,sl,aspect in zip(axes,[(z,slice(None),slice(None)),(slice(None),y,slice(None)),(slice(None),slice(None),x)],
                                [1,f['spacing'][0]/f['spacing'][2],f['spacing'][0]/f['spacing'][1]]):
            ax.imshow(sig[sl],cmap='gray',vmin=0,vmax=np.percentile(sig,98.5),aspect=aspect)
            ax.contour((labs==rank)[sl],levels=[.5],colors='orange',linewidths=.8)
            ax.axis('off')
        axes[0].set_title(f'Initial rank {rank}')
    fig.suptitle(f'Dumortier e8 • input frame {f["index"]}')
    fig.savefig(path,dpi=130);plt.close(fig)


def scan(raw):
    dest=raw/'screen.json'
    rows=json.loads(dest.read_text()) if dest.exists() else []
    if rows and rows[-1].get('both_inputs'):
        return
    for i in range(0,67,6):
        if any(r['index']==i for r in rows):
            continue
        f=measure(i,raw);row=record(f)
        if f['eligible']:
            g=measure(i+1,raw)
            links={k:map_ids(f['labels'][k],g['labels'][k],v,np.zeros(3,int),f['spacing']) for k,v in f['ids'].items()}
            row['following']=record(g);row['links_to_following']=links
            row['both_inputs']=all(all(r is not None for r in pair) for pair in links.values())
            if row['both_inputs']:
                qc(f,raw/f'candidate{i:02d}.png')
                qc(g,raw/f'candidate{i+1:02d}.png') if g['eligible'] else None
        rows.append(row);dest.write_text(json.dumps(rows,indent=2)+'\n')
        print(row,flush=True)
        if row.get('both_inputs'): break


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('raw',type=Path)
    args=parser.parse_args()
    assert track.digest(HERE/'long_window_protocol.md')==LOCK
    args.raw.mkdir(parents=True,exist_ok=True)
    scan(args.raw)
