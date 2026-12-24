"""Finish interrupted HTTPS downloads with longer timeouts, keeping verified ranges."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import os
import shutil
import sys
import tempfile
import threading
import time
try:
    import requests
except ImportError:
    from pip._vendor import requests
from download import RAW, BURST, EMBRYO, WEB, digest, check, resume

local=threading.local()
def session():
    if not hasattr(local,"http"): local.http=requests.Session()
    return local.http

def get_range(job):
    url,size,etag,p,lo,hi=job
    if p.exists() and p.stat().st_size==hi-lo+1: return
    rel=p.relative_to(RAW.parent/"https-recovery")
    for candidate in (RAW/rel,RAW.parent/"late-staging"/rel):
        if candidate.is_file() and candidate.stat().st_size==hi-lo+1:
            os.link(candidate,p)
            return
    for attempt in range(8):
        try:
            with session().get(url,headers={"Range":f"bytes={lo}-{hi}","If-Match":etag,
                                    "Accept-Encoding":"identity"},timeout=(60,90),stream=True) as r:
                r.raise_for_status()
                if r.status_code!=206 or r.headers.get("ETag")!=etag or r.headers.get("Content-Range")!=f"bytes {lo}-{hi}/{size}":
                    raise ValueError("Archive changed or ignored requested range")
                with tempfile.NamedTemporaryFile(dir=p.parent,delete=False) as out:
                    tmp=Path(out.name)
                    try:
                        for chunk in r.iter_content(65536): out.write(chunk)
                        if out.tell()!=hi-lo+1: raise OSError("Incomplete range")
                    finally:
                        if out.tell()!=hi-lo+1: tmp.unlink(missing_ok=True)
                tmp.replace(p)
                return
        except (requests.RequestException,OSError):
            if attempt==7: raise
            time.sleep(min(8,attempt+1))

def main(indices):
    base=RAW.parent; rescue=base/"https-recovery"
    rescue.mkdir(parents=True,exist_ok=True)
    pending=[]
    for i in indices:
        name=f"t{i:04d}_Channel_1.tif"
        target=RAW/(BURST+"__"+name)
        if target.exists(): continue
        url=f"{WEB}/{EMBRYO}/{BURST}/{name}"
        with session().get(url,headers={"Range":"bytes=0-0","Accept-Encoding":"identity"},timeout=(60,90)) as r:
            r.raise_for_status()
            assert r.status_code==206 and len(r.content)==1 and r.headers["Content-Range"].startswith("bytes 0-0/")
            size=int(r.headers["Content-Range"].split("/")[-1]);etag=r.headers["ETag"]
        rel=Path(target.name+".chunks")/etag.strip('"')
        chunks=rescue/rel;chunks.mkdir(parents=True,exist_ok=True)
        jobs=[]
        for lo in range(0,size,resume.CHUNK):
            hi=min(lo+resume.CHUNK,size)-1;p=chunks/str(lo)
            if not p.exists():
                for prev in (base/"late-staging"/rel/str(lo),RAW/rel/str(lo)):
                    if prev.is_file() and prev.stat().st_size==hi-lo+1:
                        os.link(prev,p);break
            jobs.append((url,size,etag,p,lo,hi))
        pending.append((i,target,jobs))
    with ThreadPoolExecutor(10) as pool:
        jobs=[j for _,_,ls in pending for j in reversed(ls) if not j[3].is_file()]
        print(f"{len(jobs)} remaining MiB ranges",flush=True)
        for n,f in enumerate(as_completed([pool.submit(get_range,j) for j in jobs]),1):
            f.result()
            if n%40==0: print(n,"ranges recovered",flush=True)
    for i,target,jobs in pending:
        with tempfile.NamedTemporaryFile(dir=rescue,suffix=".tif",delete=False) as f:
            tmp=Path(f.name)
            for _,_,_,p,lo,hi in jobs:
                assert p.stat().st_size==hi-lo+1
                with p.open("rb") as src:shutil.copyfileobj(src,f)
        try:
            check(tmp,BURST,i)
            try:os.link(tmp,target)
            except FileExistsError:assert digest(tmp)==digest(target)
            print("Verified",i,digest(tmp),flush=True)
        finally:tmp.unlink(missing_ok=True)
        for _,_,_,p,_,_ in jobs:p.unlink()
        jobs[0][3].parent.rmdir()
        jobs[0][3].parent.parent.rmdir()

if __name__=="__main__":
    main([int(i) for i in sys.argv[1:]])
