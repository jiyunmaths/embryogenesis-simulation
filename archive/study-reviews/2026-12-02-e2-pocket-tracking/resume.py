"""Recover interrupted public TIFF downloads with resumable, ETag-checked byte ranges."""
from concurrent.futures import ThreadPoolExecutor
from http.client import HTTPException
from pathlib import Path
import os
import shutil
import time
from urllib.request import Request, urlopen

from fetch import BURSTS, EMBRYO, ROOT, WEB, check

CHUNK = 2**20


def open_range(url, low, high, tag=None):
    headers = {"Range":f"bytes={low}-{high}"}
    if tag:
        headers["If-Match"] = tag
    return urlopen(Request(url, headers=headers), timeout=25)


def source_info(spec):
    burst, index = spec
    name = f"t{index:04d}_Channel_1.tif"
    target = ROOT/f"{burst}__{name}"
    url = f"{WEB}/{EMBRYO}/{burst}/{name}"
    for attempt in range(6):
        try:
            with open_range(url, 0, 0) as r:
                assert r.status == 206 and r.headers["Content-Range"].startswith("bytes 0-0/")
                size = int(r.headers["Content-Range"].split("/")[-1])
                tag = r.headers["ETag"]
                assert len(r.read()) == 1
            break
        except (OSError, HTTPException):
            if attempt == 5:
                raise
    store = ROOT / (target.name + ".chunks") / tag.strip('"')
    store.mkdir(parents=True, exist_ok=True)
    return (burst, index, target, url, size, tag, store)


def transfer(job):
    info, lo = job
    _, _, _, url, size, tag, store = info
    hi = min(lo+CHUNK,size)-1
    part = store/str(lo)
    for attempt in range(12):
        cursor = lo + (part.stat().st_size if part.exists() else 0)
        if cursor == hi+1:
            return
        if not lo <= cursor <= hi:
            raise ValueError(f"Invalid range prefix {part}")
        try:
            with open_range(url,cursor,hi,tag) as r:
                if r.status != 206 or r.headers["Content-Range"] != f"bytes {cursor}-{hi}/{size}" or r.headers["ETag"] != tag:
                    raise ValueError("Archive range or object changed")
                with part.open("ab",buffering=0) as f:
                    while cursor <= hi:
                        block = r.read1(min(65536, hi-cursor+1))
                        if not block:
                            raise OSError("Truncated byte range")
                        f.write(block)
                        cursor += len(block)
                return
        except (OSError,HTTPException):
            if attempt==11:
                raise
            time.sleep(.3)


def main():
    ROOT.mkdir(parents=True,exist_ok=True)
    specs = [(b,i) for b in BURSTS for i in (16,31)]
    with ThreadPoolExecutor(12) as pool:
        info = list(pool.map(source_info,specs))
        jobs = [(item,lo) for lo in range(0,max(x[4] for x in info),CHUNK)
                for item in info if lo < item[4] and not item[2].exists()]
        for n,_ in enumerate(pool.map(transfer,jobs),1):
            if n%32==0:
                print(f"{n}/{len(jobs)} byte ranges verified",flush=True)
    for burst,index,target,url,size,tag,store in info:
        if not target.exists():
            assembly = store/"complete.tif"
            with assembly.open("wb") as f:
                for lo in range(0,size,CHUNK):
                    part = store/str(lo)
                    assert part.stat().st_size == min(CHUNK,size-lo)
                    with part.open("rb") as read:
                        shutil.copyfileobj(read,f)
            check(assembly,burst,index)
            if not target.exists():
                os.link(assembly,target)
            assembly.unlink()
        check(target,burst,index)
        # Only remove the individual parts we have verified and assembled.
        for lo in range(0,size,CHUNK):
            (store/str(lo)).unlink(missing_ok=True)
        store.rmdir()
        if not any(store.parent.iterdir()):
            store.parent.rmdir()
        print(target.name,flush=True)


if __name__=="__main__":
    main()
