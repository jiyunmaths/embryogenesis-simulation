"""Stage the registered images through checked, resumable byte ranges without decoding pixels."""
from concurrent.futures import ThreadPoolExecutor
import shutil
import sys
from study import RAW, BURSTS, TRACK, digest, lock, write

sys.path.insert(0,str(TRACK))
import resume

def main():
    lock()
    RAW.mkdir(parents=True,exist_ok=True)
    resume.ROOT=RAW
    with ThreadPoolExecutor(12) as pool:
        info=list(pool.map(resume.source_info, ((b,31) for b in BURSTS)))
        jobs=[(item,lo) for lo in range(0,max(v[4] for v in info),resume.CHUNK)
              for item in info if not item[2].exists() and lo<item[4]]
        for n,_ in enumerate(pool.map(resume.transfer,jobs),1):
            if n%40==0: print(n,len(jobs),flush=True)
    receipt={}
    for burst,index,target,url,size,tag,store in info:
        if not target.exists():
            tmp=store/"assembled"
            with tmp.open("wb") as stream:
                for j in range(0,size,resume.CHUNK):
                    part=store/str(j)
                    assert part.stat().st_size==min(resume.CHUNK,size-j)
                    with part.open("rb") as src: shutil.copyfileobj(src,stream)
            assert tmp.stat().st_size==size
            tmp.replace(target)
        assert target.stat().st_size==size
        receipt[burst]=dict(file=target.name,sha256=digest(target),size=size,url=url,etag=tag)
        for j in range(0,size,resume.CHUNK): (store/str(j)).unlink(missing_ok=True)
        store.rmdir()
        if not any(store.parent.iterdir()): store.parent.rmdir()
    write(RAW/"sources.json",receipt)

if __name__=="__main__":
    main()
