"""Retrieve the tail of the same allowlist concurrently, always publish a fully received file."""
from stage import *
def tail(a):
    emb,n,root=a
    dst=root/emb/(IDS[emb]+f'__t{n:04d}_Channel_1.tif')
    if dst.exists() or dst.with_suffix('.part').exists():return
    tmp=root.parent/'tail';fetch((emb,n,tmp));q=tmp/emb/dst.name
    dst.parent.mkdir(parents=True,exist_ok=True)
    if not dst.exists():q.replace(dst)
if __name__=='__main__':
    root=Path(sys.argv[1])
    with ThreadPoolExecutor(3) as pool:list(pool.map(tail,[(e,n,root) for n in [31,25] for e in reversed(IDS)]))
