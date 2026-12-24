"""Stage the final e2 burst. Verify the rsync stream and the acquisition identity."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import argparse
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
sys.path.insert(0, str(HERE.parent / "2026-12-02-e2-pocket-tracking"))
from fetch import BASE, EMBRYO, WEB, check, digest
import resume

BURST = "20201124_093513_04"
RAW = BASE / "blastocyst-e2-final-burst-v1/raw"

def get(index, staging=RAW):
    name = f"t{index:04}_Channel_1.tif"
    target = RAW / f"{BURST}__{name}"
    partial = (staging / target.name).with_suffix(".partial")
    if not target.exists():
        result = subprocess.run(["rsync", "-z", "--partial", "--inplace", "--contimeout=20",
            "--timeout=100", f"{WEB}/{EMBRYO}/{BURST}/{name}".replace("https://","rsync://",1), str(partial)])
        if result.returncode:
            import shutil
            resume.ROOT = staging
            info = resume.source_info((BURST, index))
            _, _, _, _, size, tag, chunks = info
            offsets = range(0, size, resume.CHUNK)
            with ThreadPoolExecutor(3) as pool:
                list(pool.map(resume.transfer, ((info, i) for i in offsets)))
            with partial.open("wb") as out:
                for i in offsets:
                    part = chunks / str(i)
                    assert part.stat().st_size == min(resume.CHUNK, size-i)
                    with part.open("rb") as src:
                        shutil.copyfileobj(src,out)
        check(partial, BURST, index)
        try:
            os.link(partial, target)
        except FileExistsError:
            assert digest(target)==digest(partial)
        partial.unlink()
        if result.returncode:
            for i in offsets:
                (chunks / str(i)).unlink()
            chunks.rmdir()
            if not any(chunks.parent.iterdir()):
                chunks.parent.rmdir()
    print(index, target.stat().st_size, digest(target), flush=True)

if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("frames", nargs="*", type=int, default=list(range(2,31)))
    parser.add_argument("--staging", type=Path, default=RAW)
    parser.add_argument("--workers", type=int, default=8)
    args=parser.parse_args()
    args.staging.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(args.workers) as pool:
        for future in as_completed([pool.submit(get,i,args.staging) for i in args.frames]):
            future.result()
