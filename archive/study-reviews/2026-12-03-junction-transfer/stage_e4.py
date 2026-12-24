"""Download only the five new e4 stacks. Does not read the image data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

BASE='rsync://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/193/S-BIAD1193/Files/SchliffkaF_1/Lightsheet_full_volume_timelapses/201123_e4/'
def get(args):
    raw,b,i=args
    n=f't{i:04d}_Channel_1.tif'
    dest=raw/(b+'__'+n)
    if dest.exists():
        assert dest.stat().st_size==85992984
        return
    tmp=dest.with_suffix('.part')
    for attempt in range(3):
        r=subprocess.run(['rsync','-z','--append-verify','--contimeout=25','--timeout=90',BASE+b+'/'+n,str(tmp)])
        if r.returncode==0 and tmp.stat().st_size==85992984:
            tmp.replace(dest)
            return
    raise OSError(f'Could not retrieve {b}/{n}')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=Path);raw=p.parse_args().directory;raw.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(get,[(raw,b,i) for b,ids in [('20201124_052453_04',[16,28]),('20201124_055453_03',[7,19,31])] for i in ids]))
