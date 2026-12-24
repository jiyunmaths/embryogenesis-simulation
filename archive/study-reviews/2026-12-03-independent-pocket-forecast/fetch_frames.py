"""Stage opaque public TIFFs. Only test_movie.py opens images or accesses outcomes."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import subprocess

SOURCE=('rsync://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/193/S-BIAD1193/Files/'
        'SchliffkaF_1/Lightsheet_full_volume_timelapses/201123_e4/20201124_052453_04/')

def fetch(index):
    name=f't{index:04d}_Channel_1.tif'
    final=args.raw/name
    partial=final.with_suffix('.partial')
    # The public rsync inventory reports this exact length for all 31 stacks.
    expected=85_992_984
    if final.exists():
        if final.stat().st_size==expected:
            return
        if partial.exists():
            raise FileExistsError(partial)
        final.rename(partial)
    for attempt in range(3):
        proc=subprocess.run(['rsync','-z','--append-verify','--contimeout=30','--timeout=120',
                             SOURCE+name,str(partial)],check=False)
        if proc.returncode==0 and partial.stat().st_size==expected:
            partial.replace(final)
            break
    else:
        raise OSError(f'Incomplete source transfer for {name}')
    print('staged',name,flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('raw',type=Path)
    parser.add_argument('frames',nargs='+',type=int,choices=(7,13,19,25,31))
    args=parser.parse_args()
    args.raw.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(fetch,args.frames))
