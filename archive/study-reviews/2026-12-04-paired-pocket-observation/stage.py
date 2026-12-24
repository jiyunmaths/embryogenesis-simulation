"""Fetch only predeclared minute frames from the first burst of four September calibration embryos."""
from pathlib import Path
import subprocess,sys
from concurrent.futures import ThreadPoolExecutor
B=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
IDS={'200907_e4':'20200907_210503_21','200909_e1':'20200910_002448_30','200909_e2':'20200909_205958_31','200909_e3':'20200910_020508_30'}
R='rsync://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/193/S-BIAD1193/Files/SchliffkaF_1/Lightsheet_full_volume_timelapses/'
def fetch(arg):
    emb,n,root=arg
    dest=root/emb/(IDS[emb]+f'__t{n:04d}_Channel_1.tif');dest.parent.mkdir(exist_ok=True,parents=True)
    s=f'{emb}/{IDS[emb]}/t{n:04d}_Channel_1.tif'; assert emb in IDS and n in (7,13,19,25,31)
    if dest.is_file() and dest.stat().st_size==85992984:return
    temp=dest.with_suffix('.part');r=subprocess.run(['rsync','-z','--append-verify','--contimeout=18','--timeout=60',R+s,str(temp)])
    if r.returncode or temp.stat().st_size!=85992984:raise RuntimeError(s)
    temp.replace(dest);print(s,flush=True)
if __name__=='__main__':
    root=Path(sys.argv[1]);manifest=(B/'blastocyst-first-tests-v1/embryo-sbiad1193-manifest.tsv').read_text()
    states=[(emb,n,root) for n in (7,13,19,25,31) for emb in IDS]
    for emb,n,_ in states:assert f'/{emb}/{IDS[emb]}/t{n:04d}_Channel_1.tif' in manifest
    with ThreadPoolExecutor(3) as pool:list(pool.map(fetch,states))
