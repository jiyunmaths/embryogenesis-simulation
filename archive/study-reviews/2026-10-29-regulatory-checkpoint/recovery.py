"""Preserved-failure recovery: compare ancestry in its saved JSON representation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import argparse,json
import run as original

REPO=original.REPO
BASE_ROOT=Path(original.read(original.CONFIG)['root'])
ROOT=BASE_ROOT/'serialization-recovery'


def normalize_ancestry(row):
    # Only representation changes; preserve all values, order and other fields.
    return dict(row,ancestry=[list(pair) for pair in row['ancestry']])


def prepare():
    assert not ROOT.exists()
    p=original.read(BASE_ROOT/'protocol.json');original.verify(p)
    assert original.read(BASE_ROOT/'status.json')['state']=='failed'
    fail=original.read(BASE_ROOT/'control_both_fine/failure.json')
    assert fail['time']==258. and 'accepted observation mismatch' in fail['error']
    extras=[Path(__file__),REPO/'tests/test_regulatory_checkpoint_recovery.py',REPO/'docs/regulatory_checkpoint_recovery.md']
    extras += [f for f in BASE_ROOT.rglob('*') if f.is_file()]
    for f in extras:p['pinned_sha256'][str(f.resolve())]=original.digest(f)
    p['config']['root']=str(ROOT);p['created_utc']=original.now()
    p['recovery']=dict(original_root=str(BASE_ROOT),change='Convert live ancestry tuples to JSON lists before exact observation comparison; numerical code, fields, limits and windows unchanged.')
    ROOT.mkdir();(ROOT/'sources').mkdir()
    for f in extras[:3]:(ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    original.write(ROOT/'protocol.json',p);original.write(ROOT/'status.json',dict(state='prepared',created_utc=p['created_utc'],paths=4))
    print(json.dumps(dict(state='prepared',root=str(ROOT),pins=len(p['pinned_sha256']))),flush=True)


def pipeline():
    observe=original.BASE.observe
    def normalized(*args,**kwargs):return normalize_ancestry(observe(*args,**kwargs))
    original.BASE.observe=normalized
    original.pipeline(ROOT,original.read(ROOT/'protocol.json'))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['prepare','run']);args=parser.parse_args()
    if args.stage=='prepare':prepare()
    else:pipeline()
