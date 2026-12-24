from collections import defaultdict
from pathlib import Path
import csv,json,sys
from prepare import put
from stage import IDS
def counts(p):
    a=defaultdict(list)
    with p.open() as f:
        for v in csv.DictReader(f):a[float(v['r']),float(v['d']),float(v['g']),v['axis']].append(v)
    out={}
    for key,v in a.items():
        emb={};good=True
        for e in IDS:
            em={}
            for arm in ('cross','no_cross'):
                w=[j for j in v if j['embryo']==e and j['arm']==arm];assert len(w)==12
                em[arm]={col:sum(int(j[col])>0 for j in w) for col in ['joint','complete','reported','first_correct']}
                em[arm]['n']=len(w);good&=em[arm]['joint']/len(w)>=.90 and (arm=='cross' or em[arm]['reported']/len(w)<=.05)
            emb[e]=em
        out[key]=dict(r=key[0],d=key[1],gap=key[2],axis=key[3],passes=bool(good),embryos=emb)
    return out
if __name__=='__main__':
    S=Path(sys.argv[1]);md=sys.argv[2]
    put(S/f'{md}_grid.json',list(counts(S/f'{md}_primary.csv').values()))
