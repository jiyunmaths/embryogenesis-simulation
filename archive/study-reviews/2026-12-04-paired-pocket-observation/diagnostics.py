"""Export time series separately from the primary scorer and reproduce its classification."""
from assay import *
import assay
def record(seq,seeds,truth,r,site,arm,sign):
    tr,vol,cent,why=track(seq,seeds);joined=[]
    for k,ids in enumerate(tr):
        lenses,c,v=truth[k];matched=[]
        for i,lbl in enumerate(ids):
            sl,_,m=lenses[i];obs=seq[k][0]==lbl
            intersect=np.count_nonzero(obs[sl]&m);union=np.count_nonzero(obs)+np.count_nonzero(m)-intersect
            x=cent[k][i];dist=np.linalg.norm(c-x,axis=1)
            matched.append(bool(intersect>=.20*union and dist[i]<=max(2,.4*r) and dist[i]<dist[1-i]))
        joined.append(all(matched))
    signs=[int(a>=1.1*b)-int(b>=1.1*a) for a,b in vol]
    out=[]
    if signs and signs[0]:
        initial=signs[0];last=0
        for k in range(1,len(signs)):
            s=signs[k]
            if s==initial:last=k
            elif s and signs[k:k+2]==[-initial]*2:
                out.append((last,k,s));initial=s;last=k
    seated=bool(joined and joined[0] and signs[0]==sign)
    correct=len(tr)==6 and all(joined)
    right=out==([(1+site%3,2+site%3,-sign)] if arm=='cross' else [])
    return dict(vA=' '.join('%.6g'%a for a,b in vol),vB=' '.join('%.6g'%b for a,b in vol),trueA=' '.join('%.6g'%v[2][0] for v in truth),trueB=' '.join('%.6g'%v[2][1] for v in truth),valid_frames=''.join('1' if j else '0' for j in joined),seated=int(seated),all_correct=int(correct),agree=int(seated and correct and right),source=why)
def run_one(task):assay.measure=record;return assay.group(task)[0]
def main(S,mode,workers):
    keys=['embryo','site','r','d','g','axis','arm','sign']
    def key(v):return tuple(str(v[n]) for n in keys)
    with (S/f'{mode}_primary.csv').open() as f:primary={key(v):v for v in csv.DictReader(f)}
    tasks=[(str(S),mode,r,d,g,ax,i,'primary') for r,d in GEOMS for g in GAPS for ax in AXES for i in range(6)]
    result=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for rows in pool.map(run_one,tasks,chunksize=3):
            for row in rows:
                q=primary[key(row)];assert int(q['joint'])==row['agree'] and int(q['complete'])==row['all_correct']
            result+=rows
    assert len(primary)==len(result)==len({key(v) for v in result})
    writing(S/f'{mode}_trajectories.csv',result)
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
