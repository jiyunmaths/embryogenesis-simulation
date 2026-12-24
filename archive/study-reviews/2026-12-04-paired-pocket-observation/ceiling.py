from assay import *
import assay
def uniform(s,mode,name):
    return [np.broadcast_to(np.float32(30),(41,128,128))]*6
def one(task):
    assay.IDS={'manufactured':'uniform_only'}
    assay.movie=uniform
    return assay.group(task)[0]
def run_ceiling(S):
    tasks=[(str(S),'ideal',r,d,g,ax,i,'primary') for r,d in GEOMS for g in GAPS for ax in AXES for i in range(6)]
    allrows=[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        for r in pool.map(one,tasks,chunksize=3):allrows+=r
    writing(S/'ideal_grid.csv',allrows)
    bins=[]
    for r,d in GEOMS:
        for g in GAPS:
            for ax in AXES:
                s=[w for w in allrows if (w['r'],w['d'],w['g'],w['axis'])==(r,d,g,ax)]
                cp=sum(w['joint'] for w in s if w['arm']=='cross');cn=sum(w['joint'] for w in s if w['arm']=='no_cross');fp=sum(bool(w['reported']) for w in s if w['arm']=='no_cross')
                assert len(s)==24
                bins.append(dict(r=r,d=d,gap=g,axis=ax,cross=cp,no_cross=cn,false_positive=fp,passes=bool(cp>=11 and cn>=11 and fp==0)))
    put(S/'ideal_summary.json',bins)
if __name__=='__main__':run_ceiling(Path(sys.argv[1]))
