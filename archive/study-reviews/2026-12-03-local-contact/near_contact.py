from study import *
from report import measure
import study
def trial(args):
    S,lab,dt=args;d=S/f'near-{lab}-{dt}';d.mkdir()
    z=np.load(ARC/f'direct_{lab}_combined.npz');g=z['grid'].copy();g[-1]=dt
    np.savez(d/f'direct_{lab}_combined.npz',grid=g,geom=z['geom'],shape_times=z['shape_times'],trace=z['trace'][z['trace'][:,0]<=7+1e-10])
    (d/'input.npz').write_bytes((ARC/'input.npz').read_bytes());study.ARC=d
    _,_,last,err=worker((d,lab,7.6));assert last==7.6 and not err
    a=np.load(d/(lab+'.npz'));t=a['trace'];p=a['probes'];ii=np.where(t[:,8]>0)[0]
    return d.name,dict(first_touch=t[ii[0]-1:ii[0]+1,0] if len(ii) else None,max_port_error_fraction=max(t[:,14]/np.maximum(.1,t[:,5])),max_remesh_water_error=t[:,20].max(),work_error=t[:,17].max(),windows=[measure(t,p,x) for x in [7.5,7.6]])
if __name__=='__main__':
    S=Path(sys.argv[1]);rec=S/'near_receipt.json'
    if rec.exists():raise FileExistsError(rec)
    put(rec,dict(files={str(f):sha(f) for f in [HERE/'near_contact.md',HERE/'near_contact.py',HERE/'study.py',HERE/'report.py',ARC/'direct_middle_combined.npz',ARC/'direct_fine_combined.npz',ARC/'input.npz']}))
    with ProcessPoolExecutor(max_workers=3) as pool:v=dict(pool.map(trial,[(S,'middle',.0015625),(S,'fine',.003125),(S,'fine',.0015625)]))
    put(S/'near_comparison.json',v)
