from study import *
import study
def go(args):
    S,dt=args;dest=S/f'short-{dt}';dest.mkdir()
    z=np.load(ARC/'direct_middle_combined.npz');grid=z['grid'].copy();grid[-1]=dt
    # The inherited trace has no reference observation at the new intermediate times.
    # Supply the exact original restart row and all original shape fields.
    np.savez(dest/'direct_middle_combined.npz',grid=grid,geom=z['geom'],shape_times=z['shape_times'],trace=z['trace'][z['trace'][:,0]<=7+1e-10])
    (dest/'input.npz').write_bytes((ARC/'input.npz').read_bytes())
    study.ARC=dest
    _,reason,last,err=worker((dest,'middle',7.5));assert not err and last==7.5
    a=np.load(dest/'middle.npz');t=a['trace'];p=a['probes'];i=np.where(t[:,8]>0)[0]
    return str(dt),dict(max_port_error=max(t[:,14]),max_fraction=max(t[:,14]/np.maximum(.1,t[:,5])),end_error=t[-1,14],G_relative=p[-1,1]/p[0,1],first_touch=t[i[0]-1:i[0]+1,0] if len(i) else None,pass_every_step=bool(np.all(t[:,14]<=.02*np.maximum(.1,t[:,5]))))
if __name__=='__main__':
    S=Path(sys.argv[1]);p=S/'short_clock_receipt.json'
    if p.exists():raise FileExistsError(p)
    put(p,dict(files={str(f):sha(f) for f in [HERE/'short_clock.md',HERE/'short_clock.py',HERE/'study.py',ARC/'direct_middle_combined.npz',ARC/'input.npz']}))
    with ProcessPoolExecutor(max_workers=3) as pool:v=dict(pool.map(go,[(S,dt) for dt in [.00625,.003125,.0015625]]))
    put(S/'short_comparison.json',v)
