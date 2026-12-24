"""Replay only the last half-second from the saved 7 s state. Keep the pinned
solver unchanged. Verify the replay at every common point before classifying
the first invalid trial element; never advance that element."""
from shared import *
import direct
import inspect
from concurrent.futures import ProcessPoolExecutor
def replay(job):
    S,lev=job
    orig=S/f'direct_{lev}_combined.npz';f=np.load(orig);n,m,k,dt=f['grid'];n,m,k=int(n),int(m),int(k)
    source=inspect.getsource(direct.worker)
    src=source.replace('e=np.full_like(r,1.5);rest=e-r;', '''e=np.full_like(r,1.5);rest=e-r
    base=np.load(S/f'direct_{lab}_combined.npz');j=np.argmin(abs(base['shape_times']-7))
    assert abs(base['shape_times'][j]-7)<1e-8
    y=base['geom'][j];nh=(n+1)*(m+1);nr=2*(n+1)
    h=y[:nh].reshape(n+1,m+1).copy();r=y[nh:nh+nr].reshape(n+1,2).copy();e=y[nh+nr:].reshape(n+1,2).copy()
    i=np.argmin(abs(base['trace'][:,0]-7));X0+=base['trace'][i,4]
    ''').replace('rows=[[2.,','rows=[[7.,').replace('range(round(5.5/dt))','range(round(.5/dt))').replace('ts=2+it*dt','ts=7+it*dt')
    src=src.replace('event=3;break','''event=3
            ids=np.argwhere(unew[:,1:-1]<=0)
            from sections import sectional
            gg,aa=sectional(h,r)
            put(S/f'contact_{lab}.json',dict(last_valid_time=ts, rejected_time=ts+dt,
                count_negative_trial_heights=len(ids),first_nodes_x_transverse=[[int(i),int(j+1)] for i,j in ids[:12]],
                transverse_intervals=m,axial_intervals=n,minimum_last_section_area=aa.min(),minimum_last_height_at_section_center=h[:,m//2].min(),
                minimum_last_chamber=V.min(),minimum_last_exterior_gap=(e-r).min(),minimum_trial_height=unew[:,1:-1].min(),
                minimum_last_rim_width=r.min()))
            break''')
    src=src[:src.index('    path=S/')]+'''    base=np.load(S/f'direct_{lab}_combined.npz')
    arr=np.array(rows);rr=base['trace'];rr=rr[rr[:,0]>=7-1e-9]
    assert arr.shape==rr.shape and event==int(base['event'])
    np.testing.assert_allclose(arr[:,1:4],rr[:,1:4],atol=1e-10,rtol=1e-10)
    return lab,event,arr[-1,0]
'''
    env=dict(vars(direct));exec(src,env);return env['worker']((S,lev,n,m,k,dt,True))
if __name__=='__main__':
    S=Path(sys.argv[1]);levs=sys.argv[2:] or ['middle','fine','clock']
    with ProcessPoolExecutor(max_workers=3) as pool:
        for row in pool.map(replay,[(S,lev) for lev in levs]):print(row)
