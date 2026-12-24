import sys
from tissue import *
from scipy.spatial.distance import cdist
def work(arg):
    root,tag=arg;z=dict(np.load(root/(tag+'.npz')));m,_=maps(z,int(tag[1:5]));v0=z['vol']
    water={}
    for name in ('uniform','native','mean','shuffled'):
        t,vol,b=solve(z['k']*.003,v0,m[name],pn.J_PUMP,90,'BDF')
        for h in (36,90):water[f'{name}_{h}']=vol[h*5].copy()
    np.savez_compressed(root/(tag+'_primary_endpoints.npz'),**water)
    rows={}
    for level in (1,2):
        shell=Elastic(z['verts'],z['positions'],level)
        dsq=cdist(shell.x[shell.t].mean(axis=1),z['positions'],metric='sqeuclidean')
        for width in (.20,.25,.35):
            a=np.exp(-dsq/(2*width**2));shell.kernel=a/(shell.vol@a)[None,:]
            for k,vec in water.items():
                r=rows.setdefault(f'{width:.2f}:'+k,{})
                r[str(level)]=shell.response(vec-v0,v0.sum())
                if level==2:
                    r['pass']=shape_pass(r['1'],r['2'])
                    r['small_pass']=shape_pass(r['1']['per_one_percent'],r['2']['per_one_percent'])
    save(root/(tag+'_widths.json'),rows)
    return tag
if __name__=='__main__':
    r=Path(sys.argv[1])
    save(r/'width_registration.json',dict(main=rc.sha256_file(r/'registration.json'),
        code=rc.sha256_file(Path(__file__)),protocol=rc.sha256_file(HERE/'load_width_check.md')))
    with ProcessPoolExecutor(2) as pool:
        for h in pool.map(work,[(r,t) for t in rc.HISTORIES]):print('Load widths complete',h,flush=True)
