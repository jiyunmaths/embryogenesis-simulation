"""Read the saved fields; score each physical patch without aggregating ends."""
from make import *
from study import verify,read
from patches import match
from audit import independent_stress
def arr(rows,key):return np.array([r[key] for r in rows])
def delta(x,y):
    assert (abs(y)>0).all()
    return (abs(x-y)/abs(y)).tolist()
def geom_sig(S,z):
    x,t=z['points'],z['cells'];roof=[i for i in read(S/'patches.json') if 'roof' in i['name']]
    q,marks=fractions(x,t,roof)
    for k,p in enumerate(q,1):
        v=x[t[marks==k]];dx=np.ptp(v[:,:,0],axis=1);vol=abs(np.linalg.det(v[:,1:]-v[:,:1]))/6
        p.update(axial_max_um=float(dx.max()),axial_volume_mean_um=float(np.average(dx,weights=vol)))
    return q
def evaluate(S,idx):
    z=np.load(S/f'r{idx}_mesh.npz');ref=geom(np.load(WALL/'n1_mesh.npz'))
    r=verify(S,idx,ref);r['resolution']=geom_sig(S,z)
    f,own,tr,n,ar=surface(z['points'],z['cells']);tags=match(tr,n,read(S/'patches.json'));r['independent_integrals']=independent_stress(S,idx,z['points'],z['cells'],f,own,tr,n,ar,tags)
    write(S/f'r{idx}_verification.json',r)
    return r
def run(S):
    for k in [0,1]:
        if not (S/f'r{k}_verification.json').exists():evaluate(S,k)
    zero,one=[read(S/f'r{k}_verification.json') for k in [0,1]]
    ra=read(PRE/'r2_wall.json');rb=[p for p in read(WALL/'n10_wall.json') if p['name'].endswith('outer-edge')]
    va=read(PRE/'r2_flow.json');vb=read(WALL/'n10_flow.json')
    assert [p['name'] for p in ra]==[p['name'] for p in rb]==[p['name'] for p in zero['patches']]==[p['name'] for p in one['patches']]
    qa=geom_sig(S,np.load(PRE/'r2_mesh.npz'))
    for i,j in zip(qa,one['resolution']):
        for key in i:np.testing.assert_allclose(i[key],j[key],rtol=1e-11,atol=1e-14)
    patchnames=[p['name'] for p in ra]
    o=dict(patch_names=patchnames,qualify_numerics=bool(zero['valid'] and one['valid']),units='aN',reaction={},stress={},intraroute={},flow={})
    for key,field in [('reaction','reaction_pN'),('stress','stress_pN')]:
        a,b,c,h=[arr(r,field)*1e6 for r in [ra,rb,zero['patches'],one['patches']]]
        o[key]=dict(R2=a.tolist(),original_joint=b.tolist(),control=c.tolist(),matched_joint=h.tolist(),old_relative=delta(a,b),control_relative=delta(c,b),matched_relative=delta(a,h),passed=[i<.05 for i in delta(a,h)])
    o['control_ok']=bool(max(o['reaction']['control_relative'])<.05)
    o['qualify_all_reaction']=bool(o['qualify_numerics'] and o['control_ok'] and all(o['reaction']['passed']))
    for key,rows in [('R2',ra),('matched_joint',one['patches']),('control',zero['patches'])]:
        o['intraroute'][key]=delta(arr(rows,'stress_pN'),arr(rows,'reaction_pN'))
    for ky,j in [('original_R2',va),('original_joint',vb)]:
        o['flow'][ky]=j['results'][0]['Q']
    o['flow'].update(control=zero['Q'],matched_joint=one['Q'])
    write(S/'comparison.json',o);print(json.dumps(o,indent=1))
if __name__=='__main__':
    if len(sys.argv)>2:evaluate(Path(sys.argv[1]),int(sys.argv[2]))
    else:run(Path(sys.argv[1]))
