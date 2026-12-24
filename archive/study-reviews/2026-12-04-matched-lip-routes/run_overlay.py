from make import *
from study import read,write,solve
from score import arr,delta,evaluate,geom_sig
from overlap import same_cells
import time
def qty(S,k):
    for tr in range(300):
        r=solve(S,k,read(S/f'r{k}_construction.json')['tetra'],scratch)
        if not r.get('skipped'):break
        if r.get('forecast_GiB',0)>=35:raise RuntimeError(r)
        time.sleep(10)
    else:raise RuntimeError('Insufficient safe resources')
    write(S/f'r{k}_resources.json',r)
    return evaluate(S,k)
def assess(S):
    refA=read(PRE/'r2_wall.json');refB=[r for r in read(WALL/'n10_wall.json') if r['name'].endswith('outer-edge')]
    for ref,p in [(PRE,'r2'),(WALL,'n10')]:
        assert read(ref/(p+'_flow.json'))['results'][0]['head']==1
    coef=[read(S/f'r{k}_verification.json') for k in 'abh'];A,B,H=coef
    names=[i['name'] for i in refA]
    assert all([v['name'] for v in q]==names for q in [refB,*[i['patches'] for i in coef]])
    force={}
    for name,key in [('reaction','reaction_pN'),('stress','stress_pN')]:
        a,b,h=[arr(i['patches'],key)*1e6 for i in coef]
        force[name]=dict(R2=a.tolist(),joint_control=b.tolist(),matched_joint=h.tolist(),cross=delta(a,h),R2_control=delta(a,arr(refA,key)*1e6),joint_control_change=delta(b,arr(refB,key)*1e6))
        force[name]['passed']=[v<.05 for v in force[name]['cross']]
    af=read(PRE/'r2_flow.json')['results'][0]['Q'];bf=read(WALL/'n10_flow.json')['results'][0]['Q']
    flow=dict(R2=A['Q'],joint_control=B['Q'],matched_joint=H['Q'],change_R2_control=A['Q']/af-1,change_joint_control=B['Q']/bf-1,cross=H['Q']/A['Q']-1)
    r=force['reaction']; controls=max(r['R2_control']+r['joint_control_change'])<.05 and max(abs(flow[i]) for i in ['change_R2_control','change_joint_control'])<.05
    ra,rb,rh=[load(S/f'r{k}_mesh.npz') for k in 'abh']
    roofs=[q for q in read(S/'patches.json') if 'roof' in q['name']]
    ma=fractions(*ra,roofs)[1];mh=fractions(*rh,roofs)[1]
    local=[]
    for side in [1,2]:
        count=int((ma==side).sum());assert same_cells(ra[0],ra[1][ma==side],rh[0],rh[1][mh==side])==count==int((mh==side).sum());local.append(count)
    matched=same_cells(*ra,*rh)
    o=dict(patch_names=names,units='aN',**force,flow=flow,local_identical_tetra=local,hybrid_tetra=len(rh[1]),hybrid_elements_distinct_from_R2=len(rh[1])-matched,controls_pass=controls,all_numerically_valid=all(i['valid'] for i in coef),cross_flow_pass=abs(flow['cross'])<.05)
    o['all_pass']=bool(controls and o['all_numerically_valid'] and o['cross_flow_pass'] and all(r['passed']))
    write(S/'comparison.json',o)
if __name__=='__main__':
    S,scratch=map(Path,sys.argv[1:3])
    for k in (sys.argv[3:] or ['b','h','a']):
        if not (S/f'r{k}_verification.json').is_file():
            if (S/f'r{k}_flow.json').is_file():evaluate(S,k)
            else:
                print(time.ctime(),'solving',k,flush=True);o=qty(S,k);print(time.ctime(),k,o['Q'],arr(o['patches'],'reaction_pN')*1e6,flush=True)
    if all((S/f'r{k}_verification.json').is_file() for k in 'abh'):assess(S)
