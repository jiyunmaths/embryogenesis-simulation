"""Score the locked force criteria and report central pressure as an explanatory diagnostic."""
from pathlib import Path
import json,sys,numpy as np
from sections import integrate,port
from patches import post,match,surface
def score(S):
    panel=json.loads((S/'summary.json').read_text()); rows=panel['levels'];patches=json.loads((S/'patches.json').read_text())
    reports=[];prev=None;streak=np.zeros(16,dtype=int);srstreak=streak.copy(); allpairs=[]
    for row in rows:
        k=row['factor'];data=post(S,f'n{k}');A=np.array([p['area'] for p in data])
        assert [p['name'] for p in data]==[p['name'] for p in patches]
        f=np.array([p['reaction_pN'] for p in data]); s=np.array([p['stress_pN'] for p in data])
        large=abs(f)>1e-10*A; agree=(abs(s-f)<.05*abs(f))&large
        m=np.load(S/f'n{k}_mesh.npz');z=np.load(S/f'n{k}_fields.npz');xyz=m['points'][m['cells']]
        pfield=np.zeros_like(z['u']);pfield[:,:,0]=z['p'][:,None];ival,ar=integrate(xyz,pfield,.0073);mid=ival/ar
        # Independent port and cut audit in the saved input tetrahedron order.
        velocity=z['u'];ports=np.array([port(xyz,velocity,h)[0] for h in [-1,1]]);Q=ports.mean()
        fd=json.loads((S/f'n{k}_flow.json').read_text())['results'][0];cuts=np.array([integrate(xyz,velocity,h)[0] for h in fd['cut_x']])
        err=max(abs(np.r_[ports,cuts]/Q-1));assert err<.01 and abs(Q/row['Q']-1)<1e-6 and row['flow_checks_pass']
        out=dict(factor=k,tetra=row['tetra'],Q=Q,peak_MiB=row['peak_MiB'],central_pressure_Pa=mid,independent_section_error=err,stress_reaction_agree_count=int(agree.sum()),
                 stress_relative_to_reaction=((s-f)/abs(f)).tolist(),force_pN=f.tolist(),stress_pN=s.tolist(),force_change=None)
        if prev is not None:
            pf,ps,pm=prev;delta=(f-pf)/abs(pf);ds=(s-ps)/abs(ps)
            ok=(abs(delta)<.05)&(abs(pf)>1e-10*A)&large
            sok=(abs(ds)<.05)&(abs(ps)>1e-10*A)&(abs(s)>1e-10*A)
            streak=np.where(ok,streak+1,0);srstreak=np.where(sok,srstreak+1,0)
            out.update(force_change=delta.tolist(),direct_change=ds.tolist(),passing=int(ok.sum()),passing_left=int(ok[:8].sum()),passing_right=int(ok[8:].sum()),
                       passing_two=int((streak>=2).sum()),direct_passing=int(sok.sum()),direct_passing_two=int((srstreak>=2).sum()),
                       excess_change_pN=((f-pf)-A*(mid-pm)).tolist(),
                       passing_names=[p['name'] for p,a in zip(patches,ok) if a],two_names=[p['name'] for p,a in zip(patches,streak>=2) if a])
            if (streak>=2).all():allpairs.append([reports[-2]['factor'],reports[-1]['factor'],k])
        prev=f,s,mid;reports.append(out)
    result=dict(status=panel['status'],names=[p['name'] for p in patches],patch_area_um2=[p['area'] for p in patches],levels=reports,
                simultaneous_passing_pairs=allpairs,all_pass_on_final_two=bool((streak>=2).all()),all_estimators_agree_final=bool(agree.all()))
    (S/'verification.json').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n');return result
if __name__=='__main__':
    v=score(Path(sys.argv[1]))
    for r in v['levels']:print(r['factor'],r['Q'],r['central_pressure_Pa'],r.get('passing'),r.get('passing_two'),r['stress_reaction_agree_count'])
