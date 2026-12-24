"""Read every saved fine trace independently. Detect missed contacts by a separate quadratic calculation."""
import csv,json,sys
from pathlib import Path
import numpy as np
from prepare import HERE,IN,rc,calibrate
from model import cap_coeff
from containment import limits
def margins(gg): # maximize the smaller of two squared radial slacks on a finite segment
    i,j=gg['edges'].T; a,b=gg['vertices'][gg['ends']].transpose(1,0,2)
    line=b-a;L=np.linalg.norm(line,axis=1);u=line/L[:,None]
    x=gg['x'][i]-a;y=gg['x'][j]-a
    p=(x*u).sum(axis=1);q=(y*u).sum(axis=1)
    A=(x*x).sum(axis=1);B=(y*y).sum(axis=1)
    def test(r,g):
        a=r[i]**2-A;b=r[j]**2-B;idx=g[i]!=g[j]
        # Each slack is a concave parabola with the same second derivative.
        cross=np.divide(b-a,2*(p-q),out=np.zeros(len(p)),where=abs(p-q)>1e-12)
        def at(xx):
            v=np.clip(xx,0,L)
            return np.minimum(a+2*p*v-v*v,b+2*q*v-v*v)
        slack=np.maximum.reduce([at(c) for c in (p,q,cross)])
        return float(slack[idx].max()) if idx.any() else -1e100
    return test
def audit(S):
    reg=json.loads((S/'registration.json').read_text())
    for f,sha in reg['pins'].items():
        p=Path(f)
        if p.parent.name.startswith('pocket-merge-') and p.suffix=='.npz':p=S/p.name
        assert rc.sha256_file(p)==sha
    rows=[];worst=0.;penetration=-1e100;cal=calibrate();geo={}
    expected={f"{h}_{r}_{k}_{a}" for h,r,k,a in reg['cases']}
    manifests={p.stem for p in (S/'cases').glob('*.json')};errors={p.stem for p in (S/'cases').glob('*.error')}
    assert manifests.isdisjoint(errors) and manifests|errors==expected
    for key in sorted(manifests):
        d=json.loads((S/'cases'/(key+'.json')).read_text());h=d['history'];a=d['angle']
        if h not in geo:geo[h]=margins(dict(np.load(S/(h+'.npz'))))
        joint=all(d['on']['gates'].values()) and all(d['off']['gates'].values())
        for arm in ('off','on'):
            r=d[arm]['fine'];reads=r['reads'];with_on=arm=='on';alpha=d['alpha'];env=4*np.pi/3*cal['R']**3
            with np.load(S/'cases'/f'{key}_{arm}.npz') as src:v,g,t,p=[src[k] for k in ('V','G','T','P')]
            np.testing.assert_array_equal(t,np.arange(len(t))/5);assert np.isfinite(v).all() and v.min()>0
            total=v.sum(axis=1);res=abs(total-total[0]-p)/total[0];worst=max(worst,res.max())
            assert res.max()<1e-7 and (total*alpha/env<=1+1e-8).all()
            count=[];when=None;streak=np.zeros(v.shape[1],int);missing=-1e100
            for s,(vol,lbl) in enumerate(zip(v,g)):
                tags,inv=np.unique(lbl,return_inverse=True);w=np.bincount(inv,vol)/total[s];count.append(len(w))
                streak=np.where((w[inv]>=.8)&(total[s]>=total[0]/2),streak+1,0)
                if when is None and streak.max()>=3:when=t[s]
                if with_on:
                    missing=max(missing,geo[h]((vol*alpha/cap_coeff(a))**(1/3),lbl))
                if s in (0,180,450):
                    rr=reads[str(int(t[s]))];assert rr['components']==len(w)
                    np.testing.assert_allclose([rr['share'],rr['water_frac']],[w.max(),total[s]*alpha/env],atol=1e-10)
            assert when==r['onset'] and np.all(np.diff(count)<=0)
            if not with_on:assert np.all(np.array(count)==v.shape[1])
            if with_on:penetration=max(missing,penetration)
            assert missing<1e-5,('missed touching edges',key,missing)
            assert count[0]==v.shape[1]-r['initial_joins']
            row=dict(history=h,rule=d['rule'],scale=d['scale'],angle=a,arm=arm,paired_qualified=joint,
                starts=v.shape[1],start_radius_um=np.median((alpha*v[0]/cap_coeff(a))**(1/3)),initial_fraction=total[0]*alpha/env,
                start_joins=r['initial_joins'],total_joins=r['total_joins'],first_new=r['first_new'],onset=when,
                censor=r['censor'],last_t=t[-1],peak_share=max(np.bincount(gg,vv).max()/ww for vv,gg,ww in zip(v,g,total)))
            cut,wall=limits(S,h,a)
            for label,idx in [('start',0),('last',-1),('dominance',None if when is None else int(round(5*when)))]:
                if idx is None:continue
                vv=v[idx];gg=g[idx];rad=(vv*alpha/cap_coeff(a))**(1/3)
                ww=np.bincount(gg,vv);leader=ww.argmax()
                row.update({f'{label}_leader_members':int(sum(gg==leader)),f'{label}_leader_share':ww.max()/vv.sum(),
                            f'{label}_water_fraction':vv.sum()*alpha/env,
                            f'{label}_outside_face_water_fraction':vv[rad>cut+1e-7].sum()/vv.sum(),
                            f'{label}_cross_shell_water_fraction':vv[rad>wall+1e-7].sum()/vv.sum(),
                            f'{label}_cross_shell_lobes':int(sum(rad>wall+1e-7)),
                            f'{label}_leader_cross_shell_lobes':int(sum((rad>wall+1e-7)&(gg==leader))),
                            f'{label}_leader_cross_shell_water_fraction':vv[(gg==leader)&(rad>wall+1e-7)].sum()/ww.max()})
            for T in (36,90):
                rr=reads[str(T)]
                for name in ('components','share','water_frac','inventory_ratio'):
                    row[f'{name}_{T}']=rr[name] if rr else None
            rows.append(row)
    with (S/'readouts.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)));w.writeheader();w.writerows(rows)
    v=dict(cases=len(manifests),expected=len(expected),execution_errors=sorted(errors),histories=len(geo),
           paired_qualified=sum(r['paired_qualified'] for r in rows if r['arm']=='on'),max_relative_water_error=worst,
           max_intergroup_squared_footprint_penetration_um2=penetration,geometry_calibration=cal)
    (S/'verification.json').write_text(json.dumps(v,indent=2)+'\n');print(v,flush=True)
if __name__=='__main__':audit(Path(sys.argv[1]))
