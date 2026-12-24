"""Independent explicit grouped-double-sum audit; production data are read only."""
import argparse, hashlib, itertools, json, math
from pathlib import Path

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-organization-decomposition')
OUT=Path('/tmp/contact_organization_independent_audit.json')
COMP=('weights','chemical_values','shared_edges','gained_edges','lost_edges')
BRANCHES=('no_division','division')
CLOCKS=('fine','refined')

def read(p): return json.loads(Path(p).read_text())
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for c in iter(lambda:f.read(8*1024*1024),b''): h.update(c)
    return h.hexdigest()

def source(row, entry, concentration=None):
    fam=sorted(entry['addresses']); assert len(fam)==len(set(fam))==32
    assert all(len(a)==5 for a in fam)
    count=len(row['addresses']); assert count in (32,64)
    assert len(set(row['addresses']))==count
    grouped=[]
    for a in fam:
        inds=[i for i,b in enumerate(row['addresses']) if (b[:-1] if count==64 else b)==a]
        assert len(inds)==(2 if count==64 else 1)
        grouped.append(inds)
    assert set(itertools.chain.from_iterable(grouped))==set(range(count))
    v=row['volumes']; n=row['paths']['2']['concentrations'][0][0] if concentration is None else concentration
    assert len(n)==len(v)==count and all(math.isfinite(q) and q>0 for q in n+v)
    x=[math.fsum(v[i]*n[i] for i in inds)/math.fsum(v[i] for i in inds) for inds in grouped]
    parent={a:p for a,p in zip(entry['addresses'],entry['parents'])}
    graph=row['conductance']; w=[]
    for i,a in enumerate(fam):
        wr=[]
        for j,b in enumerate(fam):
            wr.append(0. if i==j or parent[a]==parent[b] else math.fsum(graph[k][l] for k in grouped[i] for l in grouped[j]))
        w.append(wr)
    assert all(math.isfinite(w[i][j]) and w[i][j]>=0 and abs(w[i][j]-w[j][i])<1e-14 for i in range(32) for j in range(32))
    return w,x

def center(x):
    z=[math.log(t) for t in x]; mu=math.fsum(z)/len(z)
    z=[t-mu for t in z]; var=math.fsum(t*t for t in z)
    assert var>1e-24
    return z,var

def moran(w,x):
    n=len(x); z,var=center(x); total=math.fsum(itertools.chain.from_iterable(w)); assert total>0
    return n*math.fsum(w[i][j]*z[i]*z[j] for i in range(n) for j in range(n))/(total*var)

def decompose(w0,x0,w1,x1):
    I00=moran(w0,x0); I10=moran(w1,x0); I01=moran(w0,x1); I11=moran(w1,x1)
    cw=((I10-I00)+(I11-I01))/2; cx=((I01-I00)+(I11-I10))/2
    z0,v0=center(x0); z1,v1=center(x1); t0=math.fsum(itertools.chain.from_iterable(w0)); t1=math.fsum(itertools.chain.from_iterable(w1))
    parts={k:[] for k in COMP[2:]}; counts={k:0 for k in COMP[2:]}; masses={k:{'off':[], 'on':[]} for k in COMP[2:]}
    for i in range(32):
        for j in range(32):
            a,b=w0[i][j],w1[i][j]
            kind='shared_edges' if a>0 and b>0 else 'gained_edges' if b>0 else 'lost_edges' if a>0 else None
            if kind is None: continue
            if i<j: counts[kind]+=1
            parts[kind].append(16*(b/t1-a/t0)*(z0[i]*z0[j]/v0+z1[i]*z1[j]/v1))
            masses[kind]['off'].append(a/t0); masses[kind]['on'].append(b/t1)
    components={'weights':cw,'chemical_values':cx,**{k:math.fsum(v) for k,v in parts.items()}}
    assert abs(cw+cx-(I11-I00))<1e-12
    assert abs(math.fsum(components[k] for k in COMP[2:])-cw)<1e-12
    return {'hybrids':dict(off_weights_off_values=I00,on_weights_off_values=I10,off_weights_on_values=I01,on_weights_on_values=I11),
        'total_difference':I11-I00,'joint_difference':I11-I10-I01+I00,'components':components,'support_counts':counts,
        'total_weight':dict(off=t0,on=t1),'normalized_mass':{k:{a:math.fsum(v) for a,v in d.items()} for k,d in masses.items()}}

def main():
    protocol=read(ROOT/'protocol.json'); mismatches=[f for f,h in protocol['pinned_sha256'].items() if sha(f)!=h]; assert not mismatches,mismatches
    out={'protocol_sha256':sha(ROOT/'protocol.json'),'histories':{},'pinned_inputs_checked':len(protocol['pinned_sha256']),'all_reference_pairings':0,'endpoints_reconstructed':0}
    for h,s in protocol['sources'].items():
        a=read(s['assessment']); a=a.get('registered_assessment',a)
        hd={'clocks':{}}
        for c in CLOCKS:
            entry=read(s['entries'][c])[-1]; assert entry['time']==16.2
            branches={}
            for b in BRANCHES:
                arms={}
                for f in ('off','on'):
                    root=Path(s['arms'][f+'_'+b]); folder=root/f'h{h}_{b}_{c}'
                    row=read(folder/'history.json')[-1]; assert row['time']==24
                    w,x=source(row,entry); online=moran(w,x)
                    assert abs(online-a['primary_values'][c][f+'_'+b])<1e-12
                    out['endpoints_reconstructed']+=1
                    refs={}
                    for j in read(root/'references/protocol.json')['jobs']:
                        if j['source']!=folder.name:continue
                        rf=root/'references'/j['key']; rr=read(rf/'result.json'); assert rr['passed']
                        assert sha(rf/'samples.json')==rr['files']['samples.json']
                        ss=[q for q in read(rf/'samples.json') if q['time']==24 and q['ids']==row['ids']]
                        assert ss and all(q==ss[0] for q in ss)
                        wr,xr=source(row,entry,ss[0]['concentrations'][0]); assert wr==w
                        refs[j['key']]=xr
                    assert len(refs)==4
                    arms[f]={'weights':w,'values':x,'references':refs}
                off,on=arms['off'],arms['on']; d=decompose(off['weights'],off['values'],on['weights'],on['values'])
                refs=[]
                for offkey,onkey in itertools.product(off['references'],on['references']):
                    rd=decompose(off['weights'],off['references'][offkey],on['weights'],on['references'][onkey])
                    refs.append({'off':offkey,'on':onkey,'components':rd['components']})
                assert len(refs)==16
                out['all_reference_pairings']+=len(refs)
                d['reference_pairs']=refs
                d['reference_maximum']={k:max(abs(r['components'][k]-d['components'][k]) for r in refs) for k in COMP}
                branches[b]=d
            total=branches['division']['total_difference']-branches['no_division']['total_difference']
            assert abs(total-a['primary_interaction'][c])<1e-12
            interactions={k:branches['division']['components'][k]-branches['no_division']['components'][k] for k in COMP}
            hd['clocks'][c]={'branches':branches,'interaction_components':interactions,'total_interaction':total}
        summaries={}
        for k in COMP:
            timing=math.fsum(abs(hd['clocks']['fine']['branches'][b]['components'][k]-hd['clocks']['refined']['branches'][b]['components'][k]) for b in BRANCHES)
            solver=max(math.fsum(hd['clocks'][c]['branches'][b]['reference_maximum'][k] for b in BRANCHES) for c in CLOCKS)
            threshold=max(protocol['effect_floor'],protocol['uncertainty_multiplier']*max(timing,solver))
            effects={c:hd['clocks'][c]['interaction_components'][k] for c in CLOCKS}
            summaries[k]={'interactions':effects,'conservative_timestep_uncertainty':timing,'conservative_solver_uncertainty':solver,
               'resolution_threshold':threshold,'resolved':effects['fine']*effects['refined']>0 and min(abs(t) for t in effects.values())>threshold,
               'signed_fraction_of_total':{c:effects[c]/hd['clocks'][c]['total_interaction'] for c in CLOCKS}}
        hd['component_resolution']=summaries; out['histories'][h]=hd
    mismatches=[f for f,h in protocol['pinned_sha256'].items() if sha(f)!=h]; assert not mismatches,mismatches
    out['independently_reconstructed']=True
    if (ROOT/'report.json').exists():
        report=read(ROOT/'report.json'); errors=[]; checks=[0]
        def compare(x,y,p):
            if isinstance(x,dict):
                for k,v in x.items(): compare(v,y[k],p+'.'+k)
            elif isinstance(x,list):
                assert len(x)==len(y),p
                for i,(v,t) in enumerate(zip(x,y)): compare(v,t,p+f'[{i}]')
            elif isinstance(x,bool): assert x==y,p
            elif isinstance(x,(float,int)):
                errors.append(abs(x-y)); checks[0]+=1; assert abs(x-y)<1e-12,(p,x,y)
            else: assert x==y,(p,x,y)
        for h in out['histories']: compare(out['histories'][h],report['histories'][h],h)
        out['production_report_compared']=True;out['compared_scalars']=checks[0];out['maximum_numeric_discrepancy']=max(errors)
        out['production_report_sha256']=sha(ROOT/'report.json')
    OUT.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='histories'},indent=2))
    print(json.dumps({h:d['component_resolution'] for h,d in out['histories'].items()},indent=2))
if __name__=='__main__':main()
