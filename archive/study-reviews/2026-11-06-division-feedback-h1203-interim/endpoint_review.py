import sys,json
from pathlib import Path
import numpy as np
sys.path.insert(0,'/home/sji/Documents/Programming/Python/embryogenesis-simulation')
from embryo.division_feedback_assays import family_measurement,interaction
from embryo.proliferation_assays import whole_generation_overlap
S=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies')
ROOT=S/'whole-generation-feedback-h1203-optimized-resume'
ON=S/'whole-generation-formation-h1203-memory-recovery'
BASE=Path(json.load(open(ON/'protocol.json'))['baseline'])
ENTRY=S/'formation-during-division/sources'
values={}; rows={}; errors={}; out={}
for clock in ('fine','refined'):
    entry=json.load(open(ENTRY/clock/'history.json'))[-1]
    values[clock]={}; rows[clock]={};errors[clock]={}
    for feedback in ('on','off'):
        for branch in ('no_division','division'):
            arm=feedback+'_'+branch
            root=(BASE if branch=='no_division' else ON/'division') if feedback=='on' else ROOT/branch
            folder=root/f'h1203_{branch}_{clock}'
            history=json.load(open(folder/'history.json')); end=history[-1]
            m=family_measurement(end,entry); values[clock][arm]=m['moran_excluding_original_sisters']
            # Independent explicit double-sum, parents mask, volume means.
            fams=sorted(entry['addresses']); n=np.asarray(end['paths']['2']['concentrations'])[0,0]; vol=np.array(end['volumes']); g=np.array(end['conductance']); idx=[[i for i,a in enumerate(end['addresses']) if (a[:-1] if branch=='division' else a)==f] for f in fams]
            fn=np.array([sum(vol[i]*n[i] for i in inds)/sum(vol[i] for i in inds) for inds in idx]); z=np.log(fn);z-=sum(z)/32
            parents=[entry['parents'][entry['addresses'].index(a)] for a in fams]; W=0.;num=0.
            for i in range(32):
                for j in range(32):
                    if i!=j and parents[i]!=parents[j]:
                        w=sum(g[u,v] for u in idx[i] for v in idx[j]); W+=w;num+=w*z[i]*z[j]
            explicit=32*num/(W*sum(q*q for q in z))
            assert abs(explicit-values[clock][arm])<1e-14
            mechanical=json.load(open(folder/'mechanical-events.json')); overlap=whole_generation_overlap(history,mechanical)
            refs=json.load(open(root/'references/protocol.json'));ref_errors={};pending=[]
            for ref in [j for j in refs['jobs'] if j['source']==folder.name]:
                rp=root/'references'/ref['key'];
                if not (rp/'result.json').exists():pending.append(ref['key']);continue
                rr=json.load(open(rp/'result.json')); assert rr['passed'];samples=json.load(open(rp/'samples.json')); sample=next(s for s in samples if s['time']==24 and s['ids']==end['ids'])
                # explicit volume family concentrations, same geometry
                nn=np.array(sample['concentrations'])[0]; fref=np.array([sum(vol[i]*nn[i] for i in inds)/sum(vol[i] for i in inds) for inds in idx]);zr=np.log(fref);zr-=zr.mean();rrnum=0
                for i in range(32):
                    for j in range(32):
                        if i!=j and parents[i]!=parents[j]:rrnum+=sum(g[u,v] for u in idx[i] for v in idx[j])*zr[i]*zr[j]
                refI=32*rrnum/(W*(zr@zr));ref_errors[ref['key']]=abs(refI-explicit)
            errors[clock][arm]=max(ref_errors.values()) if len(ref_errors)==4 else None
            rows[clock][arm]=dict(moran_sister_excluded=values[clock][arm],moran_all=m['moran'],explicit_error=abs(explicit-values[clock][arm]),time=end['time'],cells=len(end['ids']),logN_sd=end['log_N_sd'],axis_ratio=end['axis_ratio'],total_volume=sum(end['volumes']),counts={k:{str(x):v.count(x) for x in (-1,0,1)} for k,v in end['profiles'].items()},formation=overlap,reference_errors=ref_errors,pending_references=pending)
            if (root/'review.json').exists():rows[clock][arm]['branch_review']= {k:v for k,v in json.load(open(root/'review.json')).items() if k in ('aggregate_accepted','cell_specific_claims_qualified')}
    
timing=sum(abs(values['fine'][a]-values['refined'][a]) for a in values['fine'])
print(json.dumps(dict(primary_values=values,interaction={c:interaction(v) for c,v in values.items()},timestep_uncertainty=timing,timestep_threshold=max(.01,5*timing),reference_uncertainties=errors,rows=rows),indent=2))
