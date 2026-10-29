"""Separate saved-data audit: no predictor/solver import, alternative linear algebra.

All compact sources and fitted predictions; independent surface-stencil checks
on the three fine-clock polarity starts (chosen before fitting results).
"""
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import expm_multiply
from scipy.stats import rankdata

HERE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/cell-role-predictors')


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        while data:=f.read(8*1024*1024):h.update(data)
    return h.hexdigest()


def rank_corr(x,y):
    if np.ptp(y)==0:return None
    a,b=rankdata(x),rankdata(y);a-=a.mean();b-=b.mean()
    return float(a@b/np.sqrt((a@a)*(b@b)))


def independent_surface(phi,dx):
    total=np.zeros(phi.shape[1:],float)
    for raw in phi:
        f=raw.astype(float);total+=3*f**2-2*f**3
    proxy,area=[],[]
    for raw in phi:
        f=raw.astype(float);h=3*f**2-2*f**3
        occupied=np.maximum(0,np.minimum(1,2*(total-h)));shell=f-f*f
        proxy.append(1-np.dot(shell.ravel(),occupied.ravel())/shell.sum())
        norm2=np.zeros_like(h)
        for axis in range(3):
            a=np.moveaxis(h,axis,0);grad=np.empty_like(a)
            grad[1:-1]=(a[2:]-a[:-2])/(2*dx)
            grad[0]=(a[1]-a[0])/dx;grad[-1]=(a[-1]-a[-2])/dx
            norm2+=np.moveaxis(grad,0,axis)**2
        area.append(float(np.sum(np.sqrt(norm2)*(1-occupied))*dx**3))
    return np.asarray(proxy),np.asarray(area)


def main():
    start=time.monotonic()
    if (ROOT/'review.json').exists():raise FileExistsError('Existing audit retained')
    p=json.loads((ROOT/'protocol.json').read_text());cfg=p['config']
    records=json.loads((ROOT/'records.json').read_text());results=json.loads((ROOT/'analysis.json').read_text())
    extraction=json.loads((ROOT/'extraction.json').read_text())
    assert digest(ROOT/'records.json')==extraction['records_sha256']
    for path,sha in {**p['source_sha256'],**p['review_sha256']}.items():assert digest(path)==sha,path
    errors={k:0. for k in ['outcome','feature','surface_proxy','surface_area','prediction','r2','rank','role_accuracy','sister']}
    counts=dict(compact_sources=0,surface_checkpoints=0,feature_records=0,models=0)
    for j,r in zip(p['jobs'],records):
        assert j['key']==r['key']
        for stage,window in cfg['windows'].items():
            path=j['paths'][stage];raw=Path(path).read_bytes();assert hashlib.sha256(raw).hexdigest()==p['input_sha256'][path]
            rows=json.loads(raw);selected=[x for x in rows if window[0]-1e-9<=x['time']<=window[1]+1e-9]
            assert len(selected)==161
            y=np.array([np.log(x['chemistry'][0]) for x in selected]).mean(0);y-=y.mean()
            errors['outcome']=max(errors['outcome'],float(abs(y-r['outcomes'][stage]).max()))
            counts['compact_sources']+=1
            if stage=='formation':assert rows[0]==r['initial']
        row=r['initial'];v=np.array(row['volumes']);d=np.array(row['delta']);n=len(v)
        g=v[:,None]*d;np.fill_diagonal(g,0);k=np.diag(g.sum(1))-g
        lam,e=eigh(k,np.diag(v))
        trace=1-cfg['beta']-(cfg['da']+cfg['db'])*lam
        det=cfg['beta']+(cfg['beta']*cfg['da']-cfg['db'])*lam+cfg['da']*cfg['db']*lam**2
        grow=(trace+np.sqrt((trace**2-4*det).astype(complex))).real/2
        active=(grow>1e-10)&(lam>1e-10)
        load=n*v*(e[:,active]**2).sum(1)/active.sum()
        c=np.array(row['centers']);pola=np.array(row['polarity']);rr=c-np.average(c,axis=0,weights=v)
        rad=np.sqrt((rr*rr).sum(1));mag=np.sqrt((pola*pola).sum(1))
        u=np.array(row['chemistry']);a=np.zeros((2*n,2*n))
        a[:n,:n]=np.eye(n)+cfg['da']*d;a[:n,n:]=-np.eye(n)
        a[n:,:n]=2*cfg['beta']*np.eye(n);a[n:,n:]=-cfg['beta']*np.eye(n)+cfg['db']*d
        linear=expm_multiply(a*cfg['forecast_duration'],(u-1).reshape(-1))[:n];linear-=linear.mean()
        expected=dict(degree=np.count_nonzero(g,axis=1),log_strength=np.log(g.sum(1)),log_volume=np.log(v),
            unstable_loading=load,polarity_magnitude=mag,radial_alignment=(rr*pola).sum(1)/rad/mag,radius=rad,
            exposure_proxy=r['surface']['exposure_proxy'],log_free_area=np.log(r['surface']['free_area']),
            initial_log_a=np.log(u[0])-np.log(u[0]).mean(),initial_log_b=np.log(u[1])-np.log(u[1]).mean(),
            linear_forecast=linear)
        for name,val in expected.items():errors['feature']=max(errors['feature'],float(abs(np.asarray(val)-r['features'][name]).max()))
        if r['clock']=='fine' and r['branch']=='polarity':
            path=j['paths']['checkpoint'];assert digest(path)==p['input_sha256'][path]
            with np.load(path,allow_pickle=False) as z:
                conf=json.loads(str(z['metadata']))['config']
                proxy,area=independent_surface(z['phi'],2*conf['extent']/conf['grid'])
            errors['surface_proxy']=max(errors['surface_proxy'],float(abs(proxy-r['surface']['exposure_proxy']).max()))
            errors['surface_area']=max(errors['surface_area'],float(abs(area-r['surface']['free_area']).max()))
            counts['surface_checkpoints']+=1
        counts['feature_records']+=1
    attributes=['degree','log_strength','log_volume','unstable_loading','polarity_magnitude','radial_alignment','radius','exposure_proxy','log_free_area','linear_forecast']
    specs={'zero':[],'initial_chemistry':['initial_log_a','initial_log_b']}
    for k in attributes:specs[k]=[k];specs['chemistry_plus_'+k]=['initial_log_a','initial_log_b',k]
    for fit in results['fits']:
        group=[r for r in records if r['clock']==fit['clock']];columns=specs[fit['model']]
        x=[];y=[];hs=[]
        for r in group:
            a=np.column_stack([r['features'][k] for k in columns]) if columns else np.empty((16,0))
            a=a-a.mean(axis=0);x.append(a);y.extend(r['outcomes'][fit['window']]);hs.extend([r['history']]*16)
        x=np.concatenate(x);y=np.array(y);mask=np.array(hs)==fit['history'];train=x[~mask]
        if columns:
            sd=np.sqrt(np.square(train).mean(0));keep=sd>1e-14;train=train[:,keep]/sd[keep]
            augmented=np.vstack([train,np.sqrt(cfg['ridge_penalty']*len(train))*np.eye(keep.sum())])
            coefficients=np.linalg.lstsq(augmented,np.r_[y[~mask],np.zeros(keep.sum())],rcond=None)[0]
            pred=(x[mask][:,keep]/sd[keep])@coefficients
        else:pred=np.zeros(mask.sum())
        recorded=np.concatenate([v['prediction'] for v in results['predictions'] if all(v[k]==fit[k] for k in ['clock','window','model','history'])])
        errors['prediction']=max(errors['prediction'],float(abs(pred-recorded).max()))
        r2=1-np.dot(pred-y[mask],pred-y[mask])/np.dot(y[mask],y[mask])
        errors['r2']=max(errors['r2'],abs(r2-fit['r2']))
        yy,pp=y[mask].reshape(4,16),pred.reshape(4,16)
        corr=[rank_corr(a,b) for a,b in zip(yy,pp)]
        if fit['rank_correlation'] is not None:errors['rank']=max(errors['rank'],abs(np.mean(corr)-fit['rank_correlation']))
        for margin in cfg['deadbands']:
            scores=[]
            for a,b in zip(yy,pp):
                pos,neg=a>margin,a<-margin
                scores.append((np.count_nonzero(b[pos]>0)/pos.sum()+np.count_nonzero(b[neg]<0)/neg.sum())/2)
            errors['role_accuracy']=max(errors['role_accuracy'],abs(np.mean(scores)-fit['role_scores'][str(margin)]['balanced_accuracy']))
        counts['models']+=1
    for s in results['sisters']:
        r=next(r for r in records if all(r[k]==s[k] for k in ['clock','history','branch']))
        y=np.array(r['features']['initial_log_a'] if s['window']=='initial' else r['outcomes'][s['window']]);same=[];other=[]
        for i in range(16):
            for j in range(i+1,16):
                (same if r['parents'][i]==r['parents'][j] else other).append((y[i]-y[j])**2/np.mean((y-y.mean())**2))
        errors['sister']=max(errors['sister'],abs(np.mean(same)/np.mean(other)-s['sister_to_nonsister_ratio']))
    assert all(v<1e-9 for v in errors.values()),errors
    assert results['all_gates_pass']
    review=dict(accepted=True,scope='Read-only exploratory analysis in three existing histories; not causal/biological validation.',
                independent_histories=3,counts=counts,errors=errors,seconds=time.monotonic()-start,
                protocol_sha256=digest(ROOT/'protocol.json'),records_sha256=digest(ROOT/'records.json'),
                analysis_sha256=digest(ROOT/'analysis.json'),review_source_sha256=digest(__file__),
                surface_scope='Independent source/stencil reconstruction on all16 cells of fine polarity starts in each of3 histories. All24 starts also pass extraction algebra and volume checks.')
    (ROOT/'review.json').write_text(json.dumps(review,indent=2,allow_nan=False)+'\n')
    (HERE/'review.json').write_text(json.dumps(review,indent=2,allow_nan=False)+'\n')
    print(json.dumps(review,indent=2))


if __name__=='__main__':main()
