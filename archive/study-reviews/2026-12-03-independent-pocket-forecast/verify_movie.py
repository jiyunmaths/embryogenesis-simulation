"""Recount the held-out volume errors and check direct start-to-target correspondence."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from test_movie import HERE,ENDPOINTS,frame,forecast,track,FIT

def reproduce_e2():
    fit=json.loads(FIT.read_text())
    previous=json.loads((HERE.parent/'2026-12-02-e2-pocket-tracking/results.json').read_text())
    pair=next(r['pockets']['1.8'][:2] for r in previous['frames'] if r['clock']=='08:35:13')
    v=fit['measurements']['1.8'][0]
    group=dict(volumes=v,centers=[r['center_um'] for r in pair])
    early=[{'groups':{'tissue':{'1.8':group}}}]*2
    known=next(r['primary'] for r in fit['records'] if r['score']['strict'])
    out=forecast(early,minutes=np.array(fit['times'])+1.)['hydraulic']['Radau']
    volume_err=float(np.max(abs(np.array(out['readings'])-known['values'])))
    clock_err=abs(out['events_min'][0]-1-known['events'][0])
    assert volume_err<2e-6 and clock_err<1e-5
    return dict(max_volume_discrepancy_pL=volume_err,crossover_discrepancy_min=clock_err)

def main(raw):
    P=json.loads((HERE/'forecast.json').read_text())
    S=json.loads((HERE/'scores.json').read_text())
    assert track.digest(HERE/'forecast.json')==S['forecast_sha256']==(HERE/'forecast.sha256').read_text().strip()
    assert {x['index'] for x in P['inputs']}=={1,7}
    start=frame(7,raw)
    figures={}
    audit=[]
    for idx,row in zip(ENDPOINTS,S['observations'][2:],strict=True):
        f=frame(idx,raw)
        assert f['sha256']==row['sha256']
        s=f['spacing']
        shift=np.rint((f['center']-start['center'])/s).astype(int)
        ranks_initial=P['inputs'][1]['groups']['tissue']['1.8']['ranks']
        ranks=row['groups']['tissue']['1.8']['ranks']
        vols=[];overlaps=[]
        for j,i in zip(ranks,ranks_initial):
            if j is None:
                vols.append(None);overlaps.append(None);continue
            dst=f['labels']['1.8']==j
            src=start['labels']['1.8']==i
            from_=[];to=[]
            for n,k in zip(src.shape,shift):
                from_.append(slice(max(0,-k),min(n,n-k)));to.append(slice(max(0,k),min(n,n+k)))
            overlap=int(np.count_nonzero(src[tuple(from_)]&dst[tuple(to)]))
            vol=float(dst.sum()*np.prod(s)/1000)
            vols.append(vol);overlaps.append(overlap/min(int(src.sum()),int(dst.sum())))
        assert np.allclose([v for v in vols if v is not None],[v for v in row['groups']['tissue']['1.8']['volumes'] if v is not None],atol=1e-12)
        audit.append(dict(frame=idx,volumes=vols,direct_minute1_overlap=overlaps))
    tv=np.asarray(P['forecast_minutes'])
    obs=np.array([e['volumes'] for e in audit],float)
    measured=np.array([r['groups']['tissue']['1.8']['volumes'] for r in S['observations']],float)
    ok=np.isfinite(obs).all(axis=1)
    fig,axes=plt.subplots(1,2,figsize=(9,3.55),layout='constrained')
    names=('hydraulic','linear')
    errors={}
    for name,arr in zip(names,(P['hydraulic']['Radau']['readings'],P['linear']['readings'])):
        arr=np.array(arr)
        if ok.any():
            errors[name]=float(np.abs(arr[ok]-obs[ok]).sum()/(2*ok.sum()))
            assert abs(errors[name]-S['scores']['tissue']['1.8'][name]['mae_pL'])<1e-12
    for col,ax in enumerate(axes):
        for k in ('1.5','2.1'):
            sen=[r['groups']['tissue'][k]['volumes'][col] for r in S['observations']]
            ax.plot(range(6),[np.nan if v is None else v for v in sen],color='.78',lw=1)
        ax.plot(range(6),measured[:,col],color='#132e35',label='Movie, primary threshold',marker='o',ms=4)
        for name,values,color,style in [('Hydraulic',P['hydraulic']['Radau']['readings'],'#b14c2e','-'),
                                       ('Early linear rate',P['linear']['readings'],'#486eaa','--')]:
            ax.plot(np.r_[1,tv],np.r_[measured[1,col],np.array(values)[:,col]],color=color,ls=style,label=name)
        ax.axvline(1,color='.5',ls=':',lw=.9)
        ax.set(xlabel='Minutes from burst start',title=('Pocket A','Pocket B')[col],xticks=range(6))
        ax.spines[['right','top']].set_visible(False)
    axes[0].set_ylabel('Enclosed volume (pL)')
    axes[0].legend(loc='best',frameon=False,fontsize=8)
    fig.savefig(HERE/'e4_forecast.png',dpi=170)
    (HERE/'audit.json').write_text(json.dumps(dict(paired=len(tv[ok]),recounted_mae_pL=errors,checks=audit,e2_reproduction=reproduce_e2()),indent=2)+'\n')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('raw',type=Path)
    main(parser.parse_args().raw)
