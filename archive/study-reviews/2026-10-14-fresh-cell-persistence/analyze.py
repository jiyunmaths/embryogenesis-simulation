"""Read-only descriptive cellwise analysis; outputs confined to this directory."""
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
BRANCHES=['off','tension_adhesion','polarity','full']
def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def switches(x,margin):
    out=[]
    for column in x.T:
        signs=np.sign(column[np.abs(column)>margin])
        out.append(int(np.count_nonzero(np.diff(signs))))
    return out

def metrics(u,delta,volumes):
    log=np.log(u); x=log[:,0]-log[:,0].mean(axis=1,keepdims=True)
    ranks=rankdata(log[:,0],axis=1); ranks-=ranks.mean(axis=1,keepdims=True)
    corr=(ranks@ranks[0])/(np.linalg.norm(ranks,axis=1)*np.linalg.norm(ranks[0]))
    drift=np.sqrt(np.mean((log-log[0])**2,axis=1))
    g=volumes[:,:,None]*delta
    g=g.copy();idx=np.arange(g.shape[1]);g[:,idx,idx]=0
    assert np.allclose(g,g.transpose(0,2,1),atol=1e-10,rtol=1e-10)
    moran=x.shape[1]*np.einsum('ti,tij,tj->t',x,g,x)/(g.sum(axis=(1,2))*(x*x).sum(axis=1))
    return dict(rank_correlation_min=float(corr.min()),rank_correlation_final=float(corr[-1]),
                final_log_rms_drift_per_cell=drift[-1].tolist(),max_log_rms_drift_per_cell=drift.max(axis=0).tolist(),
                sign_switches={str(m):switches(x,m) for m in [.05,.1,.2]},
                moran_initial=float(moran[0]),moran_final=float(moran[-1]),moran_min=float(moran.min()),moran_max=float(moran.max()))

def load(p,pins):
    raw=p.read_bytes();h=hashlib.sha256(raw).hexdigest()
    candidates=[v for k,v in pins.items() if Path(k).resolve()==p.resolve()]
    assert candidates and all(v==h for v in candidates),str(p)
    rows=json.loads(raw);ids=np.array(sorted(rows[0]['ids']));data={k:[] for k in ['time','chemistry','delta','volumes','centers']}
    for r in rows:
        assert sorted(r['ids'])==ids.tolist() and len(set(r['ids']))==16 and not r['dividing_ids']
        order=np.array([r['ids'].index(i) for i in ids])
        data['time'].append(r['time']);data['chemistry'].append(np.array(r['chemistry'])[:,order])
        data['delta'].append(np.array(r['delta'])[np.ix_(order,order)])
        for k in ['volumes','centers']:data[k].append(np.array(r[k])[order])
    data={k:np.array(v) for k,v in data.items()}
    assert np.all(np.diff(data['time'])>0) and np.all(data['chemistry']>0)
    assert all(np.isfinite(a).all() for a in data.values())
    return data,ids,h

def checks():
    x=np.array([[-1,1],[-.01,.01],[1,-1]])
    assert switches(x,.1)==[1,1]
    assert switches(np.ones((4,3)),.1)==[0,0,0]
    # A swapping population preserves contrast but changes individual roles.
    u=np.exp(np.stack([np.array([[-1,1],[-1,1]]),np.array([[1,-1],[1,-1]])]))
    d=np.tile([[-1,1],[1,-1]],(2,1,1));v=np.ones((2,2))
    m=metrics(u,d,v);assert np.isclose(m['rank_correlation_final'],-1) and m['sign_switches']['0.1']==[1,1]
    assert np.isclose(m['moran_final'],-1)
    fixed=metrics(u[:1].repeat(2,axis=0),d,v)
    assert np.isclose(fixed['rank_correlation_final'],1) and fixed['final_log_rms_drift_per_cell']==[0,0]
    return 'deadband, fixed states, role exchange despite unchanged contrast, analytic Moran I: passed'

def run():
    check=checks();pins={};audit={}
    for name,date in [('formation','13'),('maintenance','14')]:
        p=Path(f'archive/study-reviews/2026-10-{date}-fresh-zygote-{name}/independent_review.json')
        pins[name]=json.loads(p.read_text())['original_files_sha256'];audit[str(p)]=digest(p)
    fig,axes=plt.subplots(4,3,figsize=(14,12),sharex=True,sharey=False)
    results=[];hashes={};pairs=[]
    for col,h in enumerate([1101,1102,1103]):
        for row,b in enumerate(BRANCHES):
            pair=[]
            for clock in ['coarse','fine']:
                name=f'h{h}_{b}_{clock}';paths={};ids=None
                for study in ['formation','maintenance']:
                    p=Path('output/studies')/f'fresh-zygote-{study}'/name/'gpu-history.json'
                    data,current,sha=load(p,pins[study]);hashes[str(p)]=sha;paths[study]=data
                    if ids is not None:assert np.array_equal(ids,current)
                    ids=current
                f,m=paths['formation'],paths['maintenance']
                assert f['time'][0]==18 and f['time'][-1]==m['time'][0]==78 and m['time'][-1]==258
                for k in ['chemistry','centers','volumes','delta']:assert np.array_equal(f[k][-1],m[k][0]),(name,k)
                result=dict(history=h,branch=b,clock=clock,ids=ids.tolist(),observations=len(m['time']),**metrics(m['chemistry'],m['delta'],m['volumes']))
                result['switching_ids']={k:ids[np.array(v)>0].tolist() for k,v in result['sign_switches'].items()}
                results.append(result);pair.append(result)
                if clock=='fine':
                    time=np.r_[f['time'],m['time'][1:]]
                    u=np.concatenate([f['chemistry'],m['chemistry'][1:]])
                    x=np.log(u[:,0]);x-=x.mean(axis=1,keepdims=True)
                    order=np.argsort(m['chemistry'][0,0]);ax=axes[row,col]
                    im=ax.pcolormesh(time,np.arange(16),x[:,order].T,cmap='RdBu_r',vmin=-3,vmax=3,shading='nearest',rasterized=True)
                    ax.axvline(78,color='k',lw=.8,ls='--');ax.set_yticks([0,5,10,15],ids[order][[0,5,10,15]])
                    if row==0:ax.set_title(f'History {h}')
                    if col==0:ax.set_ylabel(b.replace('_',' ')+'\nCell ID (fixed order)')
                    if row==3:ax.set_xlabel('Model time')
            scalar=['rank_correlation_min','rank_correlation_final','moran_initial','moran_final','moran_min','moran_max']
            pairs.append(dict(history=h,branch=b,sign_switches_agree=pair[0]['sign_switches']==pair[1]['sign_switches'],absolute_differences={k:abs(pair[0][k]-pair[1][k]) for k in scalar},max_drift_difference=max(float(np.max(np.abs(np.array(pair[0][k])-pair[1][k]))) for k in ['final_log_rms_drift_per_cell','max_log_rms_drift_per_cell'])))
    for p,h in hashes.items():assert digest(p)==h
    fig.suptitle('Do the same cells retain their relative chemical states?',fontsize=17)
    fig.subplots_adjust(top=.93,bottom=.09,right=.88,hspace=.18,wspace=.2)
    cax=fig.add_axes([.91,.2,.015,.6]);fig.colorbar(im,cax=cax,label='ln activator − cell mean (display clipped at ±3)')
    fig.text(.5,.025,'Three histories; four nested contexts; fine timestep. Fixed row order by activity at t=78 (dashed).\nContinuous states, not fate labels. Persistent color does not establish autonomous cell memory.',ha='center')
    fig.savefig(HERE/'cell-persistence.png',dpi=150);fig.savefig(HERE/'cell-persistence.svg');plt.close(fig)
    out=dict(independent_histories=3,new_simulations=0,window=[78,258],checks=check,input_sha256=hashes,review_sha256=audit,source_sha256=digest(__file__),plan_sha256=digest('docs/fresh_cell_persistence.md'),paths=results,pairs=pairs)
    (HERE/'results.json').write_text(json.dumps(out,indent=2)+'\n')
    for r in results:
        if r['clock']=='fine':print(r['history'],r['branch'],'rank',r['rank_correlation_min'],r['rank_correlation_final'],'switches',r['switching_ids'],'drift max',max(r['max_log_rms_drift_per_cell']),'Moran',r['moran_initial'],r['moran_final'])
    print('all switch counts match:',all(p['sign_switches_agree'] for p in pairs))
if __name__=='__main__':run()
