"""Independent saved-array cleavage audit; no assay imports or integration."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def audit(root):
    root=Path(root);reg=json.loads((root/'registration.json').read_text());cfg=reg['protocol']
    r=json.loads((root/'result.json').read_text());N=cfg['cells'];p=cfg['parameters'];lp=cfg['ligand_parameters'];limits=cfg['limits']
    checks=[];reconstructed={}
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):
        reconstructed[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def load(folder,key):
        with np.load(Path(folder)/'cases'/f'{key}.npz',allow_pickle=False) as z:return {k:z[k] for k in z.files}
    def fields(y,c):
        y=np.atleast_2d(y);n=len(c)
        return np.concatenate([y[:,:4*n].reshape(len(y),n,4),(y[:,4*n:5*n]/c)[...,None]],axis=2)
    def families(f,c):
        return f if len(c)==N else (f[:,::2,:]*c[::2,None]+f[:,1::2,:]*c[1::2,None])/(c[::2]+c[1::2])[None,:,None]
    def mapping(s,arm):
        if arm=='undivided':
            c=np.ones(N);fam=np.arange(N);y=s.copy();n=N
        else:
            c=np.full(2*N,.5);fam=np.repeat(np.arange(N),2);n=2*N
            x=np.repeat(s[:4*N].reshape(N,4),2,axis=0)
            if arm=='ring_erased':x[:]=np.sum(s[:4*N].reshape(N,4),axis=0)/N
            y=np.r_[x.ravel(),np.repeat(.5*s[4*N:5*N],2),s[-2:]]
        g=np.zeros((n,n));w=cfg['edge_conductance']
        if arm=='lifted':
            for i in range(N):
                j=(i+1)%N
                for a in (2*i,2*i+1):
                    for b in (2*j,2*j+1):g[a,b]=g[b,a]=w/4
                g[2*i,2*i+1]=g[2*i+1,2*i]=2*w
        else:
            for i in range(n):g[i,(i+1)%n]=g[(i+1)%n,i]=w if arm=='undivided' else 2*w
        return y,c,fam,g
    Gmax=(p['vsg1']+p['vsg2'])/p['kdg'];Nmax=(p['vsn1']+p['vsn2'])/p['kdn'];Rmax=(p['vsfr1']+p['vsfr2'])/p['kdfr']
    source_max=(lp['basal']+lp['vsf']*Nmax**lp['z']/(lp['Kaf']**lp['z']+Nmax**lp['z']))/lp['kdf']
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live-source:'+path,sha(path)==pin)
        check('archived-source:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in {**cfg['parent_receipts'],**cfg['source_files']}.items():check('parent:'+path,sha(path)==pin)
    receipt=json.loads((root/'completion.json').read_text())
    for name in ('result','registration'):check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    tasks=reg['tasks'];records={t['key']:t for t in r['cases']};cache={t['key']:load(root,t['key']) for t in tasks}
    check('bounded-task-set',len(tasks)==32 and set(cache)==set(records))
    check('exact-file-set',{z.stem for z in (root/'cases').glob('*.npz')}==set(cache))
    outcomes={(o['arm'],o['sign'],o['variant']):o for o in r['outcomes']};seen=set();classes=[]
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];s=load(cfg['parent_root'],t['parent'])['state'][-1]
        expected,c,fam,g=mapping(s,t['arm']);n=len(c);Fmax=max(source_max,float(np.max(expected[4*n:5*n]/c)))
        scale=np.array([Gmax,Nmax,Rmax,1.,Fmax]);bounds=np.r_[np.tile(scale[:4],n),c*Fmax];size=len(bounds)
        f=fields(y,c)
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==records[key]['sha256'])
        check(key+':metadata',all(records[key].get(k)==v for k,v in t.items()))
        check(key+':finite',all(np.isfinite(a).all() for a in d.values()))
        check(key+':observations',np.array_equal(d['times'],np.arange(100.,190.125,.25)))
        check(key+':internal-order',np.all(np.diff(d['internal_times'])>0))
        check(key+':max-step',np.max(np.diff(d['internal_times']))<=.25+1e-12)
        gate(key+':initial',float(not all(np.array_equal(expected,a) for a in [d['initial'],y[0],d['internal_state'][0]])),0.)
        gate(key+':structure',float(not(np.array_equal(c,d['capacities']) and np.array_equal(fam,d['family']) and np.array_equal(g,d['conductances']))),0.)
        gate(key+':source',float(not np.array_equal(s,d['source_initial'])),0.)
        gate(key+':interval',max(abs(d['internal_times'][0]-100.),abs(d['internal_times'][-1]-190.)),0.)
        gate(key+':capacity',abs(c.sum()-N),limits['partition'])
        gate(key+':ligand-partition',abs(y[0,4*n:5*n].sum()-s[4*N:5*N].sum()),limits['partition'])
        gate(key+':budget-partition',np.max(abs(y[0,-2:]-s[-2:])),0.)
        gate(key+':activity-total',np.max(abs(np.sum(f[0,:,:4]*c[:,None],axis=0)-s[:4*N].reshape(N,4).sum(0))),limits['partition'])
        if t['arm']=='ring_erased':check(key+':zero-initial-activity-contrast',np.max(np.ptp(f[0,:,:4],axis=0))==0.)
        else:check(key+':exact-activity-copy',np.array_equal(f[0,:,:4],s[:4*N].reshape(N,4)[fam]))
        check(key+':continuous-signal',np.array_equal(f[0,:,4],s[4*N:5*N][fam]))
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            gate(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/bounds)),float(np.max(z[:,:size]/bounds-1))),limits['physical_box'])
            Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1];origin=N*cfg['initial_ligand_concentration']
            gate(key+':budget-'+label,np.max(abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),limits['budget'])
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:size]
            gate(key+':path',np.max(abs(y[:,:size]-other)/bounds),limits['normalized_path'])
            mask=(y[:,:size]>limits['log_floor']*bounds)&(other>limits['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(y[:,:size][mask])-np.log(other[mask])),initial=0.),limits['positive_log_path'])
        if t['arm']!='undivided':
            gate(key+':sister-symmetry',np.max(abs(f[:,::2,:]-f[:,1::2,:])/scale),limits['uniformity'])
        if t['arm']=='lifted':
            ref=cache[f"undivided-{t['sign']}-{t['variant']}"]
            gate(key+':lifted-path',np.max(abs(families(f,c)-fields(ref['state'],ref['capacities']))/scale),limits['lifted_path'])
            gate(key+':lifted-budgets',np.max(abs(y[:,-2:]-ref['state'][:,-2:]))/max(1.,float(np.max(abs(ref['state'][:,-2:])))),limits['lifted_path'])
        if t['sign']=='plus':
            ref=cache[f"{t['arm']}-minus-{t['variant']}"]
            gate(key+':rotation',np.max(abs(np.roll(f,1 if t['arm']=='undivided' else 2,axis=1)-fields(ref['state'],ref['capacities']))/scale),limits['rotation'])
        if t['arm'] not in seen:
            K=np.diag(g.sum(1))-g;ev=np.linalg.eigvalsh(K/np.sqrt(c[:,None]*c[None,:]))
            v=((-1.)**np.arange(N))[fam];lam=float(v@K@v/np.sum(c*v*v));res=np.max(abs(K@v/c-lam*v))
            gate(t['arm']+':spectrum-psd',max(0.,-min(ev)),limits['spectrum'])
            gate(t['arm']+':motif-residual',res,limits['spectrum'])
            gate(t['arm']+':motif-eigenvalue',abs(lam-cfg['edge_conductance']*(4 if t['arm'] in ('undivided','lifted') else 8)),limits['spectrum'])
            a=r['spectra'][t['arm']]
            check(t['arm']+':eigenvalues',np.allclose(ev,a['eigenvalues'],rtol=1e-12,atol=1e-14))
            check(t['arm']+':spectrum-fields',np.isclose(lam,a['inherited_motif_eigenvalue'],atol=1e-14) and a['capacity_sum']==c.sum() and a['edge_conductance_maximum']==g.max())
            seen.add(t['arm'])
        z=f[...,:2]/scale[:2];ranges=np.ptp(z,axis=1);center=z-z.mean(1,keepdims=True);cov=np.mean(center[:,:,0]*center[:,:,1],1)
        family=families(f,c)[...,:2]/scale[:2];v=(-1.)**np.arange(N)
        proj=np.mean((family-family.mean(1,keepdims=True))*v[None,:,None],axis=1)
        src=s[:4*N].reshape(N,4)[:,:2]/scale[:2];reference=np.mean((src-src.mean(0))*v[:,None],axis=0)
        late=d['times']>=170.;sustained=bool(np.all(ranges[late]>.001) and np.all(cov[late]<0))
        same=bool(np.all(proj[late]*reference>0));reverse=bool(np.all(proj[late]*reference<0))
        if t['arm']=='ring_erased':
            classification='no_resolved_reconstruction' if not sustained else 'reconstructed_donor_aligned' if same else 'reconstructed_donor_reversed' if reverse else 'reconstructed_other'
        else:classification='lost' if not sustained else 'retained' if same else 'donor_reversed' if reverse else 'reorganized'
        expected=dict(sustained_opposing_contrast=sustained,classification=classification,initial_ranges=ranges[0],final_ranges=ranges[-1],
            late_minimum_ranges=ranges[late].min(0),source_projection=reference,final_family_projection=proj[-1],
            donor_alignment_preserved=same,donor_alignment_reversed=reverse,final_ligand_range=np.ptp(f[-1,:,4]),
            daughter_activity_copy_imposed=t['arm'] in ('lifted','ring_inherit'),autonomous_identity_established=False)
        actual=outcomes[(t['arm'],t['sign'],t['variant'])]
        for name,value in expected.items():
            ok=actual[name]==value if isinstance(value,(bool,str)) else np.allclose(actual[name],value,rtol=1e-12,atol=1e-14)
            check(key+':outcome-'+name,ok)
        check(key+':classification-primary',classification==outcomes[(t['arm'],t['sign'],cfg['primary_variant'])]['classification'])
        classes.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],classification=classification))
    check('all-gates-reconstructed',set(reconstructed)=={a['name'] for a in r['checks']})
    for original in r['checks']:
        name=original['name'];check(name+':reported-value',np.isclose(reconstructed[name],original['value'],rtol=1e-12,atol=1e-15))
        check(name+':reported-pass',original['passed']==bool(reconstructed[name]<=original['limit']))
    check('no-expansion',r['integrations']==32 and r['new_prefix_integrations']==r['root_calls']==r['fits']==r['new_developmental_histories']==0)
    check('registered-numerics-pass',r['numerical_checks_passed'] and not r['failed_checks'])
    report=dict(passed=all(a['passed'] for a in checks),check_count=len(checks),checks=checks,failed=[a for a in checks if not a['passed']],
        reconstructed_numerical_checks=len(reconstructed),classifications=classes,additional_integrations=0,
        auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('checks','classifications')},indent=2))
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);args=p.parse_args();audit(args.root)
