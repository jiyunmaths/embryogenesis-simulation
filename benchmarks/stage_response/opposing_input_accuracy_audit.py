"""Independent four-case correction audit, retaining the original array-reader checks."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def audit(root):
    root=Path(root);read=lambda p:json.loads(Path(p).read_text())
    reg=read(root/'registration.json');cfg=reg['protocol'];r=read(root/'result.json')
    n=cfg['cells'];p=cfg['parameters'];lp=cfg['ligand_parameters'];L=cfg['limits'];checks=[];gates={}
    def check(name,ok):checks.append(dict(name=name,passed=bool(ok)))
    def gate(name,value,limit):gates[name]=float(value);check(name,np.isfinite(value) and value<=limit)
    def load(folder,key):
        with np.load(Path(folder)/'cases'/f'{key}.npz',allow_pickle=False) as d:return {k:d[k] for k in d.files}
    def fields(y,c):return np.concatenate([y[:,:4*n].reshape(-1,n,4),(y[:,4*n:5*n]/c)[...,None]],2)
    B=np.array([(p['vsg1']+p['vsg2'])/p['kdg'],(p['vsn1']+p['vsn2'])/p['kdn'],(p['vsfr1']+p['vsfr2'])/p['kdfr'],1.])
    bound=(lp['basal']+lp['vsf']*B[1]**lp['z']/(lp['Kaf']**lp['z']+B[1]**lp['z']))/lp['kdf']
    for i,(path,pin) in enumerate(reg['sources_sha256'].items()):
        check('live:'+path,sha(path)==pin);check('archive:'+path,sha(root/'source'/f'{i:02d}-{Path(path).name}')==pin)
    for path,pin in {**cfg['parent_receipts'],**cfg['source_files']}.items():check('parent:'+path,sha(path)==pin)
    receipt=read(root/'completion.json')
    for name in ['result','registration']:check(name+'-receipt',sha(root/(name+'.json'))==receipt[name+'_sha256'])
    correction=reg['correction'];parent=Path(correction['parent_root']);oldreg=read(parent/'registration.json');old=read(parent/'result.json')
    check('unchanged-scientific-protocol',cfg==oldreg['protocol'])
    expected={f'{arm}-{sign}-BDF_original' for arm in ['bounded_opposing','saturated_opposing'] for sign in ['plus','minus']}
    check('exact-original-failure-set',{v['name'] for v in old['failed_checks']}=={k+':positive-log' for k in expected})
    check('four-executed-tasks',{t['key'] for t in reg['executed_tasks']}==expected and len(reg['executed_tasks'])==4)
    check('correction-parameters',correction['corrected_atol']==1e-15 and correction['new_integrations']==4 and correction['reused_trajectories']==28)
    check('exact-overrides',correction['solver_overrides']=={k:dict(method='BDF',rtol=1e-10,atol=1e-15) for k in expected} and r['solver_overrides']==correction['solver_overrides'])
    check('recorded-corrected-cases',set(r['corrected_cases'])==expected)
    for path,pin in correction['parent_pins'].items():check('correction-parent:'+path,sha(path)==pin)
    manifest=read(parent/'artifact_manifest.json')
    for path,v in manifest['files'].items():check('preserved-parent:'+path,sha(parent/path)==v['sha256'])
    check('original-failure-preserved',not old['numerical_checks_passed'] and len(old['failed_checks'])==4 and r['original_failed_assay_preserved'])
    reused=set()
    for t in reg['tasks']:
        for suffix in ['.npz','.json']:
            relative='cases/'+t['key']+suffix;file=root/relative
            if t['key'] in expected:
                check(relative+':fresh-file',file.is_file() and not file.is_symlink())
            else:
                reused.add(relative);record=reg['reused_files'].get(relative,{})
                check(relative+':reused-link',file.is_symlink() and file.resolve()==(parent/relative).resolve())
                check(relative+':reused-hash',record.get('sha256')==sha(file)==sha(parent/relative) and record.get('path')==str(file.resolve()))
    check('exact-reference-set',set(reg['reused_files'])==reused and len(reused)==56)
    tasks=reg['tasks'];cache={t['key']:load(root,t['key']) for t in tasks};records={o['key']:o for o in r['cases']}
    check('task-set',len(tasks)==32 and len(cache)==32 and set(cache)==set(records))
    check('exact-case-files',{d.stem for d in (root/'cases').glob('*.npz')}==set(cache))
    outcomes={(o['arm'],o['sign'],o['variant']):o for o in r['outcomes']};classified=[]
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];s=load(cfg['source_root'],t['parent']);initial=s['state'][-1];c=s['capacities']
        ids=(np.array(cfg['targets_plus'])+(cfg['minus_rotation'] if t['sign']=='minus' else 0))%n
        Fmax=max(bound,float(np.max(initial[4*n:5*n]/c)));high=Fmax/(p['Kd']+Fmax)
        forced=ids if t['arm'].endswith('opposing') else np.array([],dtype=int)
        uforced=np.full(len(forced),high if t['arm']=='bounded_opposing' else 1.)
        if len(forced):uforced[np.argmax(initial[:4*n].reshape(n,4)[ids,0])]=0.
        structure=dict(capacities=c,conductances=s['conductances'],family=s['family'],targets=ids,forced_sites=forced,forced_u=uforced,upper_signal=Fmax,bounded_high_u=high)
        bounds=np.r_[np.tile(B,n),c*Fmax];size=len(bounds);ref=load(cfg['parent_root'],t['reference']);x=y[:,:4*n].reshape(-1,n,4);rx=ref['state'][:,:4*n].reshape(-1,n,4)
        check(key+':hash',sha(root/'cases'/f'{key}.npz')==records[key]['sha256'])
        check(key+':metadata',all(records[key].get(k)==v for k,v in t.items()))
        check(key+':finite',all(np.isfinite(v).all() for v in d.values()))
        check(key+':grid',np.array_equal(d['times'],np.linspace(190,280,361)))
        check(key+':internal-order',np.all(np.diff(d['internal_times'])>0))
        check(key+':step',np.diff(d['internal_times']).max()<=.25+1e-12)
        gate(key+':initial',float(not all(np.array_equal(initial,v) for v in [d['initial'],y[0],d['internal_state'][0]])),0.)
        gate(key+':structure',float(not all(np.array_equal(v,d[k]) for k,v in structure.items())),0.)
        gate(key+':source',float(not np.array_equal(d['source_initial'],initial)),0.)
        gate(key+':interval',max(abs(d['internal_times'][0]-190),abs(d['internal_times'][-1]-280)),0.)
        gate(key+':reference-times',float(not np.array_equal(d['times'],ref['times'])),0.)
        gate(key+':unchanged-initial-ligand-budgets',np.max(abs(y[0,4*n:]-initial[4*n:])),0.)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            gate(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/bounds)),float(np.max(z[:,:size]/bounds-1))),L['physical_box'])
            Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1];origin=cfg['parent_families']*cfg['initial_ligand_concentration']
            gate(key+':budget-'+label,np.max(abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),L['budget'])
        F=y[:,4*n:5*n]/c;u=F/(p['Kd']+F);u[:,forced]=uforced
        gate(key+':occupancy',np.max(abs(u-d['input_occupancy'])),0.)
        gate(key+':occupancy-box',max(0.,float(-u.min()),float(u.max()-1)),0.)
        # The only initial RHS difference is the targeted ERK activation term.
        changes=np.zeros(5*n+2);ix=initial[:4*n].reshape(n,4);F0=initial[4*n:5*n]/c
        for site,uu in zip(forced,uforced):
            R,E=ix[site,2:];changes[4*site+3]=p['va']*R*(uu-F0[site]/(p['Kd']+F0[site]))*(1-E)/(p['Ka']+1-E)
        mask=np.ones(len(changes),bool);mask[4*forced+3]=False
        gate(key+':initial-intervention-locality',np.max(abs(changes[mask])),0.)
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:size]
            gate(key+':path',np.max(abs(y[:,:size]-other)/bounds),L['normalized_path'])
            eligible=(y[:,:size]>L['log_floor']*bounds)&(other>L['log_floor']*bounds)
            gate(key+':positive-log',np.max(abs(np.log(y[:,:size][eligible])-np.log(other[eligible])),initial=0.),L['positive_log_path'])
        if t['arm'] in ['native','sham']:
            gate(key+':source-replay',np.max(abs(y[:,:size]-ref['state'][:,:size])/bounds),L['source_replay'])
            gate(key+':source-budget-replay',np.max(abs(y[:,-2:]-ref['state'][:,-2:]))/max(1.,float(np.max(abs(ref['state'][:,-2:])))),L['source_replay'])
        if t['arm']=='sham':
            native=cache[f"native-{t['sign']}-{t['variant']}"]
            gate(key+':sham-exact',float(not all(np.array_equal(d[k],native[k]) for k in ['times','state','internal_times','internal_state','input_occupancy'])),0.)
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"]
            gate(key+':rotation',np.max(abs(np.roll(fields(y,c),cfg['minus_rotation'],axis=1)-fields(other['state'],other['capacities']))/np.r_[B,Fmax]),L['rotation'])
        actual=outcomes[(t['arm'],t['sign'],t['variant'])];late=d['times']>=260
        check(key+':input-bound',np.isclose(actual['upper_signal'],Fmax,rtol=1e-14) and np.isclose(actual['bounded_high_u'],high,rtol=1e-14))
        for site,opp in zip(ids,ids[::-1]):
            original,opposite=rx[:,site],rx[:,opp];current=x[:,site]
            marker=(current[:,:2]-(original[:,:2]+opposite[:,:2])/2)/B[:2]*np.sign(opposite[:,:2]-original[:,:2])
            D0=np.sqrt(np.mean(((current-original)/B)**2,1));D1=np.sqrt(np.mean(((current-opposite)/B)**2,1));margin=D0-D1
            markers=bool(np.all(marker[late]>.01));profile=bool(np.all(margin[late]>.01))
            label='qualified_switch' if markers and profile else 'marker_only' if markers else 'profile_only' if profile else 'not_qualified'
            drive=changes[4*site+3]*np.sign(rx[0,opp,0]-rx[0,site,0])
            separation=np.sqrt(np.mean(((original-opposite)/B)**2,1))
            gate(key+f':reference-separation-{site}',max(0.,L['reference_separation']-separation.min()),0.)
            if len(forced):gate(key+f':opposing-drive-{site}',max(0.,L['opposing_drive']-drive),0.)
            expected=dict(site=int(site),opposite_site=int(opp),classification=label,qualified_switch=markers and profile,marker_inversion=markers,opposite_nearer=profile,
                final_marker_margins=marker[-1],late_minimum_marker_margins=marker[late].min(0),final_original_distance=D0[-1],final_opposite_distance=D1[-1],
                final_profile_margin=margin[-1],late_minimum_profile_margin=margin[late].min(),initial_opposing_ERK_drive=drive,
                final_actual_signal=F[-1,site],imposed_occupancy=float(uforced[np.flatnonzero(forced==site)[0]]) if site in forced else None)
            row=next(o for o in actual['cells'] if o['site']==site)
            for name,v in expected.items():check(key+f':cell-{site}-'+name,row[name]==v if v is None or isinstance(v,(str,bool,int)) else np.allclose(row[name],v,rtol=1e-10,atol=2e-14))
            primary=outcomes[(t['arm'],t['sign'],cfg['primary_variant'])]['cells'][int(np.flatnonzero(ids==site)[0])]
            check(key+f':cell-{site}-primary-class',label==primary['classification'])
            classified.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],site=int(site),classification=label))
    check('all-gates',set(gates)=={v['name'] for v in r['checks']})
    for v in r['checks']:
        check(v['name']+':value',np.isclose(gates[v['name']],v['value'],rtol=1e-10,atol=2e-14));check(v['name']+':pass',v['passed']==bool(gates[v['name']]<=v['limit']))
    check('bounded-execution',r['integrations']==4 and r['evaluated_trajectories']==32 and r['reused_trajectories']==28 and r['new_prefix_integrations']==r['root_calls']==r['fits']==r['new_developmental_histories']==0 and not r['withdrawal_performed'])
    check('reported-numerical-status',r['complete'] and r['numerical_checks_passed']==all(v['passed'] for v in r['checks']) and r['failed_checks']==[v for v in r['checks'] if not v['passed']])
    report=dict(passed=all(c['passed'] for c in checks),check_count=len(checks),checks=checks,failed=[c for c in checks if not c['passed']],reconstructed_numerical_checks=len(gates),numerically_qualified=r['numerical_checks_passed'],classifications=classified,additional_integrations=0,auditor_sha256=sha(__file__),result_sha256=sha(root/'result.json'))
    with (root/'independent_audit.json').open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ['checks','classifications']},indent=2));return report

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('root',type=Path);audit(parser.parse_args().root)
