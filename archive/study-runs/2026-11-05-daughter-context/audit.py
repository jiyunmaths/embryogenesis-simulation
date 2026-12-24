"""Read-only reconstruction of the fixed context cohort before assessment."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid

from run import read,write,sha,now,verify,assay


def logerr(a,b):return float(abs(np.log(a/b)).max())


def nearness(x,native,i,j,times,window):
    z=np.log(x[:,:2,i]);home=np.log(native[:,:2,i]);donor=np.log(native[:,:2,j])
    value=np.sqrt(((z-home)**2).sum(1))-np.sqrt(((z-donor)**2).sum(1))
    tail=times>=times[-1]-window-1e-12
    return dict(endpoint=float(value[-1]),late_mean=float(trapezoid(value[tail],times[tail])/window))


def numeric_comparison(paths,limit):
    maximum=max(logerr(a['concentrations'],b['concentrations']) for a,b in combinations(paths,2))
    classes=all(p['metadata']['profiles']==paths[0]['metadata']['profiles'] for p in paths)
    return dict(max_solver_log=maximum,endpoint_profiles_agree=classes,qualified=bool(maximum<limit and classes))


def bounds(fine,refined,error,c):
    bound=max(c['effect_floor'],c['numerical_factor']*max(error,abs(fine-refined)))
    return dict(fine=float(fine),refined=float(refined),numerical_error=float(error),bound=float(bound),
        resolved=bool(fine*refined>0 and min(abs(fine),abs(refined))>bound),
        sign=1 if fine>0 and refined>0 else -1 if fine<0 and refined<0 else 0)


def assess(root):
    root=Path(root)
    if (root/'assessment.json').exists():raise FileExistsError('Preserve previous assessment')
    p=read(root/'protocol.json');verify(p);c=p['config'];data={};outputs={};max_budget=0.;size=0
    snapshots={k:read(v) for k,v in p['snapshots'].items()}
    for job in p['jobs']:
        f=root/'results'/(job['key']+'.npz');r=read(f.with_suffix('.json'))
        assert r['passed'] and r['job']==job and sha(f)==r['sha256']
        outputs[str(f)]=r['sha256'];outputs[str(f.with_suffix('.json'))]=sha(f.with_suffix('.json'));size+=f.stat().st_size
        s=snapshots[f'{job["group"]}_{job["clock"]}'];m=assay.network(s);n=m.n
        with np.load(f,allow_pickle=False) as z:
            import json
            metadata=json.loads(str(z['metadata']));assert metadata==r['metadata'] and metadata['job']==job
            assert metadata['source_snapshot_sha256']==p['pinned_sha256'][metadata['source_snapshot']]
            times=z['times'];y=z['concentrations'];budget=z['budgets'];it=z['internal_times'];internal=z['internal_amount_states']
            np.testing.assert_array_equal(times,np.linspace(0,c['duration'],round(c['duration']/c['interval'])+1))
            assert y.shape==(len(times),3,n) and budget.shape==(len(times),3)
            assert internal.shape==(len(it),3*n+3) and len(it)==metadata['accepted_steps']+1
            assert it[0]==0. and it[-1]==c['duration'] and np.all(np.diff(it)>0)
            original=np.asarray(s['amounts']);initial=original.copy()
            if job['mode']=='exchange':
                i,j=(s['addresses'].index(job['pair'][k]) for k in ('N','G'));v=np.asarray(s['volumes'])
                initial[:2,i]=original[:2,j]/v[j]*v[i];initial[:2,j]=original[:2,i]/v[i]*v[j]
            np.testing.assert_allclose(y[0].ravel()*m.scale,initial.ravel(),rtol=1e-14,atol=0)
            np.testing.assert_allclose(internal[0,:3*n],initial.ravel(),rtol=1e-14,atol=0)
            np.testing.assert_array_equal(initial[2],original[2])
            np.testing.assert_array_equal(metadata['intervention']['intracellular_amount_change'],initial[:2].sum(1)-original[:2].sum(1))
            assert metadata['intervention']['ligand_dose']==0.
            for amounts,b in [(y.reshape(len(y),3*n)*m.scale,budget),(internal[:,:3*n],internal[:,3*n:])]:
                assert np.isfinite(amounts).all() and np.all(amounts>0) and np.isfinite(b).all() and np.all(b>=0)
                prod,bulk,uptake=b.T;before=initial[2].sum()
                residual=abs(amounts[:,2*n:].sum(1)-before-prod+bulk+uptake)
                denominator=np.maximum(1.,np.maximum(before,np.maximum(abs(prod),abs(bulk)+abs(uptake))))
                error=float((residual/denominator).max());assert error<c['limits']['budget'];max_budget=max(max_budget,error)
            profiles={f'{lo:g}/{hi:g}':m.kinetics.classify(y[-1].ravel(),(lo,hi)).tolist() for lo,hi in assay.THRESHOLDS}
            assert profiles==metadata['profiles']
            # Keep sampled arrays in memory; hash the larger accepted-step arrays.
            import hashlib
            internal_hash=hashlib.sha256(internal.tobytes()+it.tobytes()).hexdigest()
            data[job['key']]=dict(times=times.copy(),concentrations=y.copy(),budgets=budget.copy(),metadata=metadata,internal_hash=internal_hash)
    comparisons={};baseline_exact={};paired={};targets=[];canonical='Radau_tighter'
    for group,pairs in p['pairs'].items():
        cases=['native','sham']+[x['key'] for x in pairs]
        for clock in ('fine','refined'):
            for variant in assay.VARIANTS:
                a=data[f'{group}_{clock}__native__{variant}'];b=data[f'{group}_{clock}__sham__{variant}']
                for field in ('times','concentrations','budgets'):np.testing.assert_array_equal(a[field],b[field])
                assert a['internal_hash']==b['internal_hash']
            baseline_exact[f'{group}_{clock}']=True
            for case in cases:
                paths=[data[f'{group}_{clock}__{case}__{v}'] for v in assay.VARIANTS]
                comparisons[f'{group}_{clock}__{case}']=numeric_comparison(paths,c['limits']['solver_log'])
        sref=snapshots[f'{group}_refined'];ordered=sorted(sref['addresses'])
        for case in cases:
            paths=[data[f'{group}_{cl}__{case}__{canonical}'] for cl in ('fine','refined')]
            order=[[snapshots[f'{group}_{cl}']['addresses'].index(a) for a in ordered] for cl in ('fine','refined')]
            y=[x['concentrations'][:,:,ix] for x,ix in zip(paths,order)]
            error=logerr(*y);class_equal=True;transient=[];transient_count=0
            for lo,hi in assay.THRESHOLDS:
                threshold=f'{lo:g}/{hi:g}'
                labels=[assay.network(snapshots[f'{group}_{cl}']).kinetics.classify(x['concentrations'].reshape(len(x['times']),-1),(lo,hi))[:,ix]
                    for cl,x,ix in zip(('fine','refined'),paths,order)]
                class_equal &= np.array_equal(labels[0][-1],labels[1][-1])
                for t,i in zip(*np.where(labels[0]!=labels[1])):
                    transient_count+=1
                    if len(transient)<50:transient.append(dict(time=float(paths[0]['times'][t]),address=ordered[i],threshold=threshold,
                        fine=int(labels[0][t,i]),refined=int(labels[1][t,i])))
            numeric=all(comparisons[f'{group}_{cl}__{case}']['qualified'] for cl in ('fine','refined'))
            paired[f'{group}__{case}']=dict(max_source_clock_log=error,endpoint_profiles_agree=bool(class_equal),
                solver_qualified=numeric,qualified=bool(numeric and class_equal and error<c['limits']['source_clock_log']),
                transient_label_disagreements=transient_count,transient_examples=transient)
        base_qualified=paired[f'{group}__native']['qualified'] and paired[f'{group}__sham']['qualified']
        for pair in pairs:
            qualified=bool(base_qualified and paired[f'{group}__{pair["key"]}']['qualified'])
            paired[f'{group}__{pair["key"]}']['baseline_qualified']=bool(base_qualified)
            paired[f'{group}__{pair["key"]}']['qualified']=qualified
            for recipient,donor in [(pair['N'],pair['G']),(pair['G'],pair['N'])]:
                measurements={};numerical={};categories={};native_stable={}
                for clock in ('fine','refined'):
                    s=snapshots[f'{group}_{clock}'];i,j=(s['addresses'].index(a) for a in (recipient,donor))
                    values={}
                    for variant in assay.VARIANTS:
                        exchange=data[f'{group}_{clock}__{pair["key"]}__{variant}'];native=data[f'{group}_{clock}__native__{variant}']
                        values[variant]=nearness(exchange['concentrations'],native['concentrations'],i,j,native['times'],c['final_window'])
                    measurements[clock]=values[canonical]
                    numerical[clock]={field:max(abs(v[field]-values[canonical][field]) for v in values.values()) for field in ('endpoint','late_mean')}
                    x=data[f'{group}_{clock}__{pair["key"]}__{canonical}'];native=data[f'{group}_{clock}__native__{canonical}']
                    categories[clock]={};native_stable[clock]={};initial=np.asarray(s['amounts']).ravel()/assay.network(s).scale
                    for lo,hi in assay.THRESHOLDS:
                        threshold=f'{lo:g}/{hi:g}';old=assay.network(s).kinetics.classify(initial,(lo,hi))
                        bg=native['metadata']['profiles'][threshold];label=x['metadata']['profiles'][threshold][i]
                        stable=bg[i]==old[i] and bg[j]==old[j] and old[i]*old[j]==-1
                        native_stable[clock][threshold]=bool(stable)
                        categories[clock][threshold]='native_reference_changed' if not stable else 'donor_profile' if label==old[j] else 'recipient_profile' if label==old[i] else 'intermediate'
                effects={field:bounds(measurements['fine'][field],measurements['refined'][field],
                    max(numerical[cl][field] for cl in ('fine','refined')),c) for field in ('endpoint','late_mean')}
                direction=effects['endpoint']['sign'] if all(e['resolved'] for e in effects.values()) and effects['endpoint']['sign']==effects['late_mean']['sign'] else 0
                targets.append(dict(group=group,pair=pair['key'],recipient=recipient,donor=donor,qualified=qualified,
                    nearness=effects,resolved_direction='donor' if direction==1 else 'recipient' if direction==-1 else 'unresolved',
                    endpoint_profiles=categories,native_profiles_stable=native_stable))
    matches=[];by_target={(r['group'],r['recipient']):r for r in targets}
    for child in [r for r in targets if r['group']=='daughters64']:
        parent=by_target['mothers32',child['recipient'][:-1]];assert child['donor'][:-1]==parent['donor']
        effects={}
        for metric in ('endpoint','late_mean'):
            x,y=child['nearness'][metric],parent['nearness'][metric]
            effects[metric]=bounds(x['fine']-y['fine'],x['refined']-y['refined'],x['numerical_error']+y['numerical_error'],c)
        matches.append(dict(child=child['recipient'],parent=parent['recipient'],qualified=child['qualified'] and parent['qualified'],
            daughter_minus_mother_nearness=effects))
    summaries={}
    for group in p['pairs']:
        rows=[r for r in targets if r['group']==group];valid=[r for r in rows if r['qualified']]
        summaries[group]=dict(total_pairs=len(p['pairs'][group]),total_targets=len(rows),qualified_targets=len(valid),
            continuous_directions=dict(Counter(r['resolved_direction'] for r in valid)),
            profiles={f'{lo:g}/{hi:g}':dict(Counter(r['endpoint_profiles']['refined'][f'{lo:g}/{hi:g}'] for r in valid)) for lo,hi in assay.THRESHOLDS})
    exclusions={k:v for k,v in paired.items() if not v['qualified']}
    result=dict(complete=True,audit_integrity_passed=True,all_contexts_qualified=not exclusions,
        qualified_contexts=len(paired)-len(exclusions),total_paired_contexts=len(paired),integrations=len(data),
        independent_histories=[1203],new_histories=0,summary=summaries,targets=targets,
        matched_generation_comparisons=matches,solver_comparisons=comparisons,paired_comparisons=paired,excluded_contexts=exclusions,
        native_sham_exact=baseline_exact,max_budget=max_budget,output_bytes=size,output_sha256=outputs,
        protocol_sha256=sha(root/'protocol.json'),pinned_sha256=p['pinned_sha256'],completed_utc=now(),
        full_moving_trajectory_exclusion_retained=True,source_whole_trajectory_cellwise_qualified=False,
        biological_identity_established=False,ligand_independent_autonomy_established=False,next_history_queued=False,
        audit_script_sha256=sha(__file__))
    verify(p);write(root/'assessment.json',result)
    return result
