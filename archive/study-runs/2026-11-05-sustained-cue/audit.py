"""Separate reconstruction of budgets, delivery, switching and uncertainty."""
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
from run import read,write,sha,now,verify
from embryo.regulatory_cue import VARIANTS,folds
from embryo.regulatory_response import network,THRESHOLDS


def assess(root):
    root=Path(root);p=read(root/'protocol.json');verify(p);c=p['config'];data={};hashes={};max_budget=0.
    expected=np.linspace(0,c['cue_duration']+c['recovery_duration'],round((c['cue_duration']+c['recovery_duration'])/c['interval'])+1)
    for j in p['jobs']:
        file=root/'results'/(j['key']+'.npz');report=read(file.with_suffix('.json'))
        assert report['job']==j and report['passed'] and sha(file)==report['sha256']
        for f in (file,file.with_suffix('.json')):hashes[str(f)]=sha(f)
        s=read(p['snapshots'][f'{j["group"]}_{j["clock"]}']);m=network(s);n=m.n;size=3*n
        with np.load(file,allow_pickle=False) as z:d={k:z[k].copy() for k in z.files}
        meta=json.loads(str(d.pop('metadata')));assert meta==report['metadata'] and meta['job']==j
        assert meta['source_snapshot_sha256']==p['pinned_sha256'][meta['source_snapshot']]
        np.testing.assert_array_equal(d['times'],expected)
        assert d['concentrations'].shape==(len(expected),3,n) and d['budgets'].shape==(len(expected),5)
        assert d['internal_amount_states'].shape==(len(d['internal_times']),size+5)
        a=np.asarray(s['amounts']);q0=a[2].sum();C=c['reservoir_capacity_ratio']*m.capacities.sum()
        R0=C*c['reservoir_concentrations'].get(j['case'],c['reservoir_concentrations']['sham'])
        np.testing.assert_allclose(d['concentrations'][0],a/np.array([m.volumes,m.volumes,m.capacities]),rtol=1e-15,atol=0.)
        np.testing.assert_array_equal(d['budgets'][0],np.r_[np.zeros(3),R0,0.])
        it=d['internal_times'];ix=np.flatnonzero(it==c['cue_duration']);assert len(ix)==2 and ix[1]==ix[0]+1
        np.testing.assert_array_equal(d['internal_amount_states'][ix[0]],d['internal_amount_states'][ix[1]])
        for states in (np.c_[d['concentrations'].reshape(len(expected),-1)*m.scale,d['budgets']],d['internal_amount_states']):
            assert np.isfinite(states).all() and np.all(states[:,:size]>0) and np.all(states[:,size+3]>0)
            Q=states[:,2*n:size].sum(1);P,B,U,R,T=states[:,size:].T
            for x in (P,B,U):assert np.all(x>=0) and np.min(np.diff(x))>=-1e-10*max(1.,float(x.max()))
            den=np.maximum(1.,np.maximum(q0+R0,np.maximum(abs(P),abs(B)+abs(U))))
            tissue_den=np.maximum(1.,np.maximum(q0,np.maximum(abs(P),np.maximum(abs(T),abs(B)+abs(U)))))
            err=max(float(np.max(abs(Q+R-q0-R0-P+B+U)/den)),
                float(np.max(abs(Q-q0-P+B+U-T)/tissue_den)),float(np.max(abs(R-R0+T)/max(1.,R0))))
            assert err<c['limits']['budget'];max_budget=max(max_budget,err)
        after=expected>=c['cue_duration'];b=d['budgets'][after]
        np.testing.assert_allclose(b[:,3:],np.broadcast_to(b[0,3:],b[:,3:].shape),rtol=1e-12,atol=1e-12)
        d['classes']=np.array([m.kinetics.classify(d['concentrations'].reshape(len(expected),-1),threshold) for threshold in THRESHOLDS])
        d['snapshot']=s;d['metadata']=meta;data[j['key']]=d
    assert len(data)==len(p['jobs']) and not list((root/'results').glob('*.failure.json'))
    def get(g,clock,case,v):return data[f'{g}_{clock}__{case}__{v}']
    contexts=[];targets=[];max_solver=0.;max_clock=0.;native_sham=True
    for group in ('mothers32','daughters64'):
        # Native and disconnected-reservoir sham must agree at every saved/internal step.
        for clock in ('fine','refined'):
            for v in VARIANTS:
                a,b=(get(group,clock,case,v) for case in ('native','sham'))
                for name in ('times','concentrations','budgets','internal_times','internal_amount_states'):
                    assert np.array_equal(a[name],b[name]),(group,clock,v,name)
        for case in ('native','sham','high','low'):
            pair={};solver_error=0.;solver_labels=True;baseline=True
            for clock in ('fine','refined'):
                rows=[get(group,clock,case,v) for v in VARIANTS]
                for a,b in combinations(rows,2):
                    solver_error=max(solver_error,float(abs(np.log(a['concentrations']/b['concentrations'])).max()))
                    for time in (c['cue_duration'],expected[-1]):
                        k=round(time/c['interval']);solver_labels &= bool(np.array_equal(a['classes'][:,k],b['classes'][:,k]))
                for v in VARIANTS:
                    native=get(group,clock,'native',v)['classes']
                    baseline &= bool(np.all(native==native[:,0:1,:]) and np.all(native[:,0,:]==native[0,0,:]) and np.all(native[0,0,:]!=0))
                pair[clock]=get(group,clock,case,'Radau_tighter')
            clock_error=float(abs(np.log(pair['fine']['concentrations']/pair['refined']['concentrations'])).max())
            labels=True
            for time in (c['cue_duration'],expected[-1]):
                k=round(time/c['interval']);labels &= bool(np.array_equal(pair['fine']['classes'][:,k],pair['refined']['classes'][:,k]))
            qualified=bool(solver_error<c['limits']['solver_log'] and clock_error<c['limits']['source_clock_log'] and solver_labels and labels and baseline)
            contexts.append(dict(group=group,case=case,solver_log_error=solver_error,source_clock_log_error=clock_error,
                solver_labels_agree=solver_labels,source_labels_agree=labels,native_stable=baseline,qualified=qualified))
            max_solver=max(max_solver,solver_error);max_clock=max(max_clock,clock_error)
            if case not in ('high','low'):continue
            s=pair['refined']['snapshot'];m=network(s);low,high=folds(s['config']['alpha'],s['config']['K']);sign=1 if case=='low' else -1
            native=get(group,'refined','native','Radau_tighter');initial=native['classes'][0,0]
            indices=np.flatnonzero(initial==-sign);cue_index=round(c['cue_duration']/c['interval'])
            delivery_mask=(expected>=c['delivery_start']) & (expected<=c['cue_duration'])
            late=expected>=expected[-1]-c['final_window']-1e-12
            for i in indices:
                deliveries=[];cue_labels=[];late_labels=[];scores={};solver_score_error={};field_min=float('inf');field_max=0.
                for clock in ('fine','refined'):
                    allrows=[get(group,clock,case,v) for v in VARIANTS]
                    allnatives=[get(group,clock,'native',v) for v in VARIANTS]
                    pervariant=[]
                    for row,base in zip(allrows,allnatives):
                        F=np.r_[row['concentrations'][delivery_mask,2,i],
                            row['internal_amount_states'][(row['internal_times']>=c['delivery_start']) & (row['internal_times']<=c['cue_duration']),2*m.n+i]/network(row['snapshot']).capacities[i]]
                        field_min=min(field_min,float(F.min()));field_max=max(field_max,float(F.max()))
                        deliveries.append(bool(np.max(F)<low-c['fold_margin']) if case=='low' else bool(np.min(F)>high+c['fold_margin']))
                        cue_labels.append(bool(np.all(row['classes'][:,cue_index,i]==sign)))
                        late_labels.append(row['classes'][:,late,i])
                        # Positive means movement toward the instructed N/G direction.
                        d=np.log(row['concentrations'][:,:2,i]/base['concentrations'][:,:2,i]);z=sign*(d[:,0]-d[:,1])/np.sqrt(2.)
                        pervariant.append(dict(cue=float(z[cue_index]),endpoint=float(z[-1]),late_mean=float(trapezoid(z[late],expected[late])/c['final_window'])))
                    scores[clock]=pervariant[2]
                    solver_score_error[clock]={k:max(abs(a[k]-b[k]) for a,b in combinations(pervariant,2)) for k in ('cue','endpoint','late_mean')}
                resolved={}
                for k in ('cue','endpoint','late_mean'):
                    fine=scores['fine'][k];refined=scores['refined'][k]
                    bound=max(c['effect_floor'],c['numerical_factor']*max(abs(fine-refined),solver_score_error['fine'][k],solver_score_error['refined'][k]))
                    resolved[k]=dict(fine=fine,refined=refined,bound=bound,resolved_positive=bool(min(fine,refined)>bound))
                persistent=all(bool(np.all(labels==sign)) for labels in late_labels)
                reverted=all(bool(np.all(labels==-sign)) for labels in late_labels)
                switched=all(cue_labels);delivered=all(deliveries)
                outcome=('persistent_switch' if persistent and resolved['endpoint']['resolved_positive'] and resolved['late_mean']['resolved_positive'] else
                    'return_to_native_profile' if reverted else 'mixed_or_intermediate') if switched else 'no_resolved_cue_endpoint_switch'
                targets.append(dict(group=group,case=case,address=s['addresses'][i],initial_profile=int(initial[i]),instructed_profile=sign,
                    numerical_context_qualified=qualified,delivered=delivered,field_range_during_delivery=[field_min,field_max],switched_at_withdrawal=switched and resolved['cue']['resolved_positive'],
                    late_all_instructed=persistent,late_all_native=reverted,raw_outcome=outcome,
                    outcome=outcome if qualified and delivered else 'excluded_numerics' if not qualified else 'cue_not_delivered',directional_response=resolved))
    summary={}
    for group in ('mothers32','daughters64'):
        for case in ('high','low'):
            rows=[t for t in targets if t['group']==group and t['case']==case]
            summary[group+'_'+case]=dict(targets=len(rows),qualified=sum(t['numerical_context_qualified'] for t in rows),
                delivered=sum(t['delivered'] for t in rows),switched_at_withdrawal=sum(t['switched_at_withdrawal'] and t['numerical_context_qualified'] and t['delivered'] for t in rows),
                outcomes={k:sum(t['outcome']==k for t in rows) for k in sorted(set(t['outcome'] for t in rows))})
    assessment=dict(complete=True,audit_integrity_passed=True,qualified_contexts=sum(x['qualified'] for x in contexts),total_contexts=len(contexts),
        all_contexts_qualified=all(x['qualified'] for x in contexts),integrations=len(data),contexts=contexts,summary=summary,targets=targets,
        max_solver_log=max_solver,max_source_clock_log=max_clock,max_budget=max_budget,native_sham_exact=native_sham,
        independent_histories=[1203],new_histories=0,full_moving_trajectory_exclusion_retained=True,biological_identity_established=False,
        scope='Finite uniform instructive cue and withdrawal on frozen 32/64 endpoints; one reused history',
        protocol_sha256=sha(root/'protocol.json'),pinned_sha256=p['pinned_sha256'],output_sha256=hashes,audit_script_sha256=sha(__file__),completed_utc=now(),next_history_queued=False)
    verify(p);write(root/'assessment.json',assessment);return assessment


if __name__=='__main__':
    import sys
    a=assess(sys.argv[1]);print(json.dumps({k:a[k] for k in ('qualified_contexts','total_contexts','summary','max_solver_log','max_source_clock_log','max_budget')},indent=2))
