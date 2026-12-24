"""Independent full-equation reconstruction of saved candidate roots and spectra."""
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment
from run import read,write,sha,verify,now
from embryo.regulatory_context import VARIANTS,concentration_equations
from embryo.regulatory_response import network,THRESHOLDS


def assess(root):
    root=Path(root);p=read(root/'protocol.json');verify(p);c=p['config'];reports={};arrays={};hashes={};total=accepted=0
    max_rel=0.;max_eig_error=0.;max_reconstruction=0.
    for job in p['jobs']:
        file=root/'results'/(job['key']+'.npz');report=read(file.with_suffix('.json'))
        assert report['job']==job and sha(file)==report['sha256']
        for f in (file,file.with_suffix('.json')):hashes[str(f)]=sha(f)
        with np.load(file,allow_pickle=False) as z:a={k:z[k].copy() for k in z.files}
        s=read(p['snapshots'][job['key']]);m=network(s);size=3*m.n;rhs,jac,_=concentration_equations(s)
        for key,record in report['reports'].items():
            info=record if key=='intermediate' else record['root'];state=a['intermediate' if key=='intermediate' else key+'__root']
            assert state.shape==(size,) and np.isfinite(state).all() and np.all(state>0)
            f=rhs(0.,np.r_[state,np.zeros(3)])[:size];relative=float(np.max(abs(f)/np.maximum(state,c['relative_floor'])))
            J=jac(0.,np.r_[state,np.zeros(3)])[:size,:size];eig=np.linalg.eigvals(J);abscissa=float(eig.real.max())
            saved=a['intermediate_eigenvalues' if key=='intermediate' else key+'__eigenvalues']
            ix,jx=linear_sum_assignment(abs(eig[:,None]-saved[None,:]));assert abs(eig[ix]-saved[jx]).max()<c['eigenvalue_limit']
            discrepancy=abs(abscissa-info['leading_real']);max_eig_error=max(max_eig_error,discrepancy)
            assert discrepancy<c['eigenvalue_limit'] and int(np.sum(eig.real>c['stability_margin']))==info['unstable_modes']
            if info['accepted']:
                assert relative<c['steady_relative'] and abs(f).max()<c['steady_absolute']
                max_rel=max(max_rel,relative);accepted+=1
            assert info['steady']==bool(relative<c['steady_relative'] and abs(f).max()<c['steady_absolute'])
            observed={f'{lo:g}/{hi:g}':m.kinetics.classify(state,(lo,hi)).tolist() for lo,hi in THRESHOLDS};assert observed==info['profiles']
            total+=1
            if key=='intermediate':
                assert info['intermediate_profile_confirmed']==all(np.all(np.asarray(v)==0) for v in observed.values());continue
            endpoint=a[key+'__endpoint'];source=p['trajectories'][job['key']+'__'+key]
            with np.load(source,allow_pickle=False) as z:
                trajectory=z['concentrations'].copy();times=z['times'].copy()
            np.testing.assert_array_equal(endpoint,trajectory[-1].ravel())
            ef=rhs(0.,np.r_[endpoint,np.zeros(3)])[:size];erel=float(np.max(abs(ef)/np.maximum(endpoint,c['relative_floor'])))
            np.testing.assert_allclose(erel,record['endpoint']['relative_rhs'],rtol=1e-7,atol=1e-10)
            assert record['endpoint']['steady']==bool(erel<c['steady_relative'] and abs(ef).max()<c['steady_absolute'])
            np.testing.assert_allclose(abs(np.log(endpoint/state)).max(),record['distance_to_root'],rtol=1e-12)
            passage=record['local_passage']
            if passage is not None:
                reference=a['intermediate'];y=trajectory.reshape(len(times),size);dist=abs(np.log(y/reference)).max(1)
                ks=np.flatnonzero(times>=c['withdrawal_time']);k=ks[np.argmin(dist[ks])]
                np.testing.assert_allclose([times[k],dist[k]],[passage['closest_time'],passage['closest_log_distance']],rtol=1e-12)
                if 'relative_prediction_error' in passage:
                    mask=(times>=times[k]) & (times<=times[k]+c['linear_window']+1e-12)
                    J0=jac(0.,np.r_[reference,np.zeros(3)])[:size,:size];Jrel=J0*reference[None,:]/reference[:,None]
                    delta=(y[k]-reference)/reference;actual=(y[mask]-reference)/reference
                    # Independent direct matrix exponentials at each time, rather
                    # than repeatedly multiplying one saved-step propagator.
                    prediction=np.array([expm(Jrel*dt)@delta for dt in times[mask]-times[k]])
                    error=float(np.linalg.norm(prediction-actual,axis=1).max()/max(float(np.linalg.norm(actual,axis=1).max()),c['linear_amplitude_floor']))
                    max_reconstruction=max(max_reconstruction,abs(error-passage['relative_prediction_error']))
                    np.testing.assert_allclose(error,passage['relative_prediction_error'],rtol=1e-7,atol=1e-9)
                    eligible=bool(dist[mask].max()<c['linear_neighborhood'])
                    assert passage['eligible']==eligible and passage['consistent']==bool(eligible and error<c['linear_error_limit'])
                    assert passage['departing']==bool(passage['consistent'] and np.linalg.norm(actual[-1])>np.linalg.norm(actual[0]) and np.linalg.norm(prediction[-1])>np.linalg.norm(actual[0]))
        reports[job['key']]=report['reports'];arrays[job['key']]=a
    assert not list((root/'results').glob('*.failure.json'))
    comparisons=[];summary={};references=[]
    for group in ('mothers32','daughters64'):
        refs=[reports[group+'_'+clock]['intermediate'] for clock in ('fine','refined')]
        delta=float(abs(np.log(arrays[group+'_fine']['intermediate']/arrays[group+'_refined']['intermediate'])).max())
        reference_qualified=bool(all(r['accepted'] and r['intermediate_profile_confirmed'] for r in refs) and delta<c['source_clock_root_log_limit'] and refs[0]['local_spectrum']==refs[1]['local_spectrum'])
        references.append(dict(group=group,qualified=reference_qualified,source_clock_log=delta,
            fine_leading_real=refs[0]['leading_real'],refined_leading_real=refs[1]['leading_real'],
            fine_unstable_modes=refs[0]['unstable_modes'],refined_unstable_modes=refs[1]['unstable_modes']))
        for case in ('native','high','low'):
            records=[reports[group+'_'+clock][case+'__'+v] for clock in ('fine','refined') for v in VARIANTS]
            all_accepted=all(r['root']['accepted'] for r in records);solver=0.;labels=True;stability=True
            for clock in ('fine','refined'):
                rr=reports[group+'_'+clock];aa=arrays[group+'_'+clock]
                for x,y in combinations(VARIANTS,2):
                    solver=max(solver,float(abs(np.log(aa[case+'__'+x+'__root']/aa[case+'__'+y+'__root'])).max()))
                    labels &= rr[case+'__'+x]['root']['profiles']==rr[case+'__'+y]['root']['profiles']
                    stability &= rr[case+'__'+x]['root']['local_spectrum']==rr[case+'__'+y]['root']['local_spectrum']
            fine=arrays[group+'_fine'][case+'__Radau_tighter__root'];refined=arrays[group+'_refined'][case+'__Radau_tighter__root']
            clock_error=float(abs(np.log(fine/refined)).max());fr=reports[group+'_fine'][case+'__Radau_tighter'];re=reports[group+'_refined'][case+'__Radau_tighter']
            labels &= fr['root']['profiles']==re['root']['profiles'];stability &= fr['root']['local_spectrum']==re['root']['local_spectrum']
            qualified=bool(all_accepted and solver<c['solver_root_log_limit'] and clock_error<c['source_clock_root_log_limit'] and labels and stability)
            comparisons.append(dict(group=group,case=case,qualified=qualified,all_searches_accepted=all_accepted,
                solver_root_log=solver,source_clock_root_log=clock_error,profile_labels_agree=labels,stability_agrees=stability))
            canonical=re['root'];count={k:{str(sign):int(np.sum(np.asarray(v)==sign)) for sign in (-1,0,1)} for k,v in canonical['profiles'].items()}
            passage=[r['local_passage'] for r in records if r['local_passage'] is not None]
            summary[group+'_'+case]=dict(root_selection_qualified=qualified,accepted_searches=sum(r['root']['accepted'] for r in records),searches=len(records),
                endpoint_steady_count=sum(r['endpoint']['steady'] for r in records),endpoint_relative_rhs_range=[min(r['endpoint']['relative_rhs'] for r in records),max(r['endpoint']['relative_rhs'] for r in records)],
                endpoint_root_log_distance_range=[min(r['distance_to_root'] for r in records),max(r['distance_to_root'] for r in records)],
                refined_candidate_stability=canonical['local_spectrum'] if canonical['accepted'] else 'unaccepted_candidate',
                refined_candidate_leading_real=canonical['leading_real'],refined_candidate_profiles=count,
                eligible_linear_windows=sum(r['eligible'] for r in passage),consistent_linear_windows=sum(r['consistent'] for r in passage),
                departing_linear_windows=sum(r.get('departing',False) for r in passage),
                linear_checks=len(passage),closest_log_distance_range=[min(r['closest_log_distance'] for r in passage),max(r['closest_log_distance'] for r in passage)] if passage else None)
    a=dict(complete=True,audit_integrity_passed=True,accepted_roots=accepted,total_roots=total,comparisons=comparisons,intermediate_references=references,
        summary=summary,max_accepted_root_relative_rhs=max_rel,max_independent_eigenvalue_error=max_eig_error,max_linear_reconstruction_error=max_reconstruction,
        independent_histories=[1203],new_histories=0,new_time_integrations=0,protocol_sha256=sha(root/'protocol.json'),pinned_sha256=p['pinned_sha256'],
        output_sha256=hashes,audit_script_sha256=sha(__file__),completed_utc=now(),original_moving_trajectory_exclusion_retained=True,
        root_candidates_are_basin_proof=False,next_history_queued=False)
    verify(p);write(root/'assessment.json',a);return a


if __name__=='__main__':
    import sys
    a=assess(sys.argv[1]);print({k:a[k] for k in ('accepted_roots','total_roots','intermediate_references','summary')})
