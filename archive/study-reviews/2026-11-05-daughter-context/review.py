"""Read-only primary-outcome check and explicitly post hoc input diagnostics."""
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-context-h1203')


def read(path):return json.loads(Path(path).read_text())


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    if (HERE/'review.json').exists():raise FileExistsError('Preserve completed review')
    a=read(ROOT/'assessment.json');p=read(ROOT/'protocol.json');status=read(ROOT/'status.json')
    assert status['state']=='complete_reviewed' and status['passed'] and status['completed_integrations']==520
    assert a['audit_integrity_passed'] and a['all_contexts_qualified'] and a['qualified_contexts']==52
    assert sha(ROOT/'protocol.json')==a['protocol_sha256']==read(ROOT/'launch.json')['protocol_sha256']
    assert not list((ROOT/'results').glob('*.failure.json'))
    verified=dict(a['pinned_sha256']);verified.update(a['output_sha256'])
    for path,digest in verified.items():assert sha(path)==digest,path
    snapshots={key:read(path) for key,path in p['snapshots'].items()};diagnostics={};reconstructed=[]
    alpha=snapshots['daughters64_refined']['config']['alpha'];K=snapshots['daughters64_refined']['config']['K']
    roots=np.roots([4.,-3*alpha,0.,alpha])
    folds=sorted((float(K*((alpha/r.real-1)*(1+r.real*r.real)**2)**.25),float(r.real))
        for r in roots if abs(r.imag)<1e-10 and 0<r.real<alpha)
    assert len(folds)==2
    for group in ('mothers32','daughters64'):
        input_ranges=[];normalized=[];native_gaps=[];initial_input_differences=[]
        for clock in ('fine','refined'):
            s=snapshots[f'{group}_{clock}'];n=len(s['addresses']);E=np.asarray(s['volumes'])*s['config']['eta']
            nstar=brentq(lambda x:alpha/(1+(x*x/(K*K*(1+x*x)))**2)-x,1e-12,alpha)
            gstar=nstar/(1+nstar*nstar);scale=alpha/(1+(2*K)**-4)
            with np.load(ROOT/'results'/f'{group}_{clock}__native__Radau_tighter.npz') as z:
                native=z['concentrations'];times=z['times']
            for pair in p['pairs'][group]:
                with np.load(ROOT/'results'/f'{group}_{clock}__{pair["key"]}__Radau_tighter.npz') as z:
                    x=z['concentrations'];internal=z['internal_amount_states']
                ij=[s['addresses'].index(pair[k]) for k in ('N','G')]
                if clock=='refined':initial_input_differences.append(float(abs(np.log(native[0,2,ij[0]]/native[0,2,ij[1]]))))
                for i,j in (ij,ij[::-1]):
                    address=s['addresses'][i];donor=s['addresses'][j]
                    z=np.log(x[:,:2,i]);home=np.log(native[:,:2,i]);away=np.log(native[:,:2,j])
                    scores=np.sqrt(((z-home)**2).sum(1))-np.sqrt(((z-away)**2).sum(1))
                    tail=times>=times[-1]-p['config']['final_window']-1e-12
                    measured=dict(endpoint=float(scores[-1]),late_mean=float(trapezoid(scores[tail],times[tail])/p['config']['final_window']))
                    saved=next(r for r in a['targets'] if r['group']==group and r['recipient']==address)
                    assert saved['qualified'] and saved['donor']==donor and saved['resolved_direction']=='donor'
                    for metric,value in measured.items():
                        assert abs(value-saved['nearness'][metric][clock])<1e-11
                        assert saved['nearness'][metric]['resolved'] and saved['nearness'][metric]['sign']==1
                    for lo,hi in ((.15,.85),(.2,.8),(.25,.75)):
                        classify=lambda state:np.where((state[0]>hi*scale)&(state[1]<gstar),1,
                            np.where((state[0]<lo*scale)&(state[1]>gstar),-1,0))
                        assert int(classify(x[-1,:,i]))==int(classify(native[-1,:,j]))
                        assert saved['endpoint_profiles'][clock][f'{lo:g}/{hi:g}']=='donor_profile'
                    F=np.r_[x[:,2,i],internal[:,2*n+i]/E[i]]
                    input_ranges.append([float(F.min()),float(F.max())])
                    gap=float(np.linalg.norm(np.log(native[-1,:2,i]/native[-1,:2,j])))
                    normalized.append(float(scores[-1]/gap));native_gaps.append(gap)
                    reconstructed.append(dict(group=group,clock=clock,recipient=address,donor=donor,nearness=measured))
        low=min(r[0] for r in input_ranges);high=max(r[1] for r in input_ranges)
        diagnostics[group]=dict(challenged_input_min=low,challenged_input_max=high,
            all_checked_input_values_inside_local_coexistence_interval=bool(folds[0][0]<low and high<folds[1][0]),
            initial_refined_opposite_profile_input_log_difference_median=float(np.median(initial_input_differences)),
            initial_refined_opposite_profile_input_log_difference_max=max(initial_input_differences),
            endpoint_native_NG_gap_min=min(native_gaps),endpoint_native_NG_gap_max=max(native_gaps),
            normalized_nearness_min=min(normalized),normalized_nearness_max=max(normalized))
    # Validate the three stationary N values and their 2x2 intracellular stability
    # at a representative fixed input. This is not coupled-network stability.
    input_value=(folds[0][0]+folds[1][0])/2
    candidates=np.roots([1.,-alpha,2.,-2*alpha,1+(input_value/K)**4,-alpha])
    stationary=[];tg=snapshots['daughters64_refined']['config']['tau_g']
    for root in sorted(float(r.real) for r in candidates if abs(r.imag)<1e-8 and 0<r.real<alpha):
        G=input_value/(1+root*root);z=input_value*G/K**2
        slope=-2*alpha*z/(1+z*z)**2/K**2
        j=np.array([[-1.,slope*input_value],[-2*input_value*root/(1+root*root)**2/tg,-1/tg]])
        stationary.append(dict(N=root,G=G,max_growth=float(np.linalg.eigvals(j).real.max())))
    assert len(stationary)==3 and [r['max_growth']<0 for r in stationary]==[True,False,True]
    result=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),primary_outcomes_verified=True,
        numerical_contexts_qualified=52,numerical_contexts_total=52,integrations=520,
        independent_histories=[1203],new_histories=0,verified_files=len(verified),
        verified_bytes=sum(Path(path).stat().st_size for path in verified),pinned_sha256=verified,
        assessment_sha256=sha(ROOT/'assessment.json'),protocol_sha256=sha(ROOT/'protocol.json'),
        reconstructed_target_clock_readouts=len(reconstructed),primary_summary=a['summary'],
        post_hoc_diagnostic_only=True,input_diagnostics=diagnostics,
        local_fixed_input_bifurcation=dict(alpha=alpha,K=K,fold_equation='4*N^3-3*alpha*N^2+alpha=0',
            lower_input=folds[0][0],upper_input=folds[1][0],folds=[dict(input=S,N=N) for S,N in folds],
            representative_input=input_value,representative_stationary_states=stationary,
            coupled_network_stability_established=False),
        original_moving_trajectory_exclusion_retained=True,biological_identity_established=False,
        new_integrations_launched_by_review=False,production_outputs_modified=False,script_sha256=sha(__file__))
    (HERE/'review.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(dict(verified=True,files=len(verified),target_clock_readouts=len(reconstructed),folds=folds,diagnostics=diagnostics),flush=True)


if __name__=='__main__':main()
