"""Read-only outcome reconstruction, independent of the production audit."""
from pathlib import Path
import hashlib
import json
from datetime import datetime,timezone
from itertools import combinations
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import trapezoid

HERE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-sustained-cue-h1203')


def read(f):return json.loads(Path(f).read_text())
def sha(f):
    with Path(f).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def main():
    p=read(ROOT/'protocol.json');a=read(ROOT/'assessment.json');status=read(ROOT/'status.json');c=p['config']
    assert status['state']=='complete_reviewed' and a['complete'] and a['all_contexts_qualified']
    assert sha(ROOT/'protocol.json')==a['protocol_sha256'] and sha(p['config']['source_review'])==p['pinned_sha256'][str(Path(p['config']['source_review']).resolve())]
    verified={**p['pinned_sha256'],**a['output_sha256']}
    for f,h in verified.items():assert sha(f)==h,f
    assert sha(Path(__file__).parents[2]/'study-runs/2026-11-05-sustained-cue/audit.py')==a['audit_script_sha256']
    rows={}
    for j in p['jobs']:
        with np.load(ROOT/'results'/(j['key']+'.npz'),allow_pickle=False) as z:rows[j['key']]={k:z[k].copy() for k in ('times','concentrations','budgets','internal_times','internal_amount_states')}
    def get(group,clock,case,v):return rows[f'{group}_{clock}__{case}__{v}']
    summaries={};waveforms={};reconstructed=[];target_lookup={(t['group'],t['case'],t['address']):t for t in a['targets']}
    thresholds=((.15,.85),(.2,.8),(.25,.75));variants=('Radau_original','BDF_original','Radau_tighter','BDF_tighter','concentration_Radau_tighter')
    for group in ('mothers32','daughters64'):
        s=read(p['snapshots'][group+'_refined']);alpha=s['config']['alpha'];K=s['config']['K'];n=len(s['addresses'])
        xm=alpha/(1+(2*K)**-4);u=brentq(lambda x:alpha/(1+(x*x/(K*K*(1+x*x)))**2)-x,1e-12,alpha);gstar=u/(1+u*u)
        roots=np.roots([4.,-3*alpha,0.,alpha]);fold=sorted(K*((alpha/r.real-1)*(1+r.real*r.real)**2)**.25 for r in roots if abs(r.imag)<1e-10 and 0<r.real<alpha)
        def labels(y,threshold):
            N,G=y[:,0],y[:,1];lo,hi=threshold
            return np.where((N>hi*xm)&(G<gstar),1,np.where((N<lo*xm)&(G>gstar),-1,0))
        baseline=labels(get(group,'refined','native','Radau_tighter')['concentrations'],(.2,.8))[0]
        for case in ('high','low'):
            sign=-1 if case=='high' else 1;indices=np.flatnonzero(baseline==-sign);canonical=get(group,'refined',case,'Radau_tighter');t=canonical['times'];end_cue=np.flatnonzero(t==12.)[0]
            late=t>=23.-1e-12;exposure=(t>=1.) & (t<=12.);records=[]
            for i in indices:
                all_switch=[];all_keep=[];all_back=[];uninterrupted=[];intermediate=[];Fmin=float('inf');Fmax=0.;scores={};uncertainties={}
                for clock in ('fine','refined'):
                    snap=read(p['snapshots'][group+'_'+clock]);E=snap['config']['eta']*np.asarray(snap['volumes']);pervariant=[]
                    for v in variants:
                        row=get(group,clock,case,v);base=get(group,clock,'native',v)
                        L=np.array([labels(row['concentrations'],th) for th in thresholds])
                        all_switch.append(bool(np.all(L[:,end_cue,i]==sign)))
                        all_keep.append(bool(np.all(L[:,late,i]==sign)));all_back.append(bool(np.all(L[:,late,i]==-sign)))
                        uninterrupted.append(bool(np.all(L[:,t>=12.,i]==sign)))
                        intermediate.append(bool(np.any(np.all(L[:,t>=12.,i]==0,axis=0))))
                        mask=(row['internal_times']>=1.) & (row['internal_times']<=12.)
                        F=np.r_[row['concentrations'][exposure,2,i],row['internal_amount_states'][mask,2*n+i]/E[i]]
                        Fmin=min(Fmin,float(F.min()));Fmax=max(Fmax,float(F.max()))
                        log=np.log(row['concentrations'][:,:2,i])-np.log(base['concentrations'][:,:2,i]);z=sign*(log[:,0]-log[:,1])/np.sqrt(2.)
                        pervariant.append([z[end_cue],z[-1],trapezoid(z[late],t[late])])
                    scores[clock]=np.array(pervariant[2]);uncertainties[clock]=np.max([abs(np.array(x)-np.array(y)) for x,y in combinations(pervariant,2)],axis=0)
                bound=np.maximum(.01,5*np.maximum(abs(scores['fine']-scores['refined']),np.maximum(uncertainties['fine'],uncertainties['refined'])))
                resolved=np.minimum(scores['fine'],scores['refined'])>bound;delivered=(Fmax<fold[0]-.1 if case=='low' else Fmin>fold[1]+.1)
                outcome=('persistent_switch' if all(all_keep) and resolved[1] and resolved[2] else 'return_to_native_profile' if all(all_back) else 'mixed_or_intermediate') if all(all_switch) else 'no_resolved_cue_endpoint_switch'
                recorded=target_lookup[group,case,s['addresses'][i]]
                assert delivered==recorded['delivered'] and outcome==recorded['outcome']
                assert (all(all_switch) and resolved[0])==recorded['switched_at_withdrawal']
                for k,name in enumerate(('cue','endpoint','late_mean')):
                    np.testing.assert_allclose([scores['fine'][k],scores['refined'][k],bound[k]],
                        [recorded['directional_response'][name][f] for f in ('fine','refined','bound')],rtol=1e-10,atol=1e-12)
                records.append(dict(address=s['addresses'][i],outcome=outcome,field_range=[Fmin,Fmax],delivered=bool(delivered),
                    post_hoc_uninterrupted_switched_profile=all(uninterrupted),post_hoc_all_variants_pass_intermediate=all(intermediate)))
            F=canonical['concentrations'][:,2];R=canonical['budgets'][:,3];C=c['reservoir_capacity_ratio']*s['config']['eta']*np.sum(s['volumes'])
            endpoint_labels={str(th):{str(sign):int(np.sum(labels(canonical['concentrations'],th)[-1,indices]==sign)) for sign in (-1,0,1)} for th in thresholds}
            summary=dict(targets=len(indices),delivered=sum(r['delivered'] for r in records),switched_at_withdrawal=len(records),
                outcomes={k:sum(r['outcome']==k for r in records) for k in sorted(set(r['outcome'] for r in records))},
                actual_exposure_range=[min(r['field_range'][0] for r in records),max(r['field_range'][1] for r in records)],
                reservoir_concentration_initial=float(R[0]/C),reservoir_concentration_at_withdrawal=float(R[end_cue]/C),
                signed_transfer_at_withdrawal=float(canonical['budgets'][end_cue,4]),endpoint_labels_by_threshold=endpoint_labels,
                post_hoc_uninterrupted_switched_profile=sum(r['post_hoc_uninterrupted_switched_profile'] for r in records),
                post_hoc_all_variants_pass_intermediate=sum(r['post_hoc_all_variants_pass_intermediate'] for r in records),
                final_ng_max_log_change_over_last_unit=float(abs(np.log(canonical['concentrations'][-1,:2]/canonical['concentrations'][np.flatnonzero(late)[0],:2])).max()))
            for k in ('targets','delivered','switched_at_withdrawal','outcomes'):assert summary[k]==a['summary'][group+'_'+case][k]
            summaries[group+'_'+case]=summary;reconstructed.extend(records);waveforms[group,case]=(canonical,baseline,indices)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(11,7),sharex=True)
    for row,group in enumerate(('mothers32','daughters64')):
        for col,case in enumerate(('high','low')):
            ax=axes[row,col];d,baseline,indices=waveforms[group,case];t=d['times'];F=d['concentrations'][:,2];N=d['concentrations'][:,0]
            ax.axvspan(0,12,color='#d9e7ee',alpha=.5);ax.axvline(12,color='.3',lw=1,ls='--')
            for i in indices:ax.plot(t,N[:,i],lw=.7,alpha=.55,color='#237b6b')
            ax.set_title(f'{group}: {case} cue, {len(indices)} targets');ax.set_ylabel('N concentration');ax.set_ylim(0,10.5)
            if row==1:ax.set_xlabel('Elapsed model time (withdrawal at 12)')
            other=ax.twinx();other.plot(t,F.min(1),color='#b55a28',lw=1,ls=':');other.plot(t,F.max(1),color='#b55a28',lw=1,ls=':');other.set_ylabel('Ligand range',color='#b55a28');other.set_ylim(0,11)
    fig.suptitle('Strong cues switch profiles; tissue reorganizes after withdrawal\nFrozen endpoints from one developmental history (1203)',fontsize=12)
    fig.tight_layout();fig.savefig(HERE/'cue-withdrawal.png',dpi=180);fig.savefig(HERE/'cue-withdrawal.svg');plt.close(fig)
    out=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),complete=True,primary_outcomes_verified=True,
        independent_histories=[1203],new_histories=0,reconstructed_targets=len(reconstructed),summary=summaries,
        verified_files=len(verified),assessment_sha256=sha(ROOT/'assessment.json'),protocol_sha256=sha(ROOT/'protocol.json'),
        script_sha256=sha(__file__),production_outputs_modified=False,original_moving_trajectory_exclusion_retained=True,
        figures={str(HERE/f):sha(HERE/f) for f in ('cue-withdrawal.png','cue-withdrawal.svg')})
    (HERE/'review.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(summaries,indent=2))


if __name__=='__main__':main()
