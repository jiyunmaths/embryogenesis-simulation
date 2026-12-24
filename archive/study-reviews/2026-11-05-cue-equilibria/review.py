"""Read-only report and local-passage plots from hash-verified scientific data."""
from pathlib import Path
import hashlib
import json
from datetime import datetime,timezone
import sys
import numpy as np
from scipy.linalg import expm
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
from embryo.regulatory_equilibria import FrozenEquilibria

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-cue-equilibria-h1203')


def read(f):return json.loads(Path(f).read_text())
def sha(f):
    with Path(f).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def main():
    p=read(ROOT/'protocol.json');a=read(ROOT/'assessment.json');status=read(ROOT/'status.json')
    assert status['state']=='complete_reviewed' and a['audit_integrity_passed'] and a['accepted_roots']==a['total_roots']==64
    assert sha(ROOT/'protocol.json')==a['protocol_sha256']
    for f,h in {**p['pinned_sha256'],**a['output_sha256']}.items():assert sha(f)==h,f
    assert sha(REPO/'archive/study-runs/2026-11-05-cue-equilibria/audit.py')==a['audit_script_sha256']
    c=p['config'];details={};plotdata={};maxroot=0.;roots=0
    for job in p['jobs']:
        report=read(ROOT/'results'/(job['key']+'.json'));s=read(p['snapshots'][job['key']]);m=FrozenEquilibria(s)
        with np.load(ROOT/'results'/(job['key']+'.npz'),allow_pickle=False) as z:arr={k:z[k].copy() for k in z.files}
        intermediate=arr['intermediate'];idg,eig,J=m.diagnostics(intermediate,c)
        assert idg['steady'] and idg['local_spectrum']=='unstable' and idg['unstable_modes']==m.n-1
        maxroot=max(maxroot,idg['relative_rhs']);roots+=1
        native=arr['native__Radau_tighter__root'];nlabels=m.model.kinetics.classify(native)
        context={}
        for case in ('native','high','low'):
            key=case+'__Radau_tighter';candidate=arr[key+'__root'];endpoint=arr[key+'__endpoint']
            dg,e,_=m.diagnostics(candidate,c);ed,_,_=m.diagnostics(endpoint,c)
            assert dg['steady'] and not ed['steady']
            context[case]=dict(candidate_leading_real=dg['leading_real'],candidate_stability=dg['local_spectrum'],
                endpoint_relative_rhs=ed['relative_rhs'],endpoint_max_log_distance=float(abs(np.log(endpoint/candidate)).max()),
                post_hoc_candidate_profile_changes_vs_native=int(np.sum(m.model.kinetics.classify(candidate)!=nlabels)))
            roots+=1;maxroot=max(maxroot,dg['relative_rhs'])
            if job['clock']=='refined' and case!='native':
                passage=report['reports'][key]['local_passage'];assert passage['consistent']
                source=p['trajectories'][job['key']+'__'+key]
                with np.load(source,allow_pickle=False) as z:times=z['times'].copy();y=z['concentrations'].copy().reshape(len(times),-1)
                k=np.flatnonzero(times==passage['closest_time'])[0];mask=(times>=times[k]) & (times<=times[k]+c['linear_window']+1e-12)
                dt=times[mask]-times[k];delta=(y[k]-intermediate)/intermediate;Jr=J*intermediate[None,:]/intermediate[:,None]
                prediction=np.array([expm(Jr*t)@delta for t in dt]);observed=(y[mask]-intermediate)/intermediate
                plotdata[job['group'],case]=(dt,np.linalg.norm(observed,axis=1),np.linalg.norm(prediction,axis=1),passage,idg)
        details[job['key']]=context
    assert roots==16 # four canonical endpoint/reference states per graph
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(10,7),sharex=True)
    for row,group in enumerate(('mothers32','daughters64')):
        for col,case in enumerate(('high','low')):
            dt,actual,predicted,d,ref=plotdata[group,case];ax=axes[row,col]
            ax.plot(dt,actual,color='#237b6b',lw=2,label='Observed recovery');ax.plot(dt,predicted,color='#b55a28',ls='--',lw=1.8,label='Full linear prediction')
            ax.set_title(f'{group}, {case} cue; start at {d["closest_time"]:.2f}')
            ax.set_ylabel('Distance from intermediate state\n(relative-coordinate norm)')
            ax.text(.03,.96,f'{ref["unstable_modes"]} growing modes; leading rate {ref["leading_real"]:.3f}\nPrediction error {d["relative_prediction_error"]:.2%}',transform=ax.transAxes,va='top',fontsize=9)
            ax.margins(y=.35);ax.grid(alpha=.15)
            if row==1:ax.set_xlabel('Time after closest saved passage (model units)')
            if row==0 and col==0:ax.legend(loc='lower right',fontsize=8)
    fig.suptitle('Recovery passes near an unstable intermediate equilibrium\nA local linear fit does not establish an eventual cell assignment',fontsize=12)
    fig.tight_layout();fig.savefig(HERE/'local-passage.png',dpi=180);fig.savefig(HERE/'local-passage.svg');plt.close(fig)
    out=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),primary_outcomes_verified=True,
        independent_histories=[1203],new_time_integrations=0,canonical_states_reconstructed=roots,details=details,
        qualified_root_selections=sum(x['qualified'] for x in a['comparisons']),total_root_selections=len(a['comparisons']),
        consistent_linear_checks=sum(s['consistent_linear_windows'] for s in a['summary'].values()),
        departing_linear_checks=sum(s['departing_linear_windows'] for s in a['summary'].values()),
        protocol_sha256=sha(ROOT/'protocol.json'),assessment_sha256=sha(ROOT/'assessment.json'),script_sha256=sha(__file__),
        verified_files=len({**p['pinned_sha256'],**a['output_sha256']}),original_cue_outputs_modified=False,
        original_moving_trajectory_exclusion_retained=True,post_hoc_comparison='Candidate profile differences from native are diagnostic, not basin assignments',
        figures={str(HERE/f):sha(HERE/f) for f in ('local-passage.png','local-passage.svg')})
    (HERE/'review.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
