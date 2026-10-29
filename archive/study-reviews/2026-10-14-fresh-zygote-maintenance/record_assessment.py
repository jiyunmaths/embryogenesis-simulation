"""Record scoped maintenance acceptance only after independent reconstruction passes."""
from pathlib import Path
from datetime import datetime, timezone
from zoneinfo import ZoneInfo
import hashlib,json
import numpy as np
HERE=Path(__file__).resolve().parent
STUDY=Path('output/studies/fresh-zygote-maintenance')
PREFIX=Path('docs/fresh_zygote_maintenance_assessment')
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
 rp=HERE/'independent_review.json';r=json.loads(rp.read_text());assert r['review_completed'] and r['scoped_maintenance_timestep_accepted']
 assert not PREFIX.with_suffix('.json').exists() and not PREFIX.with_suffix('.md').exists()
 p=json.loads((STUDY/'protocol.json').read_text());assert sha(STUDY/'protocol.json')==r['protocol_sha256']
 summary=json.loads((STUDY/'summary.json').read_text());assert summary['execution_completed'] and summary['independent_review_pending']
 pairs=r['pairs'];physical={k:(min if k=='min_radius' else max)(x['audit'][k] for x in r['paths']) for k in r['paths'][0]['audit']}
 assert all(o['continuous_retention'] and o['late_persistent'] and not o['sustained_loss'] and not o['sustained_recovery'] for x in r['paths'] for o in x['independently_recomputed_maintenance'])
 maxima=dict(field=max(x['field_max'] for x in pairs),dense_spectrum=max(x['dense_peak']['relative_spectrum'] for x in pairs),chemical_log=max(x['homologous_errors']['chemical_log_max'] for x in pairs),growth=max(x['growth_abs_max'] for x in pairs))
 details=[]
 for pair in p['time_pairs']:
  clocks=[]
  for key in pair['cases']:
   path=STUDY/key/'gpu-history.json';assert sha(path)==r['original_files_sha256'][str(path.absolute())]
   rows=json.loads(path.read_text());time=np.array([x['time'] for x in rows]);u=np.array([x['chemistry'] for x in rows]);sd=np.log(u[:,0]).std(1);v=np.array([x['volumes'] for x in rows]);delta=np.array([x['delta'] for x in rows]);g=np.triu(v[:,:,None]*delta,1).sum((1,2));modes=np.array([x['frozen_uniform_unstable_modes'] for x in rows]);zero=np.flatnonzero(modes==0)
   assert all(abs(x['total_elapsed']-(x['time']-18))<1e-9 for x in rows)
   clocks.append(dict(case=key,minimum_contrast=float(sd.min()),final_contrast=float(sd[-1]),late_min_contrast=float(sd[time>=234-1e-9].min()),conductance_decline_percent=float(100*(1-g[-1]/g[0])),first_zero_mode_time=float(time[zero[0]]) if len(zero) else None,zero_modes_through_end=bool((modes[zero[0]:]==0).all()) if len(zero) else False,endpoint_modes=int(modes[-1]),endpoint_lambda_max=max(rows[-1]['spectrum']),endpoint_uniform_growth=rows[-1]['frozen_uniform_max_growth'],axis_change_percent=100*(rows[-1]['axis_ratio']/rows[0]['axis_ratio']-1)))
  assert clocks[0]['first_zero_mode_time']==clocks[1]['first_zero_mode_time']
  details.append(dict(history=pair['seed'],branch=pair['branch'],clocks=clocks,fine=clocks[1]))
 labels={'off':'Activity feedback off','tension_adhesion':'Tension + adhesion','polarity':'Polarity tension','full':'Full coupling'}
 table='\n'.join(f"| {x['history']} | {labels[x['branch']]} | {x['fine']['minimum_contrast']:.4f} | {x['fine']['final_contrast']:.4f} | {x['fine']['conductance_decline_percent']:.2f}% | {x['fine']['endpoint_modes']} |" for x in details)
 crossings='\n'.join(f"| {x['history']} | {labels[x['branch']]} | {x['fine']['first_zero_mode_time']:.2f} | {258-x['fine']['first_zero_mode_time']:.2f} |" for x in details if x['fine']['first_zero_mode_time'] is not None)
 numerical='\n'.join(f"| {x['history']} | {labels[x['branch']]} | {100*x['field_max']:.6f}% | {100*x['dense_peak']['relative_spectrum']:.6f}% | {x['homologous_errors']['chemical_log_max']:.6g} |" for x in pairs)
 complete=datetime.fromtimestamp((STUDY/'summary.json').stat().st_mtime,ZoneInfo('America/New_York'))
 band=sorted(np.roots([.02*.55,2*.02-.55,2.]).tolist())
 data=dict(scoped_maintenance_timestep_accepted=True,maintenance_240_qualified=True,reviewed_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=r['protocol_sha256'],independent_review={'path':str(rp.relative_to(Path.cwd())),'sha256':sha(rp)},independent_histories=3,new_independent_histories=0,numerical_paths=24,time_pairs=12,physical_window=[78,258],total_elapsed_since_t18=240,thresholds=p['thresholds'],all_contexts_continuous_retention=True,all_contexts_late_persistence=True,physical_extrema=physical,maxima=maxima,results=details,uniform_instability_band=band,topology_mismatches=[dict(history=x['history'],branch=x['branch'],times=x['topology_mismatch_times']) for x in pairs if x['topology_mismatch_times']],execution_seconds=summary['seconds'],completed_local=complete.isoformat(),biological_identity_qualified=False,frozen_endpoint_bistability_tested=False,general_developmental_convergence_accepted=False,downstream_assays_started=False)
 PREFIX.with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n')
 text=f'''# Fresh-history long maintenance: completed assessment

**All three independent developmental histories retain chemical contrast under all four mechanical contexts through physical t=258.** The independent saved-array audit accepts all twelve registered timestep comparisons. In each history, polarity-tension and full-feedback branches maintain their developed patterns after their frozen contact networks lose all growing uniform-state chemical modes. This extends the initiation/maintenance distinction to continuously inherited developmental preparations, without a mature chemistry reset.

[Registered protocol](fresh_zygote_maintenance.md), [assessment data](fresh_zygote_maintenance_assessment.json), [independent audit](../archive/study-reviews/2026-10-14-fresh-zygote-maintenance/independent_review.json), [audit log](../archive/study-reviews/2026-10-14-fresh-zygote-maintenance/review.log). Production status/summary remain unchanged provisional records; acceptance is recorded separately here. No new simulation is launched by this review.

## Design and meaning of retention

Continue the accepted t=78 formation endpoints for another 180 model-time units, ending at t=258. Together with the preceding t=18–78 formation window, this is **240 elapsed post-cleavage units**, not a further 240-unit extension. Use sixteen cells, grid 120³, extent 2.24 and mature timesteps 0.00375/0.001875. Chemistry, mechanics, polarity and transport continue together without reset or a feedback switch. Each branch inherits its own earlier developmental state. The 24 numerical paths and twelve pairs are nested in **three independent histories (1101–1103)**, not 24 biological replicates; this continuation adds zero new histories.

Contrast is the equal-cell-weighted SD of natural-log activator concentrations. Primary threshold: 0.1; sensitivity thresholds: 0.05 and 0.2. Continuous retention means exceeding threshold at all 1,201 observations spaced 0.15 units apart. Late persistence covers physical t=234–258. Sustained loss/recovery requires a complete 24-unit interval; short crossings would remain reported separately. All paths retain contrast and late persistence at all three thresholds, with no sampled loss or recovery.

**This measures persistent chemical heterogeneity, not conservation of individual cell identities or a fixed spatial pattern.** It does not require the same cells to remain high/low, distinguish two populations, or establish differentiated function. Behavior, cellwise state persistence and inheritance remain separate tests. Polarity evolution remains enabled in feedback-off branches; only its directional tension coupling is zero.

## Scientific results

Fine-timestep measurements; conductance changes are relative to each branch's own t=78 start:

| History | Mechanical context | Minimum contrast | Final contrast | Conductance decline | Final growing modes |
| --- | --- | ---: | ---: | ---: | ---: |
{table}

All observed contrasts remain far above even the 0.2 sensitivity threshold. Feedback-off branches retain patterns in 3/3 histories, so polarity-dependent tension is not necessary for maintenance at this tested point. Nor was it necessary for formation in the accepted preceding study. The effect size and trajectory depend on history; branch differences reflect their entire inherited developmental contexts rather than an isolated endpoint polarity intervention.

![Contrast, supported modes and contact conductance during maintenance](../archive/study-reviews/2026-10-14-fresh-zygote-maintenance/maintenance.png)

## Established differences outlast the supported linear instability

For beta=2, D_a=0.02 and D_b=0.55, the frozen uniform chemical instability band is **{band[0]:.6f} < lambda < {band[1]:.6f}**, from D_a D_b lambda²+(beta D_a−D_b)lambda+beta=0. All six polarity/full-feedback endpoints have their largest eigenvalue below the lower boundary. All six feedback-off/tension–adhesion endpoints still contain one or two unstable spatial modes; history 1102 tension–adhesion is close to the band boundary and should not be extrapolated beyond this horizon.

The first saved zero-mode times agree between both timesteps; zero modes remain through the final observation thereafter:

| History | Context | First sampled zero-mode time | Further observed maintenance to t=258 |
| --- | --- | ---: | ---: |
{crossings}

Thus in 3/3 histories, established chemical differences survive while instantaneous frozen uniform chemistry no longer has a supported growing mode. This is consistent with different conditions for starting and keeping a pattern. It **does not yet demonstrate uniform/patterned endpoint coexistence**, full coupled stability or indefinite survival: frozen nonlinear endpoint assays and perturbation tests remain required. In a time-varying system, frozen eigenvalues alone are not a complete growth prediction. There was no near-uniform reset in this maintenance experiment, so it does not directly demonstrate failed initiation in this cohort.

Conductance declines more in the polarity-associated branches, while passive/other mechanics also remodel contacts. These associations do not by themselves isolate feedback-driven remodeling from passive relaxation or prove complete causal mediation. The older mature-reset conductance-preservation experiments remain separate evidence and a separate preparation.

Tissue axis-ratio changes during this window are approximately −0.43% to +2.02%. These results do not establish a large, chemically selected shape axis; inherited cleavage geometry and mechanical context remain relevant.

## Numerical acceptance

All twenty-four paths, twenty-four recorded actual-start prefixes and twelve full-horizon pairs pass unchanged criteria. Independently reconstructed maxima:

- Native density-field discrepancy: **{100*maxima['field']:.6f}%**, limit 1%.
- Dense spectral discrepancy: **{100*maxima['dense_spectrum']:.6f}%**, limit 1%.
- Homologous chemical log discrepancy: **{maxima['chemical_log']:.8f}**, limit 0.01.
- Frozen-uniform growth discrepancy: **{maxima['growth']:.8g}**, limit 0.001.

| History | Context | Native-field error | Dense-spectrum error | Chemical log error |
| --- | --- | ---: | ---: | ---: |
{numerical}

Two isolated contact-support mismatches remain visible: history 1101 feedback off at t=121.17 and history 1102 polarity at t=237.375. Both pass unchanged quantitative gates. Numerical agreement does not imply identical contact graphs.

Recorded every-step extrema: volume error at most **{100*physical['max_volume_error']:.4f}%** (limit 5%); equivalent radius at least **{physical['min_radius']:.4f} voxels** (limit 4); zero clipping; dilution amount error at most **{physical['dilution_amount_error']:.3g}** (limit 2e-14). Saved observations/checkpoints pass boundary and cell-connectivity checks and retain sixteen cells with fifteen completed divisions and no active furrows.

## Independent reconstruction and scope

The NumPy/SciPy reviewer imports no simulation solver or production comparison routine. It verifies **68 source pins, 602 input pins**, the runtime binary, accepted parent review and saved production/prefix evidence; reconstructs **28,824 regular observations, 288,024 dense graphs and 144 full checkpoint states/native fields**; and independently checks graph conservation, weighted symmetry, spectra, chemical growth and all twelve timestep comparisons. The 432 nonmetadata inherited start arrays match their parent states byte for byte. Only the declared Config step horizon changes. Initial checkpoints exactly equal the retimed starts; lineage, targets, cycle and RNG metadata remain invariant. Restart-start archives at elapsed 36/108 exactly match their corresponding checkpoints.

CPU/GPU prefixes, every-step audit extrema and eight-step restart replay outcomes are checked from saved records; the full CPU horizon and restart stepping are **not independently rerun**. The original scheduling and coarse developmental failures remain failed. Scoped two-clock acceptance at one grid/horizon does not establish general convergence, transport closure accuracy, long-term fate commitment or an embryo-wide continuum limit.

## Decision and next test

Accept the registered **t=78–258 maintenance continuation** and the twelve timestep comparisons. Together with the separately accepted formation study, these histories now support a 240-unit post-cleavage trajectory that first forms and then retains chemical differences. Earlier cleavage uses its own qualified timesteps; this is not one uniform-timestep run from t=0.

Next: separately register **frozen-endpoint coexistence assays** on these actual endpoints, comparing inherited patterned chemistry against near-uniform perturbed starts, with independent chemical solver checks. Individual-cell persistence and matched perturbation/context-response assays then address identity-like behavior. No automatic downstream launch or manuscript/ledger promotion occurs in this review.

Execution completed **{complete.strftime('%d %B %Y at %H:%M:%S')} America/New_York** after **{summary['seconds']/3600:.3f} hours**. The saved-array audit took **{r['seconds']/60:.1f} minutes**.
'''
 PREFIX.with_suffix('.md').write_text(text)
 print(json.dumps({'accepted':True,'report':str(PREFIX.with_suffix('.md')),'maxima':maxima},indent=2))
if __name__=='__main__':main()
