"""All-preparation observations for matched communication formation controls."""
from __future__ import annotations

import numpy as np

from embryo.noise_formation import activity_bands
from embryo.progenitor_formation import production_bounds


def observe(cfg, data):
    """No target selection: retain every clock, condition, preparation and cell."""
    B = production_bounds(cfg['parameters'])
    W = np.asarray(data['window_GN'])
    codes = activity_bands(W[...,0],W[...,1],B[:2])
    counts = np.stack([(codes == c).sum(-1) for c in range(4)],axis=-1)
    opposing = (counts[...,0] >= 2) & (counts[...,1] >= 2)
    nearly = opposing & ((counts[...,0]+counts[...,1])>=12)
    retained = opposing.all(axis=1)
    stable = np.full(codes.shape[:1]+codes.shape[2:],-1,dtype=np.int64)
    for code in [0,1]:
        stable[(codes == code).all(axis=1)] = code
    rows=[]
    for ri,dt in enumerate(data['dt']):
        for ci,condition in enumerate(cfg['conditions']):
            rows.append(dict(source_clock=ri,source_dt=float(dt),condition=condition,
                preparations=cfg['populations'],retained_opposing_count=int(retained[ri,ci].sum()),
                retained_ids=np.flatnonzero(retained[ri,ci]).tolist(),
                opposing_count_by_window=opposing[ri,:,ci].sum(-1).tolist(),
                nearly_resolved_count_by_window=nearly[ri,:,ci].sum(-1).tolist(),
                pooled_band_fractions=(counts[ri,:,ci].mean(1)/cfg['cells']).tolist(),
                mean_normalized_GN=(W[ri,:,ci]/B[:2]).mean((1,2)).tolist(),
                stable_profile_origins={name:int((stable[ri,ci]==code).sum())
                    for code,name in [(0,'N'),(1,'G')]},
                final_profile_counts={name:int(counts[ri,-1,ci,:,code].sum())
                    for code,name in enumerate(['N','G','C','Other'])},
                evidence_floor_met=bool(retained[ri,ci].sum()>=6)))
    mismatches=np.argwhere(codes[0] != codes[1])
    return dict(rows=rows,codes=codes,counts=counts,opposing=opposing,nearly_resolved=nearly,retained=retained,
        stable_codes=stable,retained_both_clocks=retained.all(axis=0),
        individual_clock_mismatches=[dict(window=float(cfg['readout_times'][wi]),
            condition=cfg['conditions'][ci],preparation=int(pi),cell=int(ai),
            fine_code=int(codes[0,wi,ci,pi,ai]),coarse_code=int(codes[1,wi,ci,pi,ai]))
            for wi,ci,pi,ai in mismatches],
        maximum_individual_normalized_GN_clock_difference=float(abs((W[0]-W[1])/B[:2]).max()),
        interpretation='Same24 chemical preparations and raw Brownian streams reused; no new independent cohort or zygote histories. Aggregate timestep gates do not establish cellwise path convergence.')


def paired(cfg, observations):
    """Report paired effects and failures, without assuming any contrast wins."""
    rows=[]
    contexts=cfg['contexts']
    for ai,a in enumerate(contexts):
        for b in contexts[ai+1:]:
            first,second=observations[a],observations[b]
            for ri in range(2):
                for ci,condition in enumerate(cfg['conditions']):
                    ra,rb=first['retained'][ri,ci],second['retained'][ri,ci]
                    na,nb=first['counts'][ri,-1,ci,:,0],second['counts'][ri,-1,ci,:,0]
                    ga,gb=first['counts'][ri,-1,ci,:,1],second['counts'][ri,-1,ci,:,1]
                    rows.append(dict(first=a,second=b,source_clock=ri,condition=condition,
                        preparations=cfg['populations'],both_retained=int((ra&rb).sum()),
                        only_first_retained=int((ra&~rb).sum()),only_second_retained=int((~ra&rb).sum()),
                        neither_retained=int((~ra&~rb).sum()),
                        paired_final_N_count_difference=(nb-na).tolist(),
                        paired_final_G_count_difference=(gb-ga).tolist(),
                        mean_second_minus_first_N_fraction=float((nb-na).mean()/cfg['cells']),
                        mean_second_minus_first_G_fraction=float((gb-ga).mean()/cfg['cells']),
                        cell_band_disagreements_by_window=np.count_nonzero(
                            first['codes'][ri,:,ci]!=second['codes'][ri,:,ci],axis=(-2,-1)).tolist()))
    robust=[]
    for context in contexts:
        obs=observations[context]
        for ci,condition in enumerate(cfg['conditions']):
            flag=obs['retained_both_clocks'][ci]
            robust.append(dict(context=context,condition=condition,preparations=cfg['populations'],
                retained_both_clocks_count=int(flag.sum()),retained_both_clocks_ids=np.flatnonzero(flag).tolist(),
                evidence_floor_met=bool(flag.sum()>=6)))
    effects=[];disagreements=0
    requests=[(a,b,'noise_on','noise_on') for a,b in [
        ('shared','common'),('shared','autocrine'),('shared','local'),('local','autocrine')]]
    requests.extend((context,context,'noise_on','noise_off') for context in contexts)
    for first,second,condition_a,condition_b in requests:
        clocks=[];decisions=[]
        ca=cfg['conditions'].index(condition_a);cb=cfg['conditions'].index(condition_b)
        for ri in range(2):
            a=observations[first]['retained'][ri,ca];b=observations[second]['retained'][ri,cb]
            difference=a.astype(float)-b.astype(float)
            mean=float(difference.mean());se=float(difference.std(ddof=1)/np.sqrt(len(difference)))
            resolved=bool(abs(mean)>=.25 and abs(mean)>2*se)
            decision=int(np.sign(mean)) if resolved else 0
            decisions.append(decision)
            clocks.append(dict(source_clock=ri,preparations=len(a),paired_differences=difference.tolist(),
                first_success_ids=np.flatnonzero(a).tolist(),second_success_ids=np.flatnonzero(b).tolist(),
                paired_mean=mean,paired_standard_error=se,resolved=resolved,direction=decision,
                only_first=int((a&~b).sum()),only_second=int((~a&b).sum()),both=int((a&b).sum()),neither=int((~a&~b).sum())))
        disagreements+=int(decisions[0]!=decisions[1])
        effects.append(dict(first=first,second=second,first_condition=condition_a,second_condition=condition_b,
            clocks=clocks,resolved_both_clocks=bool(decisions[0]!=0 and decisions[0]==decisions[1]),
            direction=decisions[0] if decisions[0]==decisions[1] else None,
            interpretation='Unresolved contrasts are not equivalence; matched clocks are numerical alternatives, not additional preparations.'))
    return dict(paired_rows=rows,robust_rows=robust,prespecified_effects=effects,
        paired_effect_decision_disagreements=disagreements,
        claim_boundary='Constant supplied input removes intercellular reception feedback but leaves the assumed multistable intracellular circuit and the same intrinsic noise. Its formation is evidence that communication is unnecessary for that operational outcome in this preparation, not that communication has no effect.')


def checks(cfg,data,context,limits):
    """Producer numerical gates; independent audit must reconstruct them too."""
    out=[]
    def check(name,value,limit=0.):
        value=float(value)
        out.append(dict(name=name,value=value,limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    B=production_bounds(cfg['parameters']);x=data['state'];F=data['ligand'];n=cfg['cells']
    check('initial_cells',not np.array_equal(x[:,0],np.broadcast_to(cfg['initial_cell'],x[:,0].shape)))
    check('initial_ligand',not np.array_equal(F[:,0],np.full_like(F[:,0],cfg['initial_ligand'])))
    for name in ['state','ligand','block_GN','integral_GN','window_GN','production','degradation']:
        check('finite/'+name,not np.isfinite(data[name]).all())
    check('physical_all_steps',not data['all_physical'].all())
    check('physical_sampled',max(0.,float(-x.min()),float((x[...,3]-1).max()),float(-F.min())))
    check('all_step_gene_budget',data['max_gene_budget'].max(),limits.get('relative_gene_budget',1e-9))
    cell_budget=limits.get('relative_cell_ligand_budget',limits['relative_ligand_budget'])
    transport_limit=limits.get('transport_sum',limits.get('transport_zero_sum',1e-12))
    check('all_step_cell_ligand_budget',data['max_cell_ligand_budget'].max(),cell_budget)
    check('all_step_transport_zero_sum',data['max_transport_sum'].max(),transport_limit)
    Pg,Dg=data['gene_production'],data['gene_degradation']
    residual=x[...,:3]-np.asarray(cfg['initial_cell'])[:3]-Pg+Dg-data['gene_noise']-data['gene_projection'][...,:3]
    denom=np.maximum.reduce([np.broadcast_to(np.asarray(cfg['initial_cell'])[:3],Pg.shape),abs(Pg),abs(Dg)])
    check('sampled_gene_budget',abs(residual/denom).max(),limits.get('relative_gene_budget',1e-9))
    PF,DF=data['cell_ligand_production'],data['cell_ligand_degradation']
    residual=F-cfg['initial_ligand']-PF+DF-data['cell_transport']
    denom=np.maximum.reduce([np.full_like(PF,cfg['initial_ligand']),abs(PF),abs(DF)])
    check('sampled_cell_ligand_budget',abs(residual/denom).max(),cell_budget)
    check('sampled_transport_zero_sum',abs(data['cell_transport'].sum(-1)).max(),transport_limit)
    total=F.sum(-1);prod=data['production'];decay=data['degradation']
    denom=np.maximum.reduce([np.full_like(prod,n*cfg['initial_ligand']),abs(prod),abs(decay)])
    check('sampled_global_ligand_budget',abs((total-n*cfg['initial_ligand']-prod+decay)/denom).max(),limits['relative_ligand_budget'])
    check('noiseoff_root_motion',data['max_noiseoff_root_motion'].max(),limits['noiseoff_root_motion'])
    check('noiseoff_cell_spread',np.ptp(x[:,:,1],axis=-2).max(),limits['shared_spread'])
    check('noiseoff_preparation_spread',np.ptp(x[:,:,1],axis=2).max(),limits['shared_spread'])
    if context=='shared':check('shared_ligand',np.ptp(F,axis=-1).max(),limits['shared_spread'])
    for ri in range(2):
        check(f'projection_hits/{ri}',(data['hits'][ri]/(data['steps'][ri]*n)).max(),limits['projection_hit_fraction'])
        check(f'projection_rate/{ri}',(data['correction'][ri]/(n*cfg['duration']*B)).max(),limits['normalized_projection_rate'])
        check(f'noiseoff_projection/{ri}',data['hits'][ri,1].max())
    W=data['window_GN'];obs=observe(cfg,data)
    frac=obs['counts'].mean(-2)/n
    check('paired_band_fraction',abs(frac[0]-frac[1]).max(),limits['fine_coarse_band_fraction'])
    mean=(W/B[:2]).mean((-3,-2))
    check('paired_mean_GN',abs(mean[0]-mean[1]).max(),limits['fine_coarse_mean_GN'])
    retained=obs['retained']
    check('paired_retained_fraction',abs(retained[0].mean(-1)-retained[1].mean(-1)).max(),limits['retained_fraction_step_difference'])
    check('condition_decision_disagreements',np.count_nonzero((retained[0].sum(-1)>=6)!=(retained[1].sum(-1)>=6)),limits['condition_decision_disagreements'])
    for wi,t in enumerate(cfg['readout_times']):
        end=round(t/cfg['sample_interval']);start=round((t-cfg['readout_window'])/cfg['sample_interval'])
        block=data['block_GN'][:,start+1:end+1].mean(1)
        primitive=(data['integral_GN'][:,end]-data['integral_GN'][:,start])/cfg['readout_window']
        check(f'window_blocks/{wi}',abs(block-W[:,wi]).max(),limits['window_reconstruction'])
        check(f'window_primitive/{wi}',abs(primitive-W[:,wi]).max(),limits['window_reconstruction'])
    return out
