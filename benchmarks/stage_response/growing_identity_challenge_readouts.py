"""All-preparation observations for a preregistered growing-graph challenge.

These are operational regulatory profiles, not named embryonic lineages. No
future cue response or sham survival is allowed to change target eligibility.
"""
from __future__ import annotations

import numpy as np
from embryo.noise_formation import activity_bands
from embryo.progenitor_formation import production_bounds


def bands(cfg,GN):
    B=production_bounds(cfg['parameters'])
    return activity_bands(np.asarray(GN)[...,0],np.asarray(GN)[...,1],B[:2])


def prefix_observation(cfg,data):
    W=data['window_GN'];codes=bands(cfg,W);V=data['phase1_capacities'];total=V.sum()
    capacities=np.stack([((codes==code)*V).sum(-1) for code in range(4)],-1)
    opposing=((capacities[...,:2]>=2).all(-1)).all(1)
    stableG=(codes==1).all(1)[:,0]
    eligible=stableG.all(0)
    targets=np.array([int(np.flatnonzero(row)[0]) if row.any() else -1 for row in eligible])
    ancestor=data['phase1_ancestor'];families=np.unique(ancestor)
    family_dispersion=[]
    for a in families:
        use=ancestor==a;values=W[...,use,:];weights=V[use]/V[use].sum()
        mean=np.sum(values*weights[:,None],axis=-2)
        family_dispersion.append(np.sum((values-mean[...,None,:])**2*weights[:,None],axis=-2))
    B=production_bounds(cfg['parameters'])
    mismatches=np.argwhere(codes[0]!=codes[1])
    return dict(codes=codes,capacities=capacities,opposing=opposing,targets=targets,
        family_dispersion=np.stack(family_dispersion,axis=-2),
        rows=[dict(context=str(data['context']),population=str(data['population']),source_clock=ri,
            condition=condition,preparations=cfg['populations'],
            capacity_opposing_count=int(opposing[ri,ci].sum()),capacity_opposing_ids=np.flatnonzero(opposing[ri,ci]).tolist(),
            target_available_count=int((targets>=0).sum()) if ci==0 else None,
            capacity_band_totals=capacities[ri,:,ci].sum(1).tolist(),
            raw_band_counts=[[(codes[ri,wi,ci]==c).sum().item() for c in range(4)] for wi in range(2)])
            for ri in range(2) for ci,condition in enumerate(cfg['conditions'])],
        maximum_individual_normalized_GN_clock_difference=float(abs((W[0]-W[1])/B[:2]).max()),
        individual_clock_mismatches=[dict(window=cfg['prefix_readout_times'][wi],condition=cfg['conditions'][ci],
            preparation=int(pi),cell=int(ai),fine_code=int(codes[0,wi,ci,pi,ai]),coarse_code=int(codes[1,wi,ci,pi,ai]))
            for wi,ci,pi,ai in mismatches],total_capacity=float(total))


def _regeneration(case,wi,j):
    p=f'w{wi}_';n=len(case[p+'capacities']);state=case[p+'state'];P=state[7*n:10*n].reshape(n,3)
    new150=P[:,j]-case[p+'production_origin150'][:,j]
    new125=P[:,j]-case[p+'production_origin125'][:,j]
    stock100=case[p+'marker_amount100'][:,j];stock125=case[p+'marker_amount125'][:,j];stock150=case[p+'marker_amount150'][:,j]
    denom150=np.maximum(stock150,stock100)
    return dict(new150=new150,new125=new125,stock100=stock100,stock125=stock125,stock150=stock150,
        ratio150=new150/np.maximum(denom150,1e-300),ratio125=new125/np.maximum(stock125,1e-300))


def case_pair_observation(cfg,prefix,pi,ri,sham,pulse):
    """One all-preparation record; cell arrays remain descriptive subunits."""
    target=int(pulse['target_parent']);B=production_bounds(cfg['parameters']);limit=cfg['limits']
    scale=np.r_[B[:3],1.];eligible=target>=0
    targetmask=np.asarray(pulse['w0_target'],bool)
    codesP=np.stack([bands(cfg,pulse[f'w{wi}_GN']) for wi in range(3)])
    codesS=np.stack([bands(cfg,sham[f'w{wi}_GN']) for wi in range(3)])
    GNdelta=(pulse['w0_GN']-sham['w0_GN'])/B[:2]
    GNdistance=np.sqrt(np.mean(GNdelta**2,-1))
    distances=np.stack([np.sqrt(np.mean(((pulse[f'w{wi}_GNRE']-sham[f'w{wi}_GNRE'])/scale)**2,-1)) for wi in range(3)])
    def alltarget(value):return bool(eligible and targetmask.any() and np.all(np.asarray(value)[targetmask]))
    opposed=alltarget((codesP[0]==0)&(GNdistance>=limit['response_floor'])&
        (GNdelta[:,0]<=-limit['response_floor'])&(GNdelta[:,1]>=limit['response_floor']))
    shamG150=alltarget(codesS[0]==1);shamGlate=alltarget((codesS[1:]==1).all(0))
    efficacy=opposed and shamG150
    rawG=alltarget((codesP[1:]==1).all(0));rawN=alltarget((codesP[1:]==0).all(0))
    bandreturn=efficacy and shamGlate and alltarget((codesP[1:]==1).all(0))
    profilereturn=bandreturn and alltarget((distances[1:]<=limit['return_distance']).all(0))
    persistent=efficacy and shamGlate and alltarget((codesP[1:]==0).all(0))
    regeneration={name:[_regeneration(pulse,wi,j) for wi in (1,2)] for name,j in [('G',0),('N',1)]}
    regenflags={name:all(alltarget((r['ratio150']>=limit['new_production_ratio'])&(r['ratio125']>=limit['new_production_ratio'])) for r in values)
        for name,values in regeneration.items()}
    recovered=profilereturn and regenflags['G'];persisted=persistent and regenflags['N']
    fixedneighbors=[];neighborN=False;aligned=False;neighbor_distance=[]
    if eligible and str(pulse['context'])=='local':
        ancestor=prefix['phase1_ancestor'];n0=len(ancestor)
        fixedneighbors=[j for j in [(target-1)%n0,(target+1)%n0] if ancestor[j]!=ancestor[target]]
        fixedneighbors=list(dict.fromkeys(fixedneighbors))
        pre_codes=bands(cfg,prefix['window_GN'][ri,:,0,pi]);family=pulse['w0_challenge_parent_index']
        neighbors=np.isin(family,fixedneighbors)
        neighborN=bool(fixedneighbors and neighbors.any() and (pre_codes[:,fixedneighbors]==0).all() and (codesP[1:,neighbors]==0).all())
        for wi in (1,2):
            V=pulse[f'w{wi}_capacities'];profile=pulse[f'w{wi}_GNRE']
            if neighbors.any():
                reference=np.average(profile[neighbors],axis=0,weights=V[neighbors])
                d=np.sqrt(np.mean(((profile-reference)/scale)**2,-1));neighbor_distance.append(d[targetmask].tolist())
            else:d=np.full(len(V),np.inf);neighbor_distance.append([])
            aligned=(persisted and neighborN and alltarget(distances[wi]-d>=limit['response_floor'])) if wi==1 else (aligned and alltarget(distances[wi]-d>=limit['response_floor']))
    raw={name:[{key:np.asarray(value)[targetmask].tolist() for key,value in r.items()} for r in values] for name,values in regeneration.items()}
    category=('no_prefix_target' if not eligible else 'ineffective_or_noncausal_instruction' if not efficacy else
              'regenerated_G_recovery' if recovered else 'persistent_regenerated_N' if persisted else 'mixed_or_unresolved')
    return dict(context=str(pulse['context']),population=str(pulse['population']),source_clock=ri,
        preparation=pi,target_parent=target,target_descendants=np.flatnonzero(targetmask).tolist(),
        eligible=eligible,opposing_response=opposed,sham_G150=shamG150,sham_G_late=shamGlate,
        sham150_loss=eligible and not shamG150,late_sham_loss=eligible and not shamGlate,
        effective_instruction=efficacy,band_return=bandreturn,profile_return=profilereturn,
        original_band_late=rawG,opposite_band_late=rawN,
        regenerated_G=regenflags['G'] and eligible,regenerated_N=regenflags['N'] and eligible,
        recovered=recovered,persistent_instruction=persisted,category=category,
        target_codes_pulse=codesP[:,targetmask].tolist(),target_codes_sham=codesS[:,targetmask].tolist(),
        target_normalized_GN_delta150=GNdelta[targetmask].tolist(),target_GN_RMS150=GNdistance[targetmask].tolist(),
        target_GNRE_distances=distances[:,targetmask].tolist(),regeneration=raw,
        fixed_neighbor_current_indices=fixedneighbors,neighbor_N_prefix_and_late=neighborN,
        context_alignment=bool(aligned),neighbor_GNRE_distances=neighbor_distance,
        context_alignment_interpretation='Descriptive alignment only; internal instruction memory and causal neighbor support are not separated.')


def paired_effects(cfg,rows):
    lookup={(r['context'],r['population'],r['source_clock'],r['solver'],r['preparation']):r for r in rows}
    effects=[];disagreements=0
    contrasts=[('growing-minus-undivided/shared',[('shared','growing',1),('shared','undivided',-1)]),
        ('growing-minus-undivided/local',[('local','growing',1),('local','undivided',-1)]),
        ('local-minus-shared/undivided',[('local','undivided',1),('shared','undivided',-1)]),
        ('local-minus-shared/growing',[('local','growing',1),('shared','growing',-1)]),
        ('interaction',[('local','growing',1),('local','undivided',-1),('shared','growing',-1),('shared','undivided',1)])]
    for outcome in ('recovered','persistent_instruction'):
      for name,terms in contrasts:
        numerical=[];decisions=[]
        for ri in range(2):
          for solver in cfg['solvers']:
            delta=np.array([sum(sign*int(lookup[(context,count,ri,solver,pi)][outcome]) for context,count,sign in terms) for pi in range(cfg['populations'])],float)
            mean=float(delta.mean());se=float(delta.std(ddof=1)/np.sqrt(len(delta))) if len(delta)>1 else 0.
            resolved=abs(mean)>=cfg['limits']['effect_floor'] and abs(mean)>2*se
            decision=int(np.sign(mean)) if resolved else 0;decisions.append(decision)
            numerical.append(dict(source_clock=ri,solver=solver,preparations=len(delta),paired_differences=delta.tolist(),
                paired_mean=mean,paired_standard_error=se,resolved=bool(resolved),direction=decision))
        same=len(set(decisions))==1;disagreements+=int(not same)
        effects.append(dict(outcome=outcome,contrast=name,numerical=numerical,resolved_all=bool(same and decisions[0]),
            direction=decisions[0] if same else None,interpretation='Unresolved is not equivalence; all24 unconditional yields, with possibly different prefix risk sets.'))
    return effects,disagreements


def summarize(cfg,prefixes,cases):
    """cases keys=(context,count,source_clock,preparation,cue,solver)."""
    prefix_obs={f'{context}-{count}':prefix_observation(cfg,data) for (context,count),data in prefixes.items()}
    rows=[]
    for (context,count),prefix in prefixes.items():
      for ri in range(2):
       for solver in cfg['solvers']:
        for pi in range(cfg['populations']):
            row=case_pair_observation(cfg,prefix,pi,ri,cases[(context,count,ri,pi,'sham',solver)],cases[(context,count,ri,pi,'pulse',solver)])
            formed=bool(prefix_obs[f'{context}-{count}']['opposing'][ri,0,pi])
            row.update(prefix_opposing=formed,formation_to_recovery=formed and row['recovered'],
                formation_to_persistent_instruction=formed and row['persistent_instruction'])
            rows.append(dict(row,solver=solver))
    grouped=[]
    flags=['prefix_opposing','eligible','opposing_response','effective_instruction','sham150_loss','late_sham_loss',
        'original_band_late','opposite_band_late','band_return','profile_return','recovered','persistent_instruction',
        'formation_to_recovery','formation_to_persistent_instruction','context_alignment']
    for context in cfg['contexts']:
     for count in cfg['counts']:
      for ri in range(2):
       for solver in cfg['solvers']:
        use=[r for r in rows if(r['context'],r['population'],r['source_clock'],r['solver'])==(context,count,ri,solver)]
        grouped.append(dict(context=context,population=count,source_clock=ri,solver=solver,preparations=len(use),
            **{name+'_count':sum(r[name] for r in use) for name in flags},
            **{name+'_ids':[r['preparation'] for r in use if r[name]] for name in flags},
            categories={name:sum(r['category']==name for r in use) for name in ['no_prefix_target','ineffective_or_noncausal_instruction','regenerated_G_recovery','persistent_regenerated_N','mixed_or_unresolved']}))
    effects,decision_disagreements=paired_effects(cfg,rows)
    categorical=['eligible','opposing_response','sham_G150','sham_G_late','effective_instruction','band_return','profile_return','recovered','persistent_instruction','context_alignment','category']
    mismatch=[]
    for context in cfg['contexts']:
     for count in cfg['counts']:
      for pi in range(cfg['populations']):
        use=[r for r in rows if(r['context'],r['population'],r['preparation'])==(context,count,pi)]
        fields=[name for name in categorical if len({str(r[name]) for r in use})>1]
        if fields:mismatch.append(dict(context=context,population=count,preparation=pi,fields=fields))
    serialprefix={name:{key:value for key,value in obs.items() if key not in ['codes','capacities','opposing','targets','family_dispersion']} for name,obs in prefix_obs.items()}
    return dict(prefix_observations=serialprefix,rows=rows,grouped_rows=grouped,prespecified_effects=effects,
        target_response_disagreements=mismatch,paired_effect_decision_disagreements=decision_disagreements,
        claim_boundary=('New independent chemical streams start at the same prescribed root. ' if cfg.get('cohort',{}).get('kind')=='independent'
            else 'New growing-graph trajectories reuse the24 existing chemical streams. ')+
            'No3D motion, independent zygote histories or named biological identities; ineffective cues cannot establish resistance or autonomy.')
