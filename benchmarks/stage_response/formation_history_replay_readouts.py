"""Paired formation effects with independent donor-recipient pair clusters."""
from __future__ import annotations

import numpy as np

from benchmarks.stage_response.communication_formation_readouts import observe


def summarize(cfg,data):
    observations={role:observe(cfg,value) for role,value in data.items()}
    requests=[('cross_replay','donor_closed_shared','noise_on','noise_on'),
        ('cross_replay','common','noise_on','noise_on')]
    effects=[];disagreements=0
    for first,second,condition_a,condition_b in requests:
        clocks=[];decisions=[];ca=cfg['conditions'].index(condition_a);cb=cfg['conditions'].index(condition_b)
        for ri in range(2):
            a=observations[first]['retained'][ri,ca];b=observations[second]['retained'][ri,cb]
            difference=a.astype(float)-b.astype(float);clusters=difference.reshape(-1,2).mean(-1)
            mean=float(clusters.mean());se=float(clusters.std(ddof=1)/np.sqrt(len(clusters)))
            resolved=bool(abs(mean)>=.25 and abs(mean)>2*se);direction=int(np.sign(mean)) if resolved else 0
            decisions.append(direction)
            clocks.append(dict(source_clock=ri,receivers=len(a),independent_pair_clusters=len(clusters),
                first_success_ids=np.flatnonzero(a).tolist(),second_success_ids=np.flatnonzero(b).tolist(),
                receiver_differences=difference.tolist(),pair_mean_differences=clusters.tolist(),
                paired_mean=mean,pair_cluster_standard_error=se,resolved=resolved,direction=direction,
                only_first=int((a&~b).sum()),only_second=int((~a&b).sum()),both=int((a&b).sum()),neither=int((~a&~b).sum())))
        disagreements+=int(decisions[0]!=decisions[1])
        effects.append(dict(first=first,second=second,first_condition=condition_a,second_condition=condition_b,
            clocks=clocks,resolved_both_clocks=bool(decisions[0]!=0 and decisions[0]==decisions[1]),
            direction=decisions[0] if decisions[0]==decisions[1] else None))
    robust=[]
    for role,obs in observations.items():
        for ci,condition in enumerate(cfg['conditions']):
            flag=obs['retained_both_clocks'][ci]
            robust.append(dict(role=role,condition=condition,receivers=cfg['populations'],
                independent_pair_clusters=cfg['populations']//2,
                retained_both_clocks_count=int(flag.sum()),retained_both_clocks_ids=np.flatnonzero(flag).tolist()))
    return dict(observations=observations,robust_rows=robust,effects=effects,
        paired_effect_decision_disagreements=disagreements,pair_effect_decision_disagreements=disagreements,
        interpretation='All24 receivers remain in descriptive counts, but paired effect SE uses12 independent donor-recipient pairs. Source clocks and two directions within a pair are nested alternatives. Self replay is validation, not replication; replay receptors are externally driven by a different closed preparation, not closed recipient populations. Unresolved contrasts are not equivalence.')
