"""Replay individual copies and compare all unexposed neighbors with matched shams."""
from collections import Counter
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import single_nanog_pulse as study
from embryo import noise_formation as nf

p,cohort=study.p,study.cohort
NAMES=("NANOG","GATA6","double_positive","other")


def replay_one(start,cell):
    # Integrate a single 16-cell preparation. Extra quadratures track produced and lost ligand.
    def integrate(y0,hours,override):
        def rates(t,y):
            g,n,r,e=y[:64].reshape(16,4).T
            ligand=y[64]
            perceived=np.full(16,ligand)
            if override:
                perceived[cell]=study.DOSE
            pg,dg,pn,dn,pr,dr,de=nf.cell_terms(p.P,g,n,r,e,perceived)
            q=float(np.mean(nf.ligand_production(p.L,n)))
            loss=p.L["kdf"]*ligand
            return np.r_[np.stack((pg-dg,pn-dn,pr-dr,de),axis=-1).ravel(),q-loss,q,loss]
        grid=np.arange(hours+1)/p.CLOCK
        sol=solve_ivp(rates,(0.,grid[-1]),y0,t_eval=grid,method="LSODA",rtol=2e-10,atol=1e-12)
        if not sol.success:
            raise ValueError(sol.message)
        return sol.y.T
    pulse=integrate(np.r_[start,0.,0.],study.EXPOSURE,True)
    follow=integrate(pulse[-1],max(cohort.HORIZONS),False)
    return pulse,follow


def main():
    study.verify()
    ids,starts,origins=cohort.source("fine")
    idx,targets=np.nonzero(origins==0)
    check_rows={0,len(targets)//2,len(targets)-1}
    with np.load(study.control_path("fine","DOP853","sham")) as z:
        untreated=z["classes"]; rates=z["drift"][np.flatnonzero(z["ages"]==1488).item()]
        assert (rates<1e-6).all()
    with (study.REVIEW/"targets.csv").open() as f:
        scored={(int(r["history"]),int(r["cell"])):r for r in csv.DictReader(f) if int(r["horizon"])==1440}
    counts,changed_copies=Counter(),Counter()
    checked=[]; total=0; number_settled=0; per_copy=[]
    for path in sorted(study.OUT.glob("fine_DOP853_*.npz")):
        with np.load(path) as z:
            histories=z["histories"]; cells=z["targets"]; ends=z["ends"][-1]; drift=z["drift"][-1]
            terminal=z["follow"][-25:]
            for k,(hist,c) in enumerate(zip(histories,cells,strict=True)):
                i=np.searchsorted(ids,hist)
                expected=untreated[1488,i]
                assert np.array_equal(untreated[1464:1489,i],np.broadcast_to(expected,(25,16)))
                state=ends[k,:-1].reshape(16,4)
                final=nf.activity_bands(state[:,0],state[:,1],p.BOUNDS)
                assert np.array_equal(final,terminal[-1,k])
                settled=(drift[k]<1e-6)&(terminal[:,k]==final).all(0)
                number_settled+=int(settled.sum())
                changed=[]
                for j in range(16):
                    if j==c:
                        continue
                    end=NAMES[final[j]] if settled[j] else "unsettled"
                    pair=NAMES[expected[j]]+" to "+end
                    counts[pair]+=1
                    if end!=NAMES[expected[j]]:
                        changed.append(pair)
                row=scored[int(hist),int(c)]
                assert len(changed)==int(row["neighbors_differing_from_sham"])
                changed_copies.update(set(changed))
                per_copy.append(len(changed))
                if total in check_rows:
                    assert int(ids[idx[total]])==hist and targets[total]==c
                    a,b=replay_one(starts[i],int(c))
                    y=np.concatenate((a,b[1:]))
                    balance=np.max(abs(y[:,64]-starts[i,-1]-y[:,65]+y[:,66]))
                    endpoint=np.max(abs(b[list(cohort.HORIZONS),:65]-z["ends"][:,k])/cohort.SCALE)
                    q=4*c
                    focal=np.max(abs(b[:,q:q+2]-z["focal_GN"][:,k])/p.BOUNDS[:2])
                    pool=np.max(abs(b[:,64]-z["ligand"][:,k]))
                    switch=np.max(abs(a[-1,:65]-z["withdrawal"][k])/cohort.SCALE)
                    codes=nf.activity_bands(b[:,:64:4],b[:,1:64:4],p.BOUNDS)
                    different=np.count_nonzero(codes!=z["follow"][:,k])
                    assert max(endpoint,focal,switch,pool)<1e-5 and balance<1e-9 and different==0
                    checked.append(dict(history=int(hist),cell=int(c),max_endpoint=float(endpoint),
                                 max_focal=float(focal),max_pool=float(pool),max_withdrawal=float(switch),
                                 max_pool_budget_error=float(balance),class_disagreements=int(different)))
                total+=1
    assert total==len(scored)==235 and sum(counts.values())==15*total and len(checked)==3
    p.write_json(study.REVIEW/"trajectory_audit.json",dict(targets=total,neighbor_records=sum(counts.values()),
              all_settled_cell_endpoints=number_settled,neighbor_transitions=dict(counts),
              copies_per_changed_transition=dict(changed_copies),changed_neighbors_per_copy=dict(Counter(per_copy)),
              independent_individual_runs=checked))


if __name__=="__main__":
    main()
