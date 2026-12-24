"""Re-integrate isolated treatment copies, with independent shared-ligand accounting."""
from collections import Counter

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import single_gata6_pulse as study
from embryo import noise_formation as nf

p,cohort=study.p,study.cohort


def trajectory(initial,cell):
    def segment(start,hours,inhibited):
        def rhs(t,y):
            g,n,r,e=y[:-3].reshape(p.CELLS,4).T
            ligand=y[-3]
            signal=np.full(p.CELLS,ligand)
            if inhibited:
                signal[cell]=0.
            pg,dg,pn,dn,pr,dr,de=nf.cell_terms(p.P,g,n,r,e,signal)
            added=float(nf.ligand_production(p.L,n).mean())
            removed=p.L["kdf"]*ligand
            return np.r_[np.stack((pg-dg,pn-dn,pr-dr,de),axis=1).ravel(),added-removed,added,removed]
        times=np.arange(hours+1)/p.CLOCK
        solution=solve_ivp(rhs,(0.,times[-1]),start,t_eval=times,method="LSODA",rtol=2e-10,atol=1e-12)
        if not solution.success:
            raise RuntimeError(solution.message)
        return solution.y.T
    pulse=segment(np.r_[initial,0.,0.],study.HOURS,True)
    follow=segment(pulse[-1],max(cohort.HORIZONS),False)
    return pulse,follow


def tissue_summary():
    groups=Counter()
    continuously_nanog=0
    for path in sorted(study.OUT.glob("fine_DOP853_*.npz")):
        with np.load(path) as z:
            cells=z["targets"]
            follow=z["follow"]
            continuously_nanog+=int((follow[:,np.arange(len(cells)),cells]==0).all(0).sum())
            quiet=z["drift"][-1]<1e-6
            n=((follow[-25:]==0).all(0)&quiet).sum(1)
            g=((follow[-25:]==1).all(0)&quiet).sum(1)
            groups.update((int(a),int(b)) for a,b in zip(n,g,strict=True))
    return dict(always_in_NANOG_after_withdrawal=continuously_nanog,
                tissue_groups=[dict(NANOG=a,GATA6=b,copies=v) for (a,b),v in sorted(groups.items())])


def main():
    study.verify()
    ids,starts,origins=cohort.source("fine")
    rows,cells=np.nonzero(origins==1)
    reports=[]
    for index in (0,len(cells)//2,len(cells)-1):
        offset=index-index%study.paired.CHUNK
        local=index-offset
        row,cell=rows[index],cells[index]
        pulse,follow=trajectory(starts[row],cell)
        path=study.OUT/f"fine_DOP853_{offset:03d}.npz"
        with np.load(path) as raw:
            assert int(raw["histories"][local])==ids[row] and raw["targets"][local]==cell
            end_error=float(np.max(abs(follow[list(cohort.HORIZONS),:-2]-raw["ends"][:,local])/cohort.SCALE))
            pulse_error=float(np.max(abs(pulse[-1,:-2]-raw["withdrawal"][local])/cohort.SCALE))
            focal_error=float(np.max(abs(follow[:,4*cell:4*cell+2]-raw["focal_GN"][:,local])/p.BOUNDS[:2]))
            classes=cohort.labels(follow[:,:-2])
            class_mismatches=int(np.count_nonzero(classes!=raw["follow"][:,local]))
            assert np.array_equal(cohort.labels(pulse[:,:-2]),raw["pulse"][:,local])
            pool_error=float(np.max(abs(follow[:,-3]-raw["ligand"][:,local])))
        both=np.vstack((pulse,follow[1:]))
        budget=float(np.max(abs(both[:,-3]-starts[row,-1]-both[:,-2]+both[:,-1])))
        assert max(end_error,pulse_error,focal_error,pool_error)<1e-5 and budget<1e-9 and class_mismatches==0
        reports.append(dict(history=int(ids[row]),cell=int(cell),endpoint_error=end_error,
                       withdrawal_error=pulse_error,focal_error=focal_error,pool_error=pool_error,
                       budget_residual=budget,hourly_class_mismatches=class_mismatches))
    p.write_json(study.REVIEW/"independent_solver.json",dict(replayed=reports))
    p.write_json(study.REVIEW/"tissue_counts.json",tissue_summary())


if __name__=="__main__":
    main()
