"""Reintegrate all targets at the decision boundaries in independently solved tissues."""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.interpolate import CubicSpline

from benchmarks.stage_response import withdrawal_handoff_hourly as s
from benchmarks.stage_response.fresh_reverse_pulse_score import classify


def check(job):
    origin, stem, ids, cells, state, signals, cuts = job
    # Each focal cell is challenged in its own complete tissue. Neither the neighbors
    # nor the tissue's evolving extracellular pool are replaced at the switch.
    n = len(cells)
    row = np.arange(n)
    batch = np.arange(n*2)
    focal = np.repeat(cells,2)
    interp = CubicSpline(s.parent.GRID, signals, axis=0, extrapolate=False)
    def rhs(t,y,donor):
        y2 = y.reshape(-1,65)
        cue = np.broadcast_to(y2[:,-1,None],(len(y2),s.p.CELLS)).copy()
        cue[batch,focal] = np.repeat(interp(t)[:,donor],2)
        return s.p.rhs(y2,(1.,1.),cue).reshape(y.shape)
    # The prefix is shared until the earliest splice. Continue that unswitched
    # branch to each later checkpoint; then replay the matched single-cell suffix.
    prefix = s.parent.solve(state,lambda t,y:rhs(t,y,1),"RK45",s.parent.GRID[[0,*cuts]])
    last = s.HORIZONS[-1]
    errors, label_diff, class_diff, bad_rate = [], 0, 0, 0
    with np.load(s.OUT/f"{origin}_sharp_{stem}.npz") as z:
        assert np.array_equal(cells,z["targets"]) and np.array_equal(ids,z["histories"])
        ends, tails, drift = z["ends"][-1], z["tails"][-1], z["drift"][-1]
    for start,cut in zip(prefix[1:],cuts,strict=True):
        lane = int(cut-s.HOURS[0])
        grid = s.parent.GRID[[cut,*range(last-24,last+1)]]
        y = s.parent.solve(start,lambda t,x:rhs(t,x,0),"RK45",grid)
        x = y[1:,...,:64].reshape(25,n,2,16,4)[:,row,:,cells,:].swapaxes(0,1)
        dx = rhs(grid[-1],y[-1],0)[...,:64].reshape(n,2,16,4)[row,:,cells]
        rate = np.max(abs(dx/s.p.BOUNDS),axis=-1)
        actual = s.parent.nf.activity_bands(x[...,0],x[...,1],s.p.BOUNDS)
        expected = tails[...,lane]
        label_diff += int(np.sum(expected!=actual))
        class_diff += int(np.sum(classify(actual,rate)!=classify(expected,drift[...,lane])))
        bad_rate += int(np.sum(rate>=1e-6))
        errors.append(float(np.max(abs(x[-1]-ends[:,:,lane])/s.p.BOUNDS)))
    return origin, dict(targets=n,recipient_cut_endpoints=n*2*len(cuts),max_normalized_error=max(errors),
                        hourly_band_mismatches=label_diff,settled_class_mismatches=class_diff,drifting=bad_rate)


def main():
    s.verify()
    scores = s.read(s.REVIEW/"assessment.json")
    jobs, results = [], {}
    for origin in s.GOAL:
        stat = scores[origin]["fine_DOP853_sharp"][str(s.HORIZONS[-1])]
        cuts = sorted({h for k in ("first","persistent") if stat[k] is not None
                       for h in (stat[k]-1,stat[k]) if h in s.HOURS})
        if not cuts:
            cuts = [int(s.HOURS[0]),int(s.HOURS[-1])]
        results[origin] = dict(cuts=cuts,targets=0,recipient_cut_endpoints=0,max_normalized_error=0.,
                               hourly_band_mismatches=0,settled_class_mismatches=0,drifting=0)
        for stem,ids,cells,state,signals,*_ in s.parent.chunks(origin,"fine","DOP853"):
            jobs.append((origin,stem,ids,cells,state,signals,cuts))
    with ProcessPoolExecutor(max_workers=5) as pool:
        for origin, out in pool.map(check,jobs):
            for key,value in out.items():
                if key=="max_normalized_error":
                    results[origin][key]=max(results[origin][key], value)
                else:
                    results[origin][key]+=value
    for result in results.values():
        result["passed"] = (result["hourly_band_mismatches"]==result["settled_class_mismatches"]==0
                            and result["max_normalized_error"]<1e-5)
    s.p.write_json(s.REVIEW/"tissue_audit.json",results)
    if not all(r["passed"] for r in results.values()):
        raise ValueError("Full-tissue boundary checks disagree")


if __name__ == "__main__":
    main()
