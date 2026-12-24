"""Check the matched pressure and its fixed-total-volume derivative."""
import json
from types import SimpleNamespace

import numpy as np

from run import FACTORS, HERE, SEED, START, Motion, base


def main():
    checks=[]
    for factor in FACTORS:
        refs=base.load()
        trial,screen,model,geo,_=refs
        row=next(s for s in screen.screen.snapshots(geo,SEED) if s["t"]==START)
        g=row["g"]
        v=row["fluid"][:,0].copy()
        rho=row["rho"]
        nominal=trial.radius_for_driver(model,g,v,v,rho)
        motion=Motion(SEED,.5,refs,factor,False)
        motion.net=SimpleNamespace(age=START)
        pressure=motion.pressure_driver(model,g,v,v,rho)
        np.testing.assert_allclose(pressure,nominal,rtol=0.,atol=2e-15)
        h=1e-7
        expected=motion.last_slope
        left=motion.pressure_driver(model,g,v,v-h,rho)
        right=motion.pressure_driver(model,g,v,v+h,rho)
        positive=(left>0.) & (right>0.) & (v>h)
        assert positive.any()
        err=float(abs((right[positive]-left[positive])/(2*h)-expected[positive]).max())
        assert err < 2e-8
        checks.append(dict(factor=factor,max_restart_error=float(abs(pressure-nominal).max()),
                           derivative_error=err,positive_pressure_pockets=int(positive.sum())))
    (HERE/"pressure_checks.json").write_text(json.dumps(checks,indent=2)+"\n")
    print("Restart pressure and analytic fixed-total-volume slopes passed at all three factors")


if __name__=="__main__":
    main()
