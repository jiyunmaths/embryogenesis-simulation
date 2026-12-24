"""Independent local finite-step consistency and rejected-trial purity checks."""
import json
from unittest.mock import patch
import numpy as np
import run as r


def fixture(h):
    bundle,m,geo,fluid,stress,g=r.setup()
    frame=bundle['frames'][0]
    system=r.System(m,g,fluid,stress,frame)
    y=system.initial.copy();net=system.net
    initial_bank=net.bank.copy();initial_lift=net.lift.copy()
    actual=system.evaluate(system.start,y)
    # A rejected probe must not change subsequent physical rates.
    trial=y.copy();trial[0]*=.8
    system.evaluate(system.start+.03,trial)
    repeated=system.evaluate(system.start,y)
    np.testing.assert_array_equal(actual,repeated)
    net.bank[:]=initial_bank;net.lift[:]=initial_lift;net.refresh_storage()
    free,_,clear,_,area,mobility,*_=net.recover(fluid[:,0],system.start)
    pressure=system.gamma*r.law.head(free,net.v0)/r.law.physical.PRESSURE_UNIT
    before=np.r_[fluid.ravel(),net.bank[system.edges].ravel(),net.lift[system.support]]
    delta,bath,_,limit=m.rates(m.model,g,fluid,free,pressure,mobility,clear,
        dict(load=system.load,supply=system.supply),stress,frame['seal'],h)
    net.advance(free,pressure,area,h)
    old_lift=net.lift[system.support].copy()
    net.lift[system.support]=initial_lift[system.support]-np.expm1(-h/r.RELAXATION)*(
        system.lift_target(free)-initial_lift[system.support])
    after=np.r_[(fluid+delta).ravel(),net.bank[system.edges].ravel(),net.lift[system.support]]
    rate=(after-before)/h
    error=abs(rate-actual[:system.ledger_start])
    return dict(step=h,owned_error=float(error[:2*system.n].max()),
        film_error=float(error[2*system.n:system.core].max(initial=0)),
        lift_error=float(error[system.core:].max(initial=0)),limiter=limit,
        native_force_law='continuous_wetness_corrected',
        old_lift_rate_difference=float(abs(net.lift[system.support]-old_lift).max(initial=0)/h),
        purity=True,source_error=float(abs(delta.sum(axis=0)-bath).max()),
        native_storage_max=system.max_storage)

if __name__=='__main__':
    with patch.object(r.law.persistent.moving.solver.base.EdgeNetwork,'solve_group',r.law.persistent.moving.volume_constraint):
        rows=[fixture(h) for h in (1e-4,1e-5,1e-6,1e-7)]
    for key in ('owned_error','film_error','lift_error'):
        assert rows[-1][key]<max(1e-7,rows[0][key]*.01),(key,rows)
    r.common.write(r.HERE/'rate-fixtures.json',rows)
    print(json.dumps(rows,indent=2))
