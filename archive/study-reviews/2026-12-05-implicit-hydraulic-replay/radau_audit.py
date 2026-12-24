"""Reconstruct a frozen final-interval state and compare independent implicit methods."""
from copy import deepcopy
from unittest.mock import patch
import time
import numpy as np
from scipy.spatial.distance import cdist
import run as r


def main():
    folder=r.HERE/'BDF-0.005-0.1-48'
    b,m,geo,fluid,stress,g=r.setup()
    allocator=r.law.persistent.Remap(m.model.remap,geo,lambda:True,r.law.donor.base.MARGIN,lambda:m.net.age)
    wet,links=set(),set();checks=[]
    with patch.object(r.law.persistent.moving.solver.base.EdgeNetwork,'solve_group',r.law.persistent.moving.volume_constraint):
        for k,frame in enumerate(b['frames']):
            system=r.System(m,g,fluid,stress,frame)
            with np.load(folder/f'interval-{k:02d}.npz') as z:
                err=float(abs(system.initial-z['initial']).max())
                np.testing.assert_allclose(system.initial,z['initial'],atol=1e-12,rtol=1e-12)
                checks.append(err)
                if k==9:
                    reference=z['fluid'].copy();ref_film=z['film'].copy();ref_lift=z['lifts'].copy()
                    ref_ledger=z['ledgers'].copy();times=z['time'].copy()
                    break
                last=z['endpoint'].copy()
            system.evaluate(system.end,last);system.validate_native(system.end,last)
            fluid=last[:2*system.n].reshape(system.n,2).copy();stress=system.stress(system.end)
            ledger=last[system.ledger_start:];m.native_budget+=ledger[:2];m.injected+=ledger[2:4]
            m.charged+=ledger[4];m.released+=ledger[5]
            system.net.age=system.end;m.modes,m.blocked=system.net.export();m.cached_free=system.net.last_free
            m.registry.advect(frame['transform']);m.bounds=frame['next_normals'],frame['next_offsets']
            dest=geo.Contacts(**deepcopy(frame['destination']))
            fluid,_=allocator(g,dest,fluid);stress=stress[cdist(dest.xyz,g.xyz).argmin(axis=1)];g=dest
            _,wet,links=r.common.readout_call(m,g,fluid,frame,wet,links)
        begin=time.monotonic();sol=r.solve(system,'Radau',.005,.1)
        assert sol.success,sol.message
        arrays=sol.sol(times)
        water=arrays[:2*system.n].T.reshape(len(times),system.n,2)
        film=arrays[2*system.n:system.core].T.reshape(len(times),system.mfilm,2)
        lifts=arrays[system.lift_start:system.ledger_start].T
        ledger=arrays[system.ledger_start:].T
        for j,t in enumerate(times):system.evaluate(t,arrays[:,j]);system.validate_native(t,arrays[:,j])
        errors=dict(owned=abs(water-reference).max(axis=(0,1)).tolist(),
            film=abs(film-ref_film).max(axis=(0,1),initial=0).tolist(),
            lifts=float(abs(lifts-ref_lift).max(initial=0)),ledgers=float(abs(ledger-ref_ledger).max()))
        result=dict(interval=[47.5,48.],errors=errors,passed=all(np.max(x)<=1e-6 for x in errors.values()),
            reconstructed_initial_errors=checks,elapsed=time.monotonic()-begin,
            nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,native_storage=system.max_storage)
        r.common.write(r.HERE/'radau-audit.json',result)
        print(result)

if __name__=='__main__':main()
