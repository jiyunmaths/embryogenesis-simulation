"""Reconstruct a frozen final-interval state and compare independent implicit methods."""
from copy import deepcopy
from pathlib import Path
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
                    ref_bulk=z['bulk'].copy()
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
        bulk=sol.bulk_sol(times)
        for j,t in enumerate(times):system.evaluate(t,arrays[:,j]);system.validate_native(t,arrays[:,j])
        errors=dict(owned=abs(water-reference).max(axis=(0,1)).tolist(),
            bulk=abs(bulk-ref_bulk).max(axis=(0,1)).tolist(),
            film=abs(film-ref_film).max(axis=(0,1),initial=0).tolist(),
            lifts=float(abs(lifts-ref_lift).max(initial=0)),ledgers=float(abs(ledger-ref_ledger).max()))
        minimum_share=1.;minimum_clearance=np.inf
        for t,y in zip(np.r_[sol.t,times],np.column_stack((sol.accepted_y,arrays)).T):
            system.evaluate(t,y);rec=system.validate_native(t,y)
            row=m.record.individual(g,float(t),y[:2*system.n:2],rec[0],rec[2],rec[0]>=.001)
            minimum_share=min(minimum_share,row['share']);minimum_clearance=min(minimum_clearance,row['clearance'])
        final=sol.y[:,-1]
        system.evaluate(system.end,final);system.validate_native(system.end,final)
        system.net.age=system.end;m.modes,m.blocked=system.net.export();m.cached_free=system.net.last_free
        final_fluid=final[:2*system.n].reshape(system.n,2).copy()
        final_ledger=final[system.ledger_start:]
        budget=final_fluid.sum(axis=0)-fluid.sum(axis=0)-final_ledger[:2]-final_ledger[2:4]
        film_budget=(final[2*system.n:system.core:2].sum()-system.initial[2*system.n:system.core:2].sum()
            -final_ledger[4]+final_ledger[5])
        m.registry.advect(frame['transform']);m.bounds=frame['next_normals'],frame['next_offsets']
        destination=geo.Contacts(**deepcopy(frame['destination']))
        final_fluid,_=allocator(g,destination,final_fluid);g=destination
        report,_,_=r.common.readout_call(m,g,final_fluid,frame,wet,links)
        final_row=m.record.individual(g,48.,final_fluid[:,0],m.net.last_free,m.net.last_clear,m.net.last_free>=.001)
        import json
        reference_summary=json.loads((folder/'summary.json').read_text())
        assert g.pairs==[tuple(pair) for pair in reference_summary['pairs']]
        errors['post_remap_owned']=abs(final_fluid-np.asarray(reference_summary['fluid'])).max(axis=0).tolist()
        share_error=abs(final_row['share']-reference_summary['final']['share'])
        canonical=lambda label: None if label is None else tuple(label)
        criteria=dict(
            full_state=bool(all(np.max(x)<=1e-6 for x in errors.values())),
            interval_maintenance=bool(minimum_share>=.8 and minimum_clearance>=.01),
            endpoint_maintenance=bool(final_row['share']>=.8 and final_row['clearance']>=.01),
            endpoint_enclosure=not bool(report['crossing']),
            cavity_share_agreement=bool(share_error<=1e-4),
            same_cavity=canonical(final_row['label'])==canonical(reference_summary['final']['label']),
            water_salt_budget=bool(abs(budget).max()<=1e-9),
            film_budget=bool(abs(film_budget)<=1e-10),
            zero_native_storage=system.max_storage==0.)
        np.savez_compressed(r.HERE/'radau-final-interval.npz',time=times,fluid=water,
            bulk=bulk,film=film,lifts=lifts,ledgers=ledger,post_remap_fluid=final_fluid,
            accepted_time=sol.t,accepted_state=sol.accepted_y)
        result=dict(interval=[47.5,48.],errors=errors,passed=all(criteria.values()),criteria=criteria,
            minimum_share=minimum_share,minimum_clearance=minimum_clearance,
            final_share=final_row['share'],final_share_difference=share_error,
            final_clearance=final_row['clearance'],crossings=report['crossing'],
            final_label=canonical(final_row['label']),reference_label=canonical(reference_summary['final']['label']),
            raw_label_types=[type(final_row['label']).__name__,type(reference_summary['final']['label']).__name__],
            maximum_geometry_extension=system.max_geometry_extension,
            budget_error=budget.tolist(),film_budget_error=float(film_budget),
            reconstructed_initial_errors=checks,elapsed=time.monotonic()-begin,
            nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,native_storage=system.max_storage,
            source_sha256=r.RUN_SHA,audit_sha256=r.common.digest(Path(__file__)))
        r.common.write(r.HERE/'radau-audit.json',result)
        print(result)

if __name__=='__main__':main()
