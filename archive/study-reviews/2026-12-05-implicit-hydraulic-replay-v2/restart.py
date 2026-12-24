"""Reconstruct old accepted checkpoints without re-integrating their prefixes."""
from copy import deepcopy
import pickle
from unittest.mock import patch
import numpy as np
from scipy.spatial.distance import cdist
import run as r
OLD=r.HERE.parent/'2026-12-05-implicit-hydraulic-replay'

def reconstruct(folder,interval):
    b,m,geo,fluid,stress,g=r.setup()
    allocator=r.law.persistent.Remap(m.model.remap,geo,lambda:True,r.law.donor.base.MARGIN,lambda:m.net.age)
    wet,links=set(),set();checks=[]
    with patch.object(r.law.persistent.moving.solver.base.EdgeNetwork,'solve_group',r.law.persistent.moving.volume_constraint):
        for k,frame in enumerate(b['frames'][:interval]):
            system=r.System(m,g,fluid,stress,frame)
            with np.load(folder/f'interval-{k:02d}.npz') as z:
                checks.append(float(abs(system.initial-z['initial']).max()))
                np.testing.assert_allclose(system.initial,z['initial'],atol=1e-12,rtol=1e-12)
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
    return b,m,geo,fluid,stress,g,checks

if __name__=='__main__':
    b,m,geo,f,s,g,checks=reconstruct(OLD/'BDF-0.005-1-48',3)
    checkpoint=dict(t=44.5,g=r.common.graph_pack(g),fluid=f,stress=s,motion=r.common.motion_pack(m))
    with (r.HERE/'restart-44.5.pkl').open('wb') as out:pickle.dump(dict(checkpoint=checkpoint,frames=b['frames'][3:]),out,protocol=5)
    x=r.System(m,g,f,s,b['frames'][3]);y=x.initial
    F=x.evaluate(44.5,y,False);J=x.jacobian(44.5,y);diag=J.diagonal()
    rows=[]
    for i,e in enumerate(x.edges):
        ix=2*x.n+2*i
        rows.append(dict(edge=x.net.keys[e],water=float(y[ix]),salt=float(y[ix+1]),
            water_rate=float(F[ix]),salt_rate=float(F[ix+1]),water_jacobian=float(diag[ix]),salt_jacobian=float(diag[ix+1])))
    r.common.write(r.HERE/'failure-diagnostic.json',dict(reconstruction_errors=checks,films=rows,largest_jacobian=float(abs(J).max())))
    print(rows,flush=True)
    x.end=44.5001
    z=r.solve(x,'BDF',.005,1.)
    print('reproduced',z.success,z.message,'last time',z.t[-1],flush=True)
