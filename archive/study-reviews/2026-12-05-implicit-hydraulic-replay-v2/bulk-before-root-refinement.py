"""Pure full-state hydraulic rates with error-controlled BDF/Radau integration."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import hashlib
import importlib.util
import json
from pathlib import Path
import pickle
import shutil
import sys
import time
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix,block_diag,diags,bmat,coo_matrix
from scipy.spatial.distance import cdist

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"2026-12-05-continuous-hydraulic-wetness"/"run.py"
PIN="942a91871e64d7bff25571670575c348c81319b79c6af21f4d6e70513de17a2e"
if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=PIN: raise ValueError("Wetness law changed")
spec=importlib.util.spec_from_file_location("fixed_wetness_law",SOURCE)
law=importlib.util.module_from_spec(spec);sys.modules[spec.name]=law;spec.loader.exec_module(law)
common=law.common
RUN_SHA=common.digest(Path(__file__).resolve())
native=law.donor.sparse if hasattr(law.donor,"sparse") else law.engine.sparse
sys.path.insert(0,str(HERE.parent/"2026-12-04-all-pocket-necks"))
from neck_network import COMPLIANCE,RESISTANCE,RELAXATION,DECAY


def initialize():
    HERE.mkdir(exist_ok=True)
    for name in ("common_state.pkl","inputs.json"):
        target=HERE/name
        source=law.SOURCE/name
        if not target.exists(): shutil.copy2(source,target)
        assert common.digest(target)==common.digest(source)


class StorageRegimeError(RuntimeError): pass


class System:
    def __init__(self,m,g,fluid,stress,frame):
        self.m,self.g,self.frame=m,g,frame
        self.start=frame["t"]
        self.end=self.start+frame["dt"]
        self.supply,self.load=m.model.supply_load(g,frame["affine"],frame["n"])
        self.rho=frame["rho"][g.cells].mean(axis=1)
        self.gamma=1.+.22*self.rho
        self.stress0=stress.copy()
        self.net=m.graph(g,frame["normals"],frame["offsets"])
        # Perform the existing route event once before flux evaluation.
        self.net.route_tick=float(np.floor(2.*self.start+1e-9)/2.)
        self.net.gamma=self.gamma
        rec=self.net.recover(fluid[:,0],self.start)
        self.net.route_tick=None
        if rec[1].sum()>1e-12: raise StorageRegimeError("Native storage at interval start")
        self.n=len(fluid)
        self.edges=self.net.active_edges.copy()
        self.mfilm=len(self.edges)
        self.support=np.flatnonzero(self.net.support&~self.net.blocked)
        self.core=2*self.n+2*self.mfilm
        self.lift_start=self.core
        self.ledger_start=self.core+len(self.support)
        self.size=self.ledger_start+6
        self.initial=np.r_[fluid.ravel(),self.net.bank[self.edges].ravel(),
                           self.net.lift[self.support],np.zeros(6)]
        self.calls=0;self.jacs=0;self.extensions=0;self.max_storage=0.;self.max_port_error=0.
        self.mechanical_override=None
        self.emptying_events=[]
        self.opening_events=[]
        self.dry=np.zeros(self.mfilm,dtype=bool)
        self.evaluate(self.start,self.initial,False)
        self.dry=(self.initial[2*self.n:self.core:2]==0.)&(self.opening_drive<0.)

    def switches(self):
        steady=1.-self.supply
        critical=(1.-self.load)/.85
        difference=self.stress0-steady
        ratio=np.divide(critical-steady,difference,out=np.full(self.n,-1.),where=difference!=0.)
        proper=(ratio>0.)&(ratio<1.)
        roots=self.start-.8*np.log(ratio[proper])
        return sorted(set([self.start,self.end]+[float(t) for t in roots if self.start+1e-12<t<self.end-1e-12]))

    def stress(self,t):
        steady=1.-self.supply
        return steady+(self.stress0-steady)*np.exp(-(t-self.start)/.8)

    def evaluate(self,t,y,auxiliary=True,bulk_override=None):
        self.calls+=1
        if self.calls%5000==0:
            print("implicit progress",self.start,t,self.calls,self.jacs,auxiliary,
                  y[2*self.n:self.core:2].tolist(),flush=True)
        net=self.net;g=self.g;model=self.m.model;n=self.n
        raw=y[:2*n].reshape(n,2)
        fluid=raw.copy()
        fluid[:,0]=np.maximum(fluid[:,0],0.)
        # Extension for Newton iterates only; accepted amounts are unmodified.
        film=y[2*n:self.core].reshape(self.mfilm,2).copy()
        if not auxiliary:
            # Tangent extension of a constrained dry film: keep both amounts
            # exactly zero until the pressure-opening event releases it.
            film[self.dry]=0.
        if np.any(fluid[:,0]!=raw[:,0]) or np.any(film[:,0]<0.): self.extensions+=1
        film[:,0]=np.maximum(film[:,0],0.)
        film[:,1]=np.maximum(film[:,1],0.)
        net.bank[:]=0.;net.bank[self.edges]=film
        net.refresh_storage()
        bulk=fluid-net.held if bulk_override is None else bulk_override
        if np.any(bulk<0.): self.extensions+=1
        free=np.maximum(0.,bulk[:,0])
        net.gamma=self.gamma
        # Smooth zero-native-storage extension for Newton trial states. Check
        # the actual native geometry on every accepted node and observation.
        clear=g.clearance(g.radius(free))
        _,area,mobility=g.apertures(free)
        pressure=self.gamma*law.head(free,net.v0)
        pmodel=pressure/law.physical.PRESSURE_UNIT
        # Local Newton extension only: an out-of-domain film probe must not
        # rescale unrelated film banks. Accepted raw amounts remain untouched
        # and are checked against actual ownership and positivity constraints.
        c=(np.maximum(0.,bulk[:,1])+model.FILM)/(free+model.FILM)
        coverage=law.wetness(free,net.v0)
        mechanical=((self.load>1.-.85*self.stress(t)).astype(float) if self.mechanical_override is None
                    else self.mechanical_override)
        eligible=mechanical+(1.-mechanical)*coverage
        face=g.areas*eligible
        seal=float(model.ref.smoothstep01((self.frame["seal"]-model.ref.S_SEAL)/model.ref.DELTA_S_SEAL))
        drive=.8*face/max(face.sum(),1e-15)*(c-1.-pmodel)
        inlet=np.maximum(drive,0.)
        outlet=-np.minimum(drive,0.)*free/(free+model.FILM)
        leak=(2.*np.clip(-clear/.02,0.,1.)+2.*g.rim*(1.-seal))*free
        bath=inlet-outlet-leak
        ions=.18*np.minimum(face/np.median(g.areas),1.)*(1.-c+1.10*seal*self.supply)-c*leak
        a,b=g.edge.T
        drop=pmodel[a]-pmodel[b]
        up=np.where(drop>=0.,a,b);down=np.where(drop>=0.,b,a)
        rate=(mobility+.08*model.ref.SLIT_CONDUCTANCE_SCALE*g.length/.1)*abs(drop)*eligible[down]*free[up]/(free[up]+model.FILM)
        def transfer(up,down,water,salt):
            return np.column_stack([np.bincount(down,x,minlength=n)-np.bincount(up,x,minlength=n) for x in (water,salt)])
        native=transfer(up,down,rate,c[up]*rate)+np.column_stack((bath,ions))
        pairs,C,pi,h,p,response=net.state(free,clear)
        self.max_port_error=max(self.max_port_error,net.port_error)
        a,b=pairs.T
        drop=pi[a]-pi[b]
        up=np.where(drop>=0.,a,b);down=np.where(drop>=0.,b,a)
        rate=C*abs(drop)
        flow=transfer(up,down,rate,c[up]*rate)
        export=np.maximum(0.,-flow[:,0]);loss=np.maximum(0.,-native[:,0])
        support=export+np.divide(loss*export,loss+export,out=np.zeros(n),where=(loss+export)>0.)
        external=np.column_stack((support,support*c))
        # Continuous limit of the existing implicit-stiffness gap update.
        e=self.edges;ends=g.edge[e]
        self.opening_drive=p[ends].mean(axis=1)-net.load[e]-net.stiffness[e]*h
        velocity=law.donor.prior.CLOCK*(h+law.HC)**3/(3.*law.physical.VISCOSITY*net.length[e]**2)*self.opening_drive
        velocity=np.where((h<=0.)&(velocity<0.),0.,velocity)
        velocity=np.where((h>=net.max_gap[e])&(velocity>0.),0.,velocity)
        if not auxiliary: velocity=np.where(self.dry,0.,velocity)
        change=velocity*net.cross_area[e]
        growing=np.maximum(0.,change)
        closing=np.minimum(0.,change)
        concentration=np.divide(net.bank[e,1],net.bank[e,0],out=np.zeros(self.mfilm),where=net.bank[e,0]>0.)
        weights=.5*(response[ends[:,0]]+response[ends[:,1]])*pi[None,:]
        norm=weights.sum(axis=1)
        weights=np.divide(weights,norm[:,None],out=np.zeros_like(weights),where=norm[:,None]>0.)
        allocation=growing[:,None]*weights
        charge=np.column_stack((allocation.sum(axis=1),allocation@c))
        bank_dot=charge+np.column_stack((closing,closing*concentration))
        withdraw=np.column_stack((allocation.sum(axis=0),(allocation*c).sum(axis=0)))
        owned_dot=native+flow+external+law.engine.sparse.owners(ends,charge,n)-withdraw
        self.bulk_dot=native+flow+external-withdraw-law.engine.sparse.owners(
            ends,np.column_stack((closing,closing*concentration)),n)
        native_source=np.array([bath.sum(),ions.sum()])
        if abs(native.sum(axis=0)-native_source).max()>1e-10: raise ValueError("Native exchange conservation")
        ledger=np.r_[native_source,external.sum(axis=0),growing.sum(),-closing.sum()]
        result=np.zeros(self.size)
        result[:2*n]=owned_dot.ravel();result[2*n:self.core]=bank_dot.ravel()
        result[self.ledger_start:]=ledger
        if auxiliary:
            target=self.lift_target(free)
            result[self.lift_start:self.ledger_start]=(target-y[self.lift_start:self.ledger_start])/RELAXATION
        return result

    def validate_native(self,t,y):
        net=self.net;g=self.g
        net.lift[:]=0.;net.lift[self.support]=np.maximum(0.,y[self.lift_start:self.ledger_start])
        free=np.maximum(0.,y[:2*self.n:2]-net.held[:,0])
        net.engaged=(free[g.edge]>0.).all(axis=1)&net.support&~net.blocked
        net.previous=None
        rec=net.recover(np.maximum(y[:2*self.n:2],0.),t)
        self.max_storage=max(self.max_storage,float(rec[1].sum()))
        if rec[1].sum()>1e-12:
            raise StorageRegimeError(('Accepted native water bridge appeared',t,float(rec[1].sum())))
        return rec

    def lift_target(self,free,side=None,increment=None):
        g=self.g;net=self.net;ix=self.support;ends=g.edge[ix]
        pair=free[ends].copy()
        radii=g.radius(free)[ends].copy()
        pressure=(self.gamma*law.head(free,net.v0)/law.physical.PRESSURE_UNIT)[ends].copy()
        if side is not None:
            other=free+increment
            pair[:,side]=other[ends[:,side]]
            radii[:,side]=g.radius(other)[ends[:,side]]
            pressure[:,side]=(self.gamma*law.head(other,net.v0)/law.physical.PRESSURE_UNIT)[ends[:,side]]
        r2=radii[:,:,None]**2
        reach=r2>net.projected_sq[ix]
        half=np.sqrt(np.maximum(0.,r2-net.projected_sq[ix]))
        d=g.d[ix,:,None]
        lo,hi=np.maximum(0.,d-half),d+half
        lateral=DECAY*(np.exp(-lo/DECAY)-np.exp(-hi/DECAY))*reach
        loaded=np.einsum('ijk,ik->ij',lateral,net.weights[ix])
        force=((pressure-RESISTANCE)*loaded).sum(axis=1)/(2.*net.zone_norm[ix])
        # Same continuous wetness used by the hydraulic ports. The former
        # exact-positive gate amplified unresolved water into finite forces.
        coverage=pair/(pair+net.v0[ends])
        return np.maximum(0.,COMPLIANCE*force)*coverage.prod(axis=1)

    def jacobian(self,t,y):
        self.jacs+=1
        base=self.evaluate(t,y,False)
        matrix=np.empty((self.core,self.core))
        source=np.empty((6,self.core))
        for j in range(self.core):
            perturbed=y.copy()
            h=np.sqrt(np.finfo(float).eps)*max(abs(y[j]),1e-6)
            perturbed[j]+=h
            column=(self.evaluate(t,perturbed,False)-base)/h
            matrix[:,j]=column[:self.core];source[:,j]=column[self.ledger_start:]
        # Native forces depend only on the two endpoint free volumes. Compute
        # their two local derivatives in batches, then chain film ownership.
        self.evaluate(t,y,False)
        free=np.maximum(0.,y[:2*self.n:2]-self.net.held[:,0])
        increment=np.sqrt(np.finfo(float).eps)*np.maximum(abs(free),1e-6)
        target=self.lift_target(free)
        ends=self.g.edge[self.support]
        partial=np.column_stack([(self.lift_target(free,s,increment)-target)/increment[ends[:,s]]/RELAXATION for s in (0,1)])
        partial=coo_matrix((partial.ravel(),(np.repeat(np.arange(len(ends)),2),ends.ravel())),shape=(len(ends),self.n)).tocsc()
        rows=np.r_[np.arange(self.n),np.repeat(self.g.edge[self.edges].ravel(),1)]
        columns=np.r_[2*np.arange(self.n),np.repeat(2*self.n+2*np.arange(self.mfilm),2)]
        values=np.r_[np.ones(self.n),np.full(2*self.mfilm,-.5)]
        ownership=coo_matrix((values,(rows,columns)),shape=(self.n,self.core)).tocsc()
        lower=partial@ownership
        return bmat([[csc_matrix(matrix),None,None],
            [lower,diags(np.full(len(self.support),-1./RELAXATION)),None],
            [csc_matrix(source),None,csc_matrix((6,6))]],format='csc')

    def tolerances(self,factor):
        return np.r_[np.full(2*self.n,1e-10*factor),np.full(2*self.mfilm,1e-13*factor),
                      np.full(len(self.support),1e-9*factor),np.full(6,1e-11*factor)]


def setup(checkpoint=None):
    initialize()
    with (HERE/"common_state.pkl" if checkpoint is None else Path(checkpoint)).open("rb") as file: bundle=pickle.load(file)
    initial=bundle["checkpoint"]
    refs=law.donor.base.load();_,local,model,geo,_=refs
    local.screen.params(model,geo,35.,.8)
    m=law.Motion(.5,1.,refs,True)
    vars(m).update(initial["motion"]["state"])
    vars(m.record).update(initial["motion"]["record"])
    vars(m.registry).update(initial["motion"]["registry"])
    law.persistent.current=m;law.persistent.moving_geo=geo
    return bundle,m,geo,initial["fluid"].copy(),initial["stress"].copy(),geo.Contacts(**deepcopy(initial["g"]))


class Piecewise:
    def __init__(self,results):
        self.results=results
        self.t=np.concatenate([x.t if i==0 else x.t[1:] for i,x in enumerate(results)])
        self.y=np.column_stack([x.y[:,-1] for x in results])
        self.nfev=sum(x.nfev for x in results);self.njev=sum(x.njev for x in results);self.nlu=sum(x.nlu for x in results)
        self.success=all(x.success for x in results)
        self.message="; ".join(x.message for x in results if not x.success)

    def sol(self,times):
        output=np.empty((len(self.y),len(times)))
        for j,t in enumerate(times):
            item=next(x for x in self.results if t<=x.t[-1]+1e-12)
            output[:,j]=item.sol(np.array([t]))[:,0]
        return output


class TriangularPiece:
    def __init__(self,system,start,end,state,method,max_step,factor,events,bulk_state=None):
        indices=np.r_[np.arange(system.core),np.arange(system.ledger_start,system.size)]
        def unpack(z):
            y=state.copy();y[indices]=z
            bank=z[2*system.n:system.core].reshape(system.mfilm,2)
            owned=z[:2*system.n].reshape(system.n,2)+law.engine.sparse.owners(
                system.g.edge[system.edges],bank,system.n)
            y[:2*system.n]=owned.ravel()
            return y
        def fun(t,z):
            out=system.evaluate(start+t,unpack(z),False,z[:2*system.n].reshape(system.n,2))[indices]
            out[:2*system.n]=system.bulk_dot.ravel()
            return out
        def jac(t,z):
            system.jacs+=1;out=fun(t,z);matrix=np.empty((len(z),len(z)))
            for j in range(len(z)):
                h=np.sqrt(np.finfo(float).eps)*max(abs(z[j]),1e-6)
                probe=z.copy();probe[j]+=h
                matrix[:,j]=(fun(t,probe)-out)/h
            return csc_matrix(matrix)
        converted=[]
        for event in events:
            def wrapper(t,z,event=event):
                if getattr(event,'opening',False):
                    system.evaluate(start+t,unpack(z),False,z[:2*system.n].reshape(system.n,2))
                    return float(system.opening_drive[system.dry].max())
                return event(start+t,unpack(z))
            wrapper.direction=event.direction;wrapper.terminal=event.terminal
            converted.append(wrapper)
        initial=state[indices].copy()
        bank=state[2*system.n:system.core].reshape(system.mfilm,2)
        initial[:2*system.n]=(state[:2*system.n]-law.engine.sparse.owners(system.g.edge[system.edges],bank,system.n).ravel()
            if bulk_state is None else bulk_state.ravel())
        core=solve_ivp(fun,(0.,end-start),initial,method=method,rtol=1e-7*factor,
            atol=system.tolerances(factor)[indices],max_step=max_step,jac=jac,
            dense_output=True,events=converted)
        self.core=core;self.unpack=unpack;self.system=system;self.indices=indices
        self.bulk_endpoint=core.y[:2*system.n,-1].reshape(system.n,2).copy()
        self.status=core.status;self.t_events=[start+v for v in core.t_events]
        self.start=start
        self.success=core.success;self.message=core.message
        if not core.success:
            self.t=start+core.t;self.y=unpack(core.y[:,-1])[:,None]
            self.nfev=core.nfev;self.njev=core.njev;self.nlu=core.nlu
            return
        def lifts(t,z):
            free=np.maximum(0.,core.sol(t)[:2*system.n:2])
            return (system.lift_target(free)-z)/RELAXATION
        self.lifts=solve_ivp(lifts,(0.,core.t[-1]),state[system.lift_start:system.ledger_start],
            method='DOP853',rtol=1e-8*factor,atol=1e-10*factor,max_step=.02,dense_output=True)
        self.success=self.success and self.lifts.success
        self.message+='; '+self.lifts.message
        self.t=start+np.unique(np.r_[core.t,self.lifts.t])
        self.y=self.sol(np.array([self.t[-1]]))
        self.nfev=core.nfev+self.lifts.nfev;self.njev=core.njev;self.nlu=core.nlu

    def sol(self,times):
        output=np.repeat(self.system.initial[:,None],len(times),axis=1)
        for j,t in enumerate(times): output[:,j]=self.unpack(self.core.sol(t-self.start))
        output[self.system.lift_start:self.system.ledger_start]=self.lifts.sol(times-self.start)
        return output


def solve(system,method,max_step,factor):
    points=system.switches();state=system.initial
    bulk_state=None
    pieces=[]
    for start,end in zip(points[:-1],points[1:]):
        system.mechanical_override=(system.load>1.-.85*system.stress((start+end)/2.)).astype(float)
        while start<end-1e-12:
            events=[];kinds=[]
            dry_tolerance=10.*system.tolerances(factor)[2*system.n]
            for i in range(system.mfilm):
                ix=2*system.n+2*i
                def empty(t,y,ix=ix): return y[ix]-dry_tolerance
                empty.direction=-1;empty.terminal=True
                events.append(empty);kinds.append(('close',ix))
            if system.dry.any():
                def opening(t,y):
                    system.evaluate(t,y,False)
                    return float(system.opening_drive[system.dry].max())
                opening.direction=1;opening.terminal=True
                opening.opening=True
                events.append(opening);kinds.append(('open',None))
            part=TriangularPiece(system,start,end,state,method,max_step,factor,events,bulk_state)
            pieces.append(part)
            if not part.success: break
            state=part.y[:,-1].copy()
            bulk_state=part.bulk_endpoint.copy()
            if part.status==1:
                changed=False
                for (kind,ix),event in zip(kinds,part.t_events):
                    if len(event):
                        if kind=='open':
                            system.evaluate(part.t[-1],state,False,bulk_state)
                            candidates=np.where(system.dry,system.opening_drive,-np.inf)
                            selected=int(np.argmax(candidates))
                            system.dry[selected]=False;changed=True
                            system.opening_events.append(dict(t=float(part.t[-1]),edge=selected,
                                force_residual=float(candidates[selected])))
                            continue
                        residual=state[ix:ix+2].copy()
                        if abs(residual[0])>dry_tolerance*1.01:
                            raise RuntimeError(('Nonzero amount at film-emptying event',residual.tolist()))
                        system.emptying_events.append(dict(t=float(part.t[-1]),edge=int((ix-2*system.n)/2),
                            residual=residual.tolist()))
                        # Exact dry-boundary event. Residual is roundoff, never
                        # an unreported source; owned amounts are unchanged.
                        state[system.ledger_start+5]+=state[ix]
                        e=(ix-2*system.n)//2
                        for node in system.g.edge[system.edges[e]]: bulk_state[node]+=residual/2.
                        state[ix:ix+2]=0.
                        system.dry[(ix-2*system.n)//2]=True;changed=True
                if part.t[-1]<=start and not changed: raise RuntimeError('Nonadvancing dry event')
                if len(pieces)>10000: raise RuntimeError('Nonterminating film active-set events')
                start=part.t[-1]
            else: break
    system.mechanical_override=None
    answer=Piecewise(pieces)
    answer.bulk_endpoint=pieces[-1].bulk_endpoint.copy()
    return answer


def run(job):
    method,max_step,factor,end=job
    tag=f"{method}-{max_step:g}-{factor:g}-{end:g}"
    folder=HERE/tag;folder.mkdir(parents=True,exist_ok=True)
    bundle,m,geo,fluid,stress,g=setup()
    start_total=fluid.sum(axis=0)
    source0=m.native_budget.copy()+m.injected.copy()
    loss=np.zeros(2);crossings=0
    allocator=law.persistent.Remap(m.model.remap,geo,lambda:True,law.donor.base.MARGIN,lambda:m.net.age)
    samples=[];stats=[];wet,links=set(),set()
    begin=time.monotonic()
    with patch.object(law.persistent.moving.solver.base.EdgeNetwork,"solve_group",law.persistent.moving.volume_constraint):
        for k,frame in enumerate(bundle["frames"]):
            if frame["t"]>=end: break
            system=System(m,g,fluid,stress,frame)
            print("interval start",tag,system.start,"dimension",system.size,"mechanical events",len(system.switches())-2,flush=True)
            sol=solve(system,method,max_step,factor)
            if not sol.success: raise RuntimeError(sol.message)
            times=sorted(set(sol.t.tolist())|set(np.round(np.arange(round(system.start/.005),round(system.end/.005)+1)*.005,9)))
            arrays=sol.sol(times)
            minimum_raw=float(arrays[:2*system.n:2].min())
            minimum_bank=float(arrays[2*system.n:system.core:2].min()) if system.mfilm else 0.
            minimum_salt=float(arrays[1:2*system.n:2].min())
            minimum_bank_salt=float(arrays[2*system.n+1:system.core:2].min()) if system.mfilm else 0.
            if minimum_raw < -1e-9*factor or minimum_bank < -1e-12*factor:
                raise RuntimeError(("Accepted positivity failed",minimum_raw,minimum_bank))
            if minimum_salt < -1e-9*factor or minimum_bank_salt < -1e-12*factor:
                raise RuntimeError(("Accepted salt positivity failed",minimum_salt,minimum_bank_salt))
            rows=[];minimum_bulk=np.full(2,np.inf)
            fixed=[];fixed_times=[];fixed_bank=[];fixed_lifts=[];fixed_ledgers=[]
            for j,t in enumerate(times):
                y=arrays[:,j]
                system.evaluate(t,y,True)
                raw_owned=y[:2*system.n].reshape(system.n,2)
                raw_film=y[2*system.n:system.core].reshape(system.mfilm,2)
                raw_bulk=raw_owned-law.engine.sparse.owners(g.edge[system.edges],raw_film,system.n)
                minimum_bulk=np.minimum(minimum_bulk,raw_bulk.min(axis=0))
                rec=system.validate_native(t,y)
                free,_,clear,*_=rec
                row=m.record.individual(g,float(t),y[:2*system.n:2],free,clear,free>=.001)
                rows.append(row)
                crossings=max(crossings,int(((free>=.001)&(clear<=0.)).sum()))
                if abs(t/.005-round(t/.005))<1e-7:
                    fixed.append(y[:2*system.n].reshape(system.n,2));fixed_times.append(t)
                    fixed_bank.append(y[2*system.n:system.core].reshape(system.mfilm,2))
                    fixed_lifts.append(y[system.lift_start:system.ledger_start])
                    fixed_ledgers.append(y[system.ledger_start:])
            last=sol.y[:,-1]
            system.evaluate(system.end,last,True)
            system.validate_native(system.end,last)
            fluid=last[:2*system.n].reshape(system.n,2).copy()
            stress=system.stress(system.end)
            ledger=last[system.ledger_start:]
            m.native_budget+=ledger[:2];m.injected+=ledger[2:4]
            m.charged+=ledger[4];m.released+=ledger[5]
            net=system.net
            net.age=system.end
            m.modes,m.blocked=net.export()
            m.cached_free=net.last_free
            np.savez_compressed(folder/f"interval-{k:02d}.npz",time=fixed_times,fluid=fixed,
                 film=fixed_bank,pairs=np.asarray(g.pairs),film_keys=np.asarray([net.keys[e] for e in system.edges]),
                 lifts=fixed_lifts,ledgers=fixed_ledgers,lift_keys=np.asarray([net.keys[e] for e in system.support]),
                 endpoint=last,initial=system.initial)
            stats.append(dict(start=system.start,end=system.end,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,
                calls=system.calls,jacobians=system.jacs,accepted_steps=len(sol.t)-1,
                min_step=float(np.diff(sol.t).min()),max_step=float(np.diff(sol.t).max()),
                newton_extensions=system.extensions,native_storage_max=system.max_storage,
                mechanical_switches=system.switches()[1:-1],
                emptying_events=system.emptying_events,
                opening_events=system.opening_events,
                minimum_water=minimum_raw,minimum_film_water=minimum_bank,maximum_port_error=system.max_port_error))
            stats[-1].update(minimum_salt=minimum_salt,minimum_film_salt=minimum_bank_salt)
            stats[-1]['minimum_bulk']=minimum_bulk.tolist()
            if (minimum_bulk < -1e-9*factor).any():
                raise RuntimeError(('Accepted negative free reservoir',minimum_bulk.tolist()))
            samples.extend(rows)
            m.registry.advect(frame["transform"])
            m.bounds=frame["next_normals"],frame["next_offsets"]
            dest=geo.Contacts(**deepcopy(frame["destination"]))
            fluid,missing=allocator(g,dest,fluid);loss+=missing
            stress=stress[cdist(dest.xyz,g.xyz).argmin(axis=1)]
            g=dest
            report,wet,links=common.readout_call(m,g,fluid,frame,wet,links)
            crossings=max(crossings,report["crossing"])
            samples.append(m.record.individual(g,system.end,fluid[:,0],m.net.last_free,m.net.last_clear,m.net.last_free>=.001))
            print(tag,system.end,samples[-1]["share"],len(sol.t)-1,round(time.monotonic()-begin,1),flush=True)
    balance=fluid.sum(axis=0)+loss-start_total-(m.native_budget+m.injected-source0)
    np.testing.assert_allclose(balance,0.,rtol=0.,atol=1e-9)
    film_error=m.charged-m.released-m.net.inventory
    if abs(film_error)>1e-10: raise RuntimeError(("Film ledger",film_error))
    target=samples[0]["label"]
    gate=not crossings and not m.record.failures and all(r["share"]>=.8 and r["label"]==target and r["clearance"]>=.01 for r in samples)
    common.write(folder/"summary.json",dict(method=method,max_step=max_step,factor=factor,end=end,
        complete=True,qualified=bool(gate),minimum_share=min(r["share"] for r in samples),final=samples[-1],
        samples=samples,stats=stats,fluid=fluid.tolist(),pairs=g.pairs,
        persistent_events=m.registry.events,balance_error=balance.tolist(),film_error=film_error,
        crossings=crossings,native_rejections=len(m.record.failures),
        checkpoint_sha256=common.digest(HERE/"common_state.pkl"),elapsed=time.monotonic()-begin))
    summary=json.loads((folder/'summary.json').read_text())
    summary['runner_sha256']=RUN_SHA
    common.write(folder/'summary.json',summary)
    print("completed",tag,gate,min(r["share"] for r in samples),flush=True)


if __name__=="__main__":
    parser=ArgumentParser();parser.add_argument("action",choices=("pilot","run"));parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    jobs=[("BDF",.005,1.,43.5)] if args.action=="pilot" else [("BDF",h,f,48.) for h,f in ((.01,1.),(.005,1.),(.0025,1.),(.005,.1))]
    with ProcessPoolExecutor(max_workers=args.workers) as pool: list(pool.map(run,jobs))
