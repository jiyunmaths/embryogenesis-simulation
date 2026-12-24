"""Regulatory accounting on the qualified confined moving-contact preparation.

The geometry remains the held fixed-volume four-cell power partition, with one
explicit medium pool. This adds no free-cell mechanics or physical division.
The old physical state/material law/clock remain untouched; new counters make
regeneration and GN window observations explicit during moving contacts.
"""
from __future__ import annotations

from dataclasses import replace
import numpy as np
from scipy.integrate import BDF, Radau

from .contact_coupling import ContactCoupler, ContactCouplingError


def tracking_slices(n):
    """Positions within budgets: held ligand totals, gene amounts, GN integrals."""
    return dict(ligand=slice(0,2),production=slice(2,2+3*n),
                degradation=slice(2+3*n,2+6*n),quad=slice(2+6*n,2+8*n))


def dilution_adjusted_rates(rates,concentrations,capacities,capacity_rates):
    """Concentration balance for amount-valued G/N/R; ERK is an activity fraction.

    Production uses fixed target capacities, so its capacity_rates are zero.
    This explicit formula is qualified on variable-capacity manufactured tests;
    it does not silently add growth to the fixed-volume bridge.
    """
    x=np.asarray(concentrations);V=np.asarray(capacities);dV=np.asarray(capacity_rates)
    if x.ndim!=2 or x.shape[1]!=4 or V.shape!=(len(x),) or dV.shape!=V.shape or np.any(V<=0):
        raise ValueError('Aligned GNRE, positive capacities and capacity rates required')
    out=np.asarray(rates,dtype=float).copy()
    if out.shape!=x.shape:raise ValueError('One rate per intracellular coordinate required')
    out[:,:3]-=dV[:,None]/V[:,None]*x[:,:3]
    return out


class IdentityContactCoupler(ContactCoupler):
    """Held contact/material mechanics with extra conservative gene accounting."""
    def initial_state(self,chemicals,budgets=None,polarity=None):
        size=2+8*self.n_cells
        extended=np.zeros(size) if budgets is None else np.asarray(budgets,float).copy()
        if extended.shape!=(size,) or not np.isfinite(extended).all():
            raise ValueError('Ligand totals and all gene/window counters required')
        state=super().initial_state(chemicals,extended[:2],polarity)
        self.initial_tracking_budgets=extended.copy()
        self.initial_gene_amounts=self.chemistry.capacities[:self.n_cells,None]*state.chemicals[:4*self.n_cells].reshape(self.n_cells,4)[:,:3]
        return replace(state,budgets=extended)

    def tracking_residual(self,physical,budgets):
        n=self.n_cells;s=tracking_slices(n);V=self.chemistry.capacities[:n]
        x=np.asarray(physical)[:4*n].reshape(n,4)
        delta=np.asarray(budgets)-self.initial_tracking_budgets
        P=delta[s['production']].reshape(n,3);D=delta[s['degradation']].reshape(n,3)
        residual=V[:,None]*x[:,:3]-self.initial_gene_amounts-P+D
        scale=np.maximum.reduce([np.abs(self.initial_gene_amounts),np.abs(P),np.abs(D),np.full_like(P,1e-300)])
        return float(np.max(np.abs(residual)/scale))

    def augmented_identity_rhs(self,time,state,conductances):
        nv=self.chemistry.n_variables;n=self.n_cells
        held=np.asarray(state)[:nv+2]
        first=self.chemistry.augmented_rhs(time,held,conductances)
        x=np.asarray(state)[:4*n].reshape(n,4);V=self.chemistry.capacities[:n]
        k=np.array([self.chemistry.parameters[key] for key in ('kdg','kdn','kdfr')])
        loss=x[:,:3]*k
        production=first[:4*n].reshape(n,4)[:,:3]+loss
        return np.r_[first,(V[:,None]*production).ravel(),(V[:,None]*loss).ravel(),x[:,:2].ravel()]

    def augmented_identity_jacobian(self,time,state,conductances):
        nv=self.chemistry.n_variables;n=self.n_cells;size=nv+2+8*n
        J=np.zeros((size,size));base=self.chemistry.augmented_jacobian(time,np.asarray(state)[:nv+2],conductances)
        J[:nv+2,:nv+2]=base
        V=self.chemistry.capacities[:n]
        for cell in range(n):
            for gene,key in enumerate(('kdg','kdn','kdfr')):
                row=nv+2+3*cell+gene
                J[row,:nv]=V[cell]*base[4*cell+gene,:nv]
                J[row,4*cell+gene]+=V[cell]*self.chemistry.parameters[key]
                J[nv+2+3*n+3*cell+gene,4*cell+gene]=V[cell]*self.chemistry.parameters[key]
            for gene in range(2):J[nv+2+6*n+2*cell+gene,4*cell+gene]=1.
        return J

    def observe(self,state):
        result=super().observe(replace(state,budgets=state.budgets[:2]))
        result['gene_budget_residual']=self.tracking_residual(state.chemicals,state.budgets)
        return result

    def _chemical_step(self,state,duration,before,after,end_tau=None):
        initial=np.r_[state.chemicals,state.budgets];nv=self.chemistry.n_variables
        end_tau=state.tau+duration if end_tau is None else float(end_tau)
        requested=self.chemical_sample_times[(self.chemical_sample_times>state.tau)&(self.chemical_sample_times<=end_tau)]
        times=[state.tau];values=[initial.copy()];sample_times=[];sample_values=[];si=0
        if state.tau==0 and np.any(self.chemical_sample_times==0):
            sample_times.append(0.);sample_values.append(initial.copy())
        def conductances(tau):
            if self.fixed_chemical_contacts:return self.permeability*self._initial_areas
            fraction=np.clip((tau-state.tau)/(end_tau-state.tau),0.,1.)
            return self.permeability*((1-fraction)*before['areas']+fraction*after['areas'])
        solver=None
        try:
            cls={'BDF':BDF,'Radau':Radau}[self.chemical_method]
            solver=cls(lambda t,y:self.augmented_identity_rhs(t,y,conductances),state.tau,initial,end_tau,
                jac=lambda t,y:self.augmented_identity_jacobian(t,y,conductances),rtol=self.chemical_rtol,
                atol=self.chemical_atol,max_step=self.chemical_max_step)
            while solver.status=='running':
                if len(times)>50000:raise FloatingPointError('Chemical accepted-step budget exhausted')
                message=solver.step()
                if solver.status=='failed':raise FloatingPointError(message or 'Chemical solver failed')
                times.append(float(solver.t));values.append(solver.y.copy());dense=solver.dense_output()
                while si<len(requested) and requested[si]<=solver.t:
                    sample_times.append(float(requested[si]));sample_values.append(dense(requested[si]));si+=1
        except Exception as exc:
            raise ContactCouplingError(str(exc),dict(stage='identity_chemistry',chemical_internal_times=np.asarray(times),chemical_internal_states=np.asarray(values))) from exc
        values=np.asarray(values);samples=np.asarray(sample_values).reshape((-1,len(initial)))
        checked=np.vstack((values,samples));bounds=self.chemistry.upper_bounds
        violation=float(max(0.,np.max(-checked[:,:nv]/bounds),np.max(checked[:,:nv]/bounds-1)))
        ligand=max(self.chemistry.budget_residual(y[:nv],y[nv:nv+2]-self._initial_budgets,self._initial_chemicals) for y in checked)
        gene=max(self.tracking_residual(y[:nv],y[nv:]) for y in checked)
        record=dict(chemical_internal_times=np.asarray(times),chemical_internal_states=values,
                    chemical_sample_times=np.asarray(sample_times),chemical_sample_states=samples,
                    chemical_nfev=solver.nfev,chemical_njev=solver.njev,chemical_nlu=solver.nlu,
                    chemical_physical_box_violation=violation,chemical_budget_residual=ligand,
                    gene_budget_residual=gene)
        if not np.isfinite(checked).all() or violation>1e-12 or ligand>1e-9 or gene>1e-9:
            raise ContactCouplingError('Identity chemical physical/budget guard failed',dict(stage='identity_chemical_guard',**record))
        return values[-1,:nv],values[-1,nv:],record
