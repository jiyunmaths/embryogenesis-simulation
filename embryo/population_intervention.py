"""Explicit cell removal from a shared ligand pool; fixed survivor attributes."""
from __future__ import annotations
import numpy as np
from .formation_assay import activity_bands
from .network_formation import require


def removal_map(preparation_state,bounds,arm):
    y=np.asarray(preparation_state);n=(len(y)-3)//4
    require(len(y)==4*n+3 and n>=4 and np.isfinite(y).all(),'Invalid augmented shared state')
    codes=activity_bands(y[:4*n].reshape(n,4)[:,:2]/np.asarray(bounds)[:2]);high=np.flatnonzero(codes==0);coactive=np.flatnonzero(codes==2)
    require(arm in ['remove_N','remove_coactive','untouched'],'Unknown removal')
    require(len(coactive)>=len(high),'Cannot match N removal with equal-number coactive removal')
    removed=high if arm=='remove_N' else coactive[:len(high)] if arm=='remove_coactive' else np.array([],dtype=int)
    keep=np.setdiff1d(np.arange(n),removed);require(len(keep)>=4,'At least four survivors required by the current wrapper')
    return dict(keep=keep,removed=removed,original_codes=codes,original_N_count=len(high),eligible=len(high)>0)


def resize_shared_state(preparation_state,weights,mapping,retain_cue):
    y=np.asarray(preparation_state);n=(len(y)-3)//4;w=np.asarray(weights);keep=np.asarray(mapping['keep']);removed=np.asarray(mapping['removed'])
    require(w.shape==(n,) and np.isfinite(w).all() and np.all(w>0),'Invalid original gains')
    require(np.array_equal(np.sort(np.r_[keep,removed]),np.arange(n)) and len(np.unique(keep))==len(keep),'Invalid survivor partition')
    new=np.r_[y[:4*n].reshape(n,4)[keep].ravel(),y[4*n],y[-2:]]
    active=w[keep].copy() if retain_cue else np.ones(len(keep))
    return dict(state=new,active_weights=active,original_ids=keep.copy(),removed_ids=removed.copy(),removed_ligand_amount=float(len(removed)*y[4*n]),initial_codes=mapping['original_codes'][keep].copy(),original_N_count=int(mapping['original_N_count']),eligible=bool(mapping['eligible']))


def response_readout(times,states,ids,initial_codes,original_N_count,bounds,late_begin=280.):
    times=np.asarray(times);y=np.asarray(states);ids=np.asarray(ids);n=len(ids);late=times>=late_begin
    require(late.any() and y.shape[1]==4*n+3,'Missing late shared-pool readout')
    physical=y[:,:4*n].reshape(len(y),n,4);gn=physical[...,:2]/np.asarray(bounds)[:2];codes=activity_bands(gn);stable_N=np.all(codes[late]==0,axis=0);new_N=stable_N&(np.asarray(initial_codes)!=0);lost_N=(np.asarray(initial_codes)==0)&~stable_N
    counts=np.stack([(codes==k).sum(1) for k in range(4)],1);r=int(original_N_count);target=n*r/16;initial_N=int(np.count_nonzero(np.asarray(initial_codes)==0));final_N=int(stable_N.sum())
    ranges=np.ptp(gn,axis=1);center=gn-gn.mean(axis=1,keepdims=True);cov=np.mean(center[...,0]*center[...,1],axis=1)
    return dict(final_GNRE=physical[-1].tolist(),final_ligand=float(y[-1,4*n]),final_band_codes=codes[-1].tolist(),final_band_counts=counts[-1].tolist(),late_minimum_band_counts=counts[late].min(0).tolist(),late_maximum_band_counts=counts[late].max(0).tolist(),late_band_stable_cells=np.all(codes[late]==codes[-1],axis=0).tolist(),
        stable_N_ids=ids[stable_N].tolist(),new_N_ids=ids[new_N].tolist(),lost_N_ids=ids[lost_N].tolist(),new_N_count=int(new_N.sum()),lost_N_count=int(lost_N.sum()),stable_N_count=final_N,
        original_N_count=r,initial_N_count=initial_N,original_N_fraction=r/16,initial_N_fraction=initial_N/n,final_stable_N_fraction=final_N/n,
        target_N_count=target,initial_fraction_error=abs(initial_N/n-r/16),final_fraction_error=abs(final_N/n-r/16),nearest_count_restored=bool(r>0 and abs(final_N-target)<=.5+1e-12),
        opposing_contrast=bool(np.all((ranges[late]>.001).all(1)&(cov[late]<0))))
