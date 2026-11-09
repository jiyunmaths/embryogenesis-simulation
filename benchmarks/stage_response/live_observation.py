"""Conditional observation operators, not a calibrated GRN-to-reporter map."""
import numpy as np


def mean_fluorescence(amount, nuclear_volume, gain, background=0.):
    q,v,g,b=np.broadcast_arrays(*[np.asarray(x,dtype=float) for x in [amount,nuclear_volume,gain,background]])
    if not all(np.isfinite(x).all() for x in [q,v,g,b]) or np.any(q<0) or np.any(v<=0) or np.any(g<=0) or np.any(b<0):
        raise ValueError('Require finite nonnegative amount/background and positive volume/gain')
    return b+g*q/v


def relative_forecast(state, reference_state, baseline, background_fraction=0.):
    x,x0,B,q=np.broadcast_arrays(*[np.asarray(v,dtype=float) for v in [state,reference_state,baseline,background_fraction]])
    if not all(np.isfinite(v).all() for v in [x,x0,B,q]) or np.any(x<0) or np.any(x0<=0) or np.any(B<=0) or np.any(q<0) or np.any(q>=1):
        raise ValueError('Invalid state, reference, baseline or background fraction')
    return B*(q+(1-q)*x/x0)


def partition_nuclear_pool(amount, volume, amount_fraction, volume_fraction):
    values=np.asarray([amount,volume,amount_fraction,volume_fraction],dtype=float)
    if not np.isfinite(values).all() or amount<0 or volume<=0 or not 0<amount_fraction<1 or not 0<volume_fraction<1:
        raise ValueError('Invalid two-daughter partition')
    return (amount*np.array([amount_fraction,1-amount_fraction]),
            volume*np.array([volume_fraction,1-volume_fraction]))
