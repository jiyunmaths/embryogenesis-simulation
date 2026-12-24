"""Algebraically identical candidate with cancellation-resistant local potential."""
import numpy as np
from . import interface_contact_reference as baseline
from . import junction_ternary as ternary


def potential(u):
    """Original g and dg, expanded about the largest component's pure vertex.

    No simplex substitution: the identity and partial derivatives hold off the
    simplex too. Choosing a chart changes arithmetic, not the polynomial.
    """
    index=np.argmax(u,axis=0)
    dominant=np.take_along_axis(u,index[None],axis=0)[0]
    remainder=u.copy()
    np.put_along_axis(remainder,index[None],0.,axis=0)
    r2=np.sum(remainder*remainder,axis=0);r3=np.sum(remainder**3,axis=0)
    z=dominant-1
    value=.5*z*z+(2/3)*z**3+.25*z**4+.5*dominant**2*r2+.25*r2*r2-r3/3
    derivative=u*(dominant**2+r2-u)
    np.put_along_axis(derivative,index[None],(dominant*(z+z*z+r2))[None],axis=0)
    return value,derivative


def energy_force(u,sigma,dx,delta,strength=1.):
    c,dc=baseline.coefficient(u,sigma);g,dg=potential(u)
    force=3/delta*(dc*g+c*dg)
    energy=float(np.sum(3/delta*c*g))
    for axis in range(1,u.ndim):
        left=[slice(None)]*u.ndim;right=left.copy()
        left[axis]=slice(None,-1);right[axis]=slice(1,None)
        left,right=tuple(left),tuple(right)
        difference=u[right]-u[left];mid=.5*(u[left]+u[right])
        cm,dcm=baseline.coefficient(mid,sigma)
        square=np.sum(difference**2,axis=0)/dx**2
        energy+=float(np.sum(1.5*delta*cm*square))
        common=.75*delta*dcm*square
        flux=3*delta*cm*difference/dx**2
        force[left]+=common-flux;force[right]+=common+flux
    added,derivative=ternary.correction(u,sigma,dx,delta,strength)
    return energy*dx**(u.ndim-1)+added,force+derivative
