"""Steady three-dimensional Stokes flow in a face-aligned pocket/channel fixture."""
from itertools import product

import numpy as np
from scipy import sparse
from scipy.sparse import linalg as sla


def geometry(n, kind):
    if n % 8:
        raise ValueError('Use a grid aligned to the eighth-unit wall coordinates')
    straight = kind.startswith('duct_')
    aperture = .5 if kind in ('wide', 'duct_wide') else .25
    if straight:
        length = .75
        box = np.array([length, .5, aperture])
    else:
        length = 1.5
        box = np.array([length, 1.125, .75])
    shape = tuple((n*box).astype(int)+3)
    x,y,z = np.ogrid[tuple(slice(0,s) for s in shape)]
    x,y,z = ((a-.5)/n for a in (x,y,z))
    if straight:
        fluid = (x>0)&(x<length)&(y>0)&(y<.5)&(z>0)&(z<aperture)
    else:
        chamber = ((x>0)&(x<.375) | (x>1.125)&(x<1.5)) & (y>0)&(y<.75)&(z>0)&(z<.75)
        slit = (x>.375)&(x<1.125)&(y>.125)&(y<.625)&(abs(z-.375)<aperture/2)
        if kind == 'plug':
            slit = slit & ((x<.625)|(x>.875))
        branch = (x>.125)&(x<.375)&(y>.75)&(y<1.125)&(z>.25)&(z<.5)
        fluid = chamber | slit | branch
    return fluid, length, straight


def straight_reference(height):
    """Integral of the odd sine-series solution of the cross-sectional Poisson problem."""
    k = np.arange(1,1000,2,dtype=float)
    m, n = k[:,None], k[None,:]
    width, length = .5, .75
    return 64*width*height/(np.pi**6*length)*np.sum(
        1/(m**2*n**2*((m/width)**2+(n/height)**2)))


def solve_field(n, kind, vent_open, keep_fields=False):
    fluid, length, straight = geometry(n,kind)
    cells = np.argwhere(fluid)
    nc = len(cells)
    h = 1./n
    directions = np.eye(3,dtype=int)
    rows, columns, weights = [], [], []
    div_rows, div_cols, div_data = [], [], []
    load_ids, load_ports, load_signs = [], [], []
    face_coords, offsets = [], []
    cursor = 0

    def stiffness(a,b,k):
        # Negative indices are prescribed zero velocities at walls.
        for one, other in ((a,b),(b,a)):
            live = one>=0
            rows.append(one[live])
            columns.append(one[live])
            weights.append(np.full(live.sum(), k))
            live &= other>=0
            rows.append(one[live])
            columns.append(other[live])
            weights.append(np.full(live.sum(),-k))

    for axis,e in enumerate(directions):
        interior = fluid & np.roll(fluid,1,axis=axis)
        port = np.full(fluid.shape,-1,dtype=np.int8)
        if axis==0:
            port[1,:,:] = np.where(fluid[1,:,:],0,-1)
            right = round(length*n)+1
            port[right,:,:] = np.where(fluid[right-1,:,:],1,-1)
        if axis==1 and vent_open and not straight:
            top=round(1.125*n)+1
            port[:,top,:]=np.where(fluid[:,top-1,:],2,-1)
        faces = np.argwhere(interior | (port>=0))
        idx = np.full(fluid.shape,-1,dtype=np.int32)
        idx[tuple(faces.T)] = np.arange(cursor,cursor+len(faces))
        offsets.append(cursor)
        face_coords.append(faces)
        cursor += len(faces)
        labels = port[tuple(faces.T)]
        at_port=labels>=0
        load_ids.append(idx[tuple(faces[at_port].T)])
        load_ports.append(labels[at_port])
        load_signs.append(np.where(labels[at_port]==0,-h*h,h*h))
        lo, hi = (idx[tuple((cells+side*e).T)] for side in (0,1))
        stiffness(lo,hi,h)
        for side, ori in ((lo,-1),(hi,1)):
            live=side>=0
            div_rows.append(np.flatnonzero(live))
            div_cols.append(side[live])
            div_data.append(np.full(live.sum(),ori*h*h))
        # Half a face dual volume belongs to each incident pressure cell.
        # Across a solid tangential wall the velocity falls to zero in h/2.
        for longitudinal, t in product((0,1),range(3)):
            if t==axis:
                continue
            d=directions[t]
            face=cells+longitudinal*e
            ids=idx[tuple(face.T)]
            plus=fluid[tuple((cells+d).T)]
            stiffness(ids[plus],idx[tuple((face[plus]+d).T)],h/2)
            for sign in (-1,1):
                wall=~fluid[tuple((cells+sign*d).T)]
                fixed=ids[wall]
                stiffness(fixed,np.full_like(fixed,-1),h)
    def matrix(r,c,v,shape):
        return sparse.coo_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),
                                 shape=shape).tocsr()
    a=matrix(rows,columns,weights,(cursor,cursor))
    b=matrix(div_rows,div_cols,div_data,(nc,cursor))
    nports=3 if vent_open and not straight else 2
    ports=matrix(load_ids,load_ports,load_signs,(cursor,nports))
    forces=-ports.toarray()
    lu=sla.splu(a.tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0)
    bt=b.T.tocsr()
    schur=sla.LinearOperator((nc,nc), matvec=lambda p:b@lu.solve(bt@p))
    pressures=[]
    for f in forces.T:
        rhs=-b@lu.solve(f)
        p,code=sla.cg(schur,rhs,rtol=1e-13,atol=1e-17,maxiter=2500)
        if code:
            raise RuntimeError(f'Pressure solve failed on {kind}, n={n}, status {code}')
        pressures.append(p)
    pressures=np.column_stack(pressures)
    velocity=lu.solve(np.asfortranarray(forces+bt@pressures))
    outward=ports.T@velocity
    xfaces=face_coords[0]
    section=np.flatnonzero(xfaces[:,0]==1+round(n*length/2))
    central=velocity[section].sum(axis=0)*h*h
    power=velocity.T@(a@velocity)
    scale=max(abs(outward).max(),1e-12)
    max_abs=lambda v: float(np.max(abs(v)))
    metrics=dict(
        incompressibility=max_abs(b@velocity)/scale,
        total_flux=max_abs(outward.sum(axis=0))/scale,
        reciprocity=max_abs(outward-outward.T)/scale,
        energy=max_abs(power+outward)/scale,
        pressure_shift_flux=max_abs(outward.sum(axis=1))/scale,
        # In a fully plugged, sealed fixture every flow is zero under each port load.
        pressure_shift_velocity=max_abs(velocity.sum(axis=1))*h*h/scale,
        cut_right_agreement=max_abs(central-outward[1])/scale,
    )
    result=dict(n=n, kind=kind, vent_open=vent_open, fluid_cells=nc, velocity_unknowns=cursor,
                area=len(section)*h*h, port_outward=outward, cut=central,
                residuals=metrics, maximum_absolute_face_flux=max_abs(velocity)*h*h,
                absolute_residuals=dict(
                    incompressibility=max_abs(b@velocity),total_flux=max_abs(outward.sum(axis=0)),
                    reciprocity=max_abs(outward-outward.T),energy=max_abs(power+outward),
                    pressure_shift_flux=max_abs(outward.sum(axis=1)),
                    pressure_shift_velocity=max_abs(velocity.sum(axis=1))*h*h,
                    cut_right_agreement=max_abs(central-outward[1])))
    fields={}
    if keep_fields:
        fields=dict(grid=np.array(n),cells=cells,pressure_basis=pressures,velocity_basis=velocity,
                    offsets=np.array(offsets),fluid_shape=fluid.shape,
                    **{f'faces_{i}':v for i,v in enumerate(face_coords)})
    return result,fields
