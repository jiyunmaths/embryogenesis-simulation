"""Conforming 3D surface readout of the shared-cell hydraulic fixture."""
from pathlib import Path

import numpy as np

from benchmarks.blastocyst_coupled_pockets import BASE_VOLUME
from benchmarks.blastocyst_pressurized_doublet import aperture
from embryo.vertex_doublet import _closed_oriented, signed_volume_gradient

PRISM_HEIGHT = 2.4
OUTER_RADIUS = 5.1
LENS_AT = 1.35
ANGLES = 2*np.pi*np.arange(3)/3
RAYS = np.column_stack((np.cos(ANGLES),np.sin(ANGLES),np.zeros(3)))
UP = np.array([0.,0.,1.])


def surface(polygon, normal, subdivisions, rings, cap=None):
    """Tile each face with an exact polygon rim and optional curved disk."""
    frac = np.arange(subdivisions)[:,None]/subdivisions
    border = np.concatenate([a+(b-a)*frac for a,b in zip(polygon,np.roll(polygon,-1,axis=0))])
    count = len(border)
    points = [border]
    faces = []
    rim = np.arange(count)

    def tile(inner):
        nonlocal rim
        rn, en = np.roll(rim,-1), np.roll(inner,-1)
        faces.extend([np.column_stack((rim,inner,en)),np.column_stack((rim,en,rn))])
        rim = inner

    if cap is None:
        center = polygon.mean(axis=0)
        height = 0.
    else:
        center,radius,height = cap
        direction = border-center
        direction /= np.linalg.norm(direction,axis=1)[:,None]
        for i,r in enumerate(np.linspace(radius,0,rings+1)[:-1],start=1):
            displacement = float(aperture(r,radius,abs(height))/2)*np.sign(height) if height else 0.
            points.append(center+r*direction+displacement*normal)
            tile(np.arange(count)+(i*count))
    apex=sum(len(x) for x in points)
    points.append((center+height*normal)[None,:])
    faces.append(np.column_stack((rim,np.full(count,apex),np.roll(rim,-1))))
    vertices=np.vstack(points)
    faces=np.vstack(faces)
    q=vertices[faces]
    flip = (np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0])@normal)<0
    faces[flip]=faces[flip,::-1]
    return vertices,faces


def prism_cell(i,b,d,h,support,n,rings):
    j=(i+1)%3
    base=np.array([np.zeros(3), RAYS[i]*OUTER_RADIUS, RAYS[j]*OUTER_RADIUS])
    top=base+UP*PRISM_HEIGHT
    side_lengths=np.linalg.norm(base-np.roll(base,-1,axis=0),axis=1)
    incenter=(np.roll(side_lengths,-1) @ top)/side_lengths.sum()
    outer_area=np.linalg.norm(np.cross(base[1],base[2]))/2
    r_in=2*outer_area/side_lengths.sum()
    if support>=r_in:
        raise ValueError('Exterior cap intersects the boundary of its support')
    vertices,faces=[],[]
    lens_volumes={}
    lens_clearance=[]
    lens_bounds={}
    for idx,(start,end) in enumerate(zip(base,np.roll(base,-1,axis=0))):
        wall=np.array([start,end,end+UP*PRISM_HEIGHT,start+UP*PRISM_HEIGHT])
        normal=np.cross(end-start,UP)
        normal/=np.linalg.norm(normal)
        cap=None
        if idx!=1:
            pocket=i if idx==0 else j
            center=RAYS[pocket]*LENS_AT+UP*(PRISM_HEIGHT/2)
            cap=(center,b[pocket],-d[pocket])
            lens_bounds[pocket]=(center,np.hypot(b[pocket],d[pocket]))
            flat,tri=surface(wall,normal,n,rings,(center,b[pocket],0.))
            curved,_=surface(wall,normal,n,rings,cap)
            lens_volumes[pocket]=signed_volume_gradient(flat,tri)[0]-signed_volume_gradient(curved,tri)[0]
            for other,(p,q) in enumerate(zip(base,np.roll(base,-1,axis=0))):
                if other==idx:
                    continue
                outward=np.cross(q-p,UP)
                outward/=np.linalg.norm(outward)
                # Bound the entire spherical indentation by a disk times a depth interval.
                cos=outward@normal
                bound=(center-p)@outward+b[pocket]*np.sqrt(max(0.,1-cos*cos))+max(0.,-cos)*d[pocket]
                lens_clearance.append(-bound)
            lens_clearance.append(PRISM_HEIGHT/2-b[pocket])
        v,f=surface(wall,normal,n,rings,cap)
        faces.append(f+sum(map(len,vertices)))
        vertices.append(v)
    for poly,normal,cap in [(base,-UP,None),(top,UP,(incenter,support,h[i]))]:
        v,f=surface(poly,normal,n,rings,cap)
        faces.append(f+sum(map(len,vertices)))
        vertices.append(v)
    f=np.vstack(faces)
    v=np.vstack(vertices)
    _,keep,inverse=np.unique(v.round(12),axis=0,return_index=True,return_inverse=True)
    xyz=v[keep]
    faces=inverse[f]
    if len(lens_bounds)!=2 or min(lens_clearance)<=0:
        raise ValueError('Indentation touches an unintended exterior or cell face')
    (x,r),(y,s)=lens_bounds.values()
    clearance=np.linalg.norm(x-y)-r-s
    if clearance<=0:
        raise ValueError('Independence of the two indentations cannot be certified')
    return xyz,faces,lens_volumes,min(clearance,*lens_clearance)


def readback(folder, track, support):
    indexes={name:i for name,i in [('entry',0),('t36',np.searchsorted(track['time'],36)),('end',-1)]}
    start_h=.2*support
    target=np.sqrt(3)*OUTER_RADIUS**2*PRISM_HEIGHT/4+np.pi*start_h*(3*support**2+start_h**2)/6-BASE_VOLUME
    result={}
    for name,idx in indexes.items():
        b,d,h=[track[key][idx] for key in ('radius','depth','exterior_height')]
        errors={}
        for rings,n in [(24,16),(48,32)]:
            mesh={}
            measured_lens=np.zeros(3)
            measured_cells=[]
            clearance=[]
            centers=[]
            for cell in range(3):
                v,f,vols,gap=prism_cell(cell,b,d,h,support,n,rings)
                if not _closed_oriented(f):
                    raise ValueError('Cell surface is not a closed oriented manifold')
                mesh.update({f'vertices_{cell}':v,f'faces_{cell}':f})
                measured_cells.append(signed_volume_gradient(v,f)[0])
                tri=v[f]
                weights=np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2]))/6
                centers.append(weights@tri.sum(axis=1)/(4*weights.sum()))
                clearance.append(gap)
                for lens,vol in vols.items():
                    measured_lens[lens]+=vol
            errors[f'{rings}x{n}']=dict(
                cell_error=np.max(abs(np.array(measured_cells)/target-1)),
                lens_error=np.max(abs(measured_lens/track['volume'][idx]-1)),
                clearance=min(clearance),center_positions=centers)
            if rings==48:
                np.savez_compressed(Path(folder)/f'mesh_{name}.npz',time=track['time'][idx],**mesh)
        result[name]=errors
    return result
