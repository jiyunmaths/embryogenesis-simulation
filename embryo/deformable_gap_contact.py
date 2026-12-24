"""Restricted shared-shape deformable doublet with one nonnegative gap.

Both shells use the same reference mesh; only their relative axial translation
is independent. This is not independent-surface contact or progressive peeling.
"""
import numpy as np
from scipy.sparse import bmat, csc_matrix, coo_matrix, eye, kron
from scipy.sparse.linalg import splu
from embryo.vertex_doublet import triangle_areas_gradients


class SharedShapeGap:
    def __init__(self, model, load_gradient, gap_drag_length=.2, depth=.1):
        self.model=model; self.b=np.asarray(load_gradient);self.depth=float(depth)
        self.gap_drag_length=float(gap_drag_length)
        if self.b.shape!=model.initial_vertices.shape or self.depth<=0 or self.gap_drag_length<0:
            raise ValueError('invalid gap model')
        self.n=len(self.b); self.rim_edges=model._edge_faces[0]

    def energy_gradient(self, x, gap):
        if gap < 0:raise ValueError('negative gap')
        E, G = self.model.energy_gradient(x)
        areas, gradA=triangle_areas_gradients(x,self.model.interface_faces)
        A=float(areas.sum());survival=np.exp(-gap/self.depth)
        G=G + .8*(1-survival)*gradA
        return E+.8*A*(1-survival), np.r_[G.ravel(), .8*A/self.depth*survival]

    def metric(self, x):
        """Pull back both complete shell P1 drags and both rim line drags."""
        n=self.n; rows=[];cols=[];data=[];cross=np.zeros(n); ggap=0.
        def add(connect, measures, local, sign):
            nonlocal ggap
            m=connect.shape[1]
            values=measures[:,None,None]*local[None,:,:]
            rows.extend(np.repeat(connect,m,axis=1).ravel())
            cols.extend(np.tile(connect,(1,m)).ravel())
            data.extend(values.ravel())
            np.add.at(cross,connect.ravel(),(sign*.5*values.sum(axis=2)).ravel())
            ggap+=.25*float(values.sum())
        for k,faces in enumerate(self.model.cell_faces):
            p=x[faces];area=np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)/2
            sign=1 if k==0 else -1
            add(faces,area,(np.ones((3,3))+np.eye(3))/12,sign)
            edges=self.rim_edges;length=np.linalg.norm(x[edges[:,1]]-x[edges[:,0]],axis=1)
            add(edges,self.gap_drag_length*length,(np.ones((2,2))+np.eye(2))/6,sign)
        matrix=coo_matrix((data,(rows,cols)),shape=(n,n)).tocsc()
        vector=np.zeros((n,3));vector[:,2]=cross
        return bmat([[kron(matrix,eye(3,format='csc'),format='csc'),csc_matrix(vector.reshape(-1,1))],
                     [csc_matrix(vector.reshape(1,-1)),csc_matrix([[ggap]])]],format='csc')

    def solve(self, x, gap, force, bonded):
        energy,gradient=self.energy_gradient(x,gap)
        V,G=self.model.volumes_and_gradients(x)
        vol=np.c_[G.reshape((2,-1)),np.zeros(2)]
        C=np.vstack((vol, np.r_[np.zeros(3*self.n),1.])) if bonded else vol
        driving=gradient-force*np.r_[self.b.ravel(),1.]
        matrix=self.metric(x);lu=splu(matrix); inverse_g=lu.solve(driving); inverse_c=lu.solve(C.T)
        gram=C@inverse_c; multipliers=np.linalg.solve(gram,C@inverse_g)
        residual=driving-C.T@multipliers
        velocity=-self.model.mobility*lu.solve(residual)
        diss=float(velocity@(matrix@velocity)/self.model.mobility)
        kkt=float(np.max(abs(residual+matrix@velocity/self.model.mobility)))
        return dict(energy=energy,gradient=gradient,volumes=V,volume_gradients=vol,
            velocity=velocity,multipliers=multipliers,reaction=float(multipliers[-1]) if bonded else 0.,
            dissipation=diss,kkt=kkt,constraint=float(np.max(abs(C@velocity))))

    def open_geometry(self,x,gap):
        # Duplicate all shared indices; both closed shells translate rigidly
        # relative to the shared deforming reference.
        points=[];faces=[]
        for k,cell in enumerate(self.model.cell_faces):
            ids=np.unique(cell);xk=x[ids].copy();xk[:,2]+=(.5 if k==0 else -.5)*gap
            faces.append(np.searchsorted(ids,cell)+sum(len(p) for p in points));points.append(xk)
        return np.vstack(points),faces
