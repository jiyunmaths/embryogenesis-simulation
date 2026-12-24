"""Research-only dissipative metric with friction on the shared contact rim.

This changes the dynamics: it is a line friction, not an energy or force term.
The baseline force, area metric, volume constraints and numerical guards are
inherited unchanged. No parameter is calibrated to embryonic measurements.
"""
from collections import Counter
from numbers import Real
import math
import numpy as np

from embryo.vertex_mechanics_budgeted import VertexDoublet


def boundary_edges(faces):
    edges=Counter(tuple(sorted((int(f[k]),int(f[(k+1)%3]))))
                  for f in faces for k in range(3))
    if any(c not in (1,2) for c in edges.values()):
        raise ValueError('patch has nonmanifold edge')
    return {e for e,c in edges.items() if c==1}


class LineFrictionDoublet(VertexDoublet):
    def __init__(self,*args,friction_length=0.,**kwargs):
        if isinstance(friction_length,(bool,np.bool_)) or not isinstance(friction_length,Real) or not math.isfinite(friction_length) or friction_length<0:
            raise ValueError('friction_length must be finite and nonnegative')
        self.friction_length=float(friction_length)
        super().__init__(*args,**kwargs)
        edges={tuple(e) for e in self._edge_faces[0]}
        if any(boundary_edges(f)!=edges for f in (*self.free_faces,self.interface_faces)):
            raise ValueError('physical free-patch boundaries do not coincide with the shared rim')

    def line_weights(self,vertices):
        x=self._vertices(vertices);edges=self._edge_faces[0]
        lengths=np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1)
        if not np.isfinite(lengths).all() or np.any(lengths<=0):
            raise FloatingPointError('physical contact rim contains a bad edge')
        line=np.zeros(len(x));np.add.at(line,edges[:,0],.5*lengths);np.add.at(line,edges[:,1],.5*lengths)
        return line

    def metric_weights(self,vertices):
        area=super().metric_weights(vertices)
        # The branch makes ell=0 exactly the old arithmetic, including retraction.
        return area if self.friction_length==0 else area+self.friction_length*self.line_weights(vertices)
