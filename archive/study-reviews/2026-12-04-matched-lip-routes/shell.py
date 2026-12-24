"""Thin-shell transition that retains an affine copy of the joint grid in every collar parent."""
from itertools import combinations
import numpy as np
from scipy.spatial import Delaunay
def tri_edges(tr):
    e,c=np.unique(np.sort(tr[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0,return_counts=True)
    return e[c==1]
def improve(orig,req,xyz,P):
    # Map to a unit reference triangle. No extra nodes on the shared boundary.
    v=np.array(xyz); ids=np.unique(orig); uv=(v[ids]-P[0])@np.linalg.pinv(P[1:]-P[:1]); w=np.c_[1-uv.sum(1),uv]
    nodes=np.unique(np.r_[np.unique(req),ids[w.min(1)>1e-8]])
    ref=(v[nodes]-P[0])@np.linalg.pinv(P[1:]-P[:1])
    ref=np.round(ref,11); ref[abs(ref)<1e-9]=0
    diag=np.abs(ref.sum(1)-1)<1e-9;ref[diag,1]=1-ref[diag,0]
    tri=Delaunay(ref).simplices;delta=ref[tri[:,1:]]-ref[tri[:,0,None]]
    out=nodes[tri[abs(np.linalg.det(delta))>1e-14]]
    assert set(map(tuple,tri_edges(out)))==set(map(tuple,np.sort(req,1)))
    return out
def shell(j,ids,P,ss,original,B,xB,ib,points,add):
    # Each face frustum connects the new outer face to a translated and scaled copy of
    # its original joint triangulation. Adjacent frusta share ordered strips along each edge.
    center=P.mean(0); R=.96
    cell=ib[B]; vertices=np.unique(cell)
    def X(i):return np.array(points[i])
    lift=dict(zip(vertices,[add(center+R*(X(i)-center)) for i in vertices]))
    def lift_all(v):
        return np.array([[lift[i] for i in a] for a in v])
    out=[lift_all(cell)]
    def order(i):return tuple(np.round(points[i],12))
    def zipper(e1,e2,ex):
        # Edge lists are ordered along the physical edge, in increasing global coordinate order.
        aa=sorted(e1,key=lambda i:float(np.dot(X(i)-ex[0],ex[1]-ex[0])))
        bb=sorted(e2,key=lambda i:float(np.dot(X(i)-ex[0],ex[1]-ex[0])))
        e=ex[1]-ex[0]; a=(np.array([X(i) for i in aa])-ex[0])@e/(e@e); b=(np.array([X(i) for i in bb])-ex[0])@e/(e@e)
        i=k=0;out=[]
        while i<len(a)-1 or k<len(b)-1:
            if i==len(a)-1:choose=False
            elif k==len(b)-1:choose=True
            else:choose=a[i+1]<b[k+1]-1e-11
            if choose:out.append([aa[i],aa[i+1],lift[bb[k]]]);i+=1
            else:out.append([aa[i],lift[bb[k+1]],lift[bb[k]]]);k+=1
        return out
    for key,outer,inner in zip(combinations(range(4),3),ss,original):
        key=list(key); e0=tri_edges(outer); e1=tri_edges(inner)
        if set(map(tuple,np.sort(outer,axis=1)))==set(map(tuple,np.sort(inner,axis=1))):
            # Staircase diagonal from lower-ordered outer vertex to higher-ordered inner vertex.
            for tri in outer:
                a,b,c=sorted(tri,key=order);A,B,C=lift[a],lift[b],lift[c]
                out.append([[a,b,c,C],[a,b,B,C],[a,A,B,C]])
        else:
            verts=np.unique(e0); origv=np.unique(e1); sides=[outer,lift_all(inner)]
            for k,h in combinations(key,2):
                ex=sorted([P[k],P[h]],key=lambda v:tuple(np.round(v,12))); a,b=ex
                def on(v):
                    vv=np.array([X(i) for i in v]); w=vv-a;g=b-a; d=w-(w@g/(g@g))[:,None]*g
                    return v[np.max(abs(d),axis=1)<2e-12]
                sides.append(zipper(on(verts),on(origv),ex))
            surf=np.vstack(sides); mid=add(center+(.5+.5*R)*(P[key].mean(0)-center))
            out.append(np.column_stack([np.full(len(surf),mid),surf]))
    return np.vstack(out)
