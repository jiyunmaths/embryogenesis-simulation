"""Validate a plain export without guessing MATLAB opaque-object internals."""
import re
from pathlib import Path
import numpy as np
from scipy.io import loadmat


def validate_nodes_edges(names,edges,columns):
    names=list(map(str,names));n=len(names)
    if n==0 or len(set(names))!=n:raise ValueError('Empty or duplicate node IDs')
    matches=[re.fullmatch(r'(\d+)_(\d+)',x) for x in names]
    if not all(matches):raise ValueError('Node ID does not encode frame and nucleus')
    frames=np.array([int(m.group(1)) for m in matches]);e=np.asarray(edges)
    if e.size==0:e=np.empty((0,2),dtype=int)
    if e.ndim!=2 or e.shape[1]!=2 or not np.isfinite(e).all() or not np.equal(e,np.floor(e)).all():raise ValueError('Invalid edge matrix')
    e=e.astype(int)
    if np.any(e<0) or np.any(e>=n):raise ValueError('Edge index outside node table')
    if len({tuple(sorted(x)) for x in e})!=len(e):raise ValueError('Duplicate undirected edges')
    if len(e) and np.any(frames[e[:,0]]==frames[e[:,1]]):raise ValueError('Same-frame edge cannot be oriented by time')
    parents=np.zeros(n,int);children=np.zeros(n,int);gaps=[]
    for a,b in e:
        if frames[a]>frames[b]:a,b=b,a
        parents[b]+=1;children[a]+=1;gaps.append(int(frames[b]-frames[a]))
    if np.any(parents>1):raise ValueError('Multiple parents: not a division forest')
    if np.any(children>2):raise ValueError('More than two daughters')
    missing={}
    for key,val in columns.items():
        v=np.asarray(val)
        if v.shape[0]!=n:raise ValueError('Reporter/node row mismatch: '+key)
        missing[key]=int(np.count_nonzero(~np.isfinite(v)))
    return dict(nodes=n,edges=len(e),roots=int(np.sum(parents==0)),divisions=int(np.sum(children==2)),
        terminal_nodes=int(np.sum(children==0)),gap_edges=sum(g>1 for g in gaps),
        missing_values=missing,frame_bounds=[int(frames.min()),int(frames.max())],
        temporal_acyclicity=True,native_sampling_qualified=False)


def inspect_plain(path):
    d=loadmat(path,simplify_cells=True)
    if d.get('schema_version')!=1 or d.get('index_base')!=1:raise ValueError('Unrecognized plain export schema')
    nodes=d['nodes'];names=np.atleast_1d(nodes['Name']).astype(str)
    cols={k:np.atleast_1d(nodes[k]) for k in ['Nanog_norm','Gata6_norm','Nanog_interp','Gata6_interp'] if k in nodes}
    if not {'Nanog_norm','Gata6_norm'}<=set(cols):raise ValueError('Missing required reporters')
    edge=np.asarray(d['edge_index']).reshape(-1,2)-1
    result=validate_nodes_edges(names,edge,cols)
    if result['nodes']!=d['node_count'] or result['edges']!=d['edge_count']:raise ValueError('Export count mismatch')
    return result
