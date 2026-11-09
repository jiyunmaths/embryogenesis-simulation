"""Explicit MCOS graph extraction and descriptive checks; no kinetic fitting."""
from pathlib import Path
import numpy as np
from live_reporter_plain import validate_nodes_edges


def scalar(x):
    a=np.asarray(x)
    if a.size!=1: raise ValueError('Expected scalar')
    return a.item()


def decode_csc(ir,jc,n,edge_count):
    """Decode named Ir/Jc arrays, retaining only simple symmetric adjacency."""
    ir=np.asarray(ir).reshape(-1);jc=np.asarray(jc).reshape(-1)
    if ir.dtype.kind not in 'iu' or jc.dtype.kind not in 'iu':raise ValueError('Noninteger CSC arrays')
    if jc.size!=n+1 or jc[0]!=0 or jc[-1]!=len(ir):raise ValueError('Invalid CSC pointers')
    if np.any(jc[1:]<jc[:-1]) or np.any(ir>=n) or np.any(ir<0):raise ValueError('Invalid CSC indices')
    pairs=[]
    for j in range(n):
        rows=ir[int(jc[j]):int(jc[j+1])]
        if len(set(map(int,rows)))!=len(rows):raise ValueError('Duplicate adjacency entry')
        pairs.extend((int(i),j) for i in rows)
    links=set(pairs)
    if any(a==b for a,b in links):raise ValueError('Self edge')
    if any((b,a) not in links for a,b in links):raise ValueError('Asymmetric adjacency')
    edges=np.array(sorted((a,b) for a,b in links if a<b),dtype=np.int64).reshape(-1,2)
    if len(edges)!=edge_count:raise ValueError('Edge table row count mismatch')
    return edges


def extract(path):
    from matio import load_from_mat
    raw=load_from_mat(str(path),raw_data=True)['G_based_on_nn']
    conv=load_from_mat(str(path),raw_data=False)['G_based_on_nn']
    if raw.classname!='graph' or conv.classname!='graph':raise ValueError('Not a graph')
    g=raw.properties;u=g['Underlying'];t=g['NodeProperties'];et=g['EdgeProperties']
    if u.classname!='matlab.internal.graph.MLGraph' or t.classname!='table' or et.classname!='table':raise ValueError('Unexpected serialization classes')
    if int(scalar(u.properties['IsMultigraph']))!=0:raise ValueError('Multigraph not supported')
    if int(scalar(et.properties['nvars']))!=0:raise ValueError('Edge attributes require explicit mapping')
    names=[str(scalar(x)) for x in t.properties['varnames'].flat]
    n=int(scalar(t.properties['nrows']));count=int(scalar(et.properties['nrows']))
    if len(names)!=len(set(names)) or len(names)!=int(scalar(t.properties['nvars'])):raise ValueError('Invalid column names')
    data=t.properties['data'].ravel()
    if len(data)!=len(names):raise ValueError('Column count mismatch')
    columns={}
    frame=conv.properties['NodeProperties']
    if list(frame.columns)!=names or len(frame)!=n:raise ValueError('Converted table schema mismatch')
    for key,v in zip(names,data):
        v=np.asarray(v)
        if v.shape!=(n,1):raise ValueError('Unexpected column dimensions: '+key)
        if key=='Name':
            a=np.array([str(scalar(x)) for x in v.flat]);b=frame[key].to_numpy().astype(str)
            same=np.array_equal(a,b)
        else:
            if v.dtype.kind not in 'fiub':raise ValueError('Non-numeric node column: '+key)
            a=v[:,0];b=frame[key].to_numpy();same=np.array_equal(a,b,equal_nan=True)
        if not same:raise ValueError('Raw/converted table mismatch: '+key)
        columns[key]=a
    if not {'Name','Nanog_raw','Gata6_raw','Nanog_norm','Gata6_norm'}<=columns.keys():raise ValueError('Missing reporters')
    ir=u.properties['Ir'];jc=u.properties['Jc'];edges=decode_csc(ir,jc,n,count)
    for k in ['Ir','Jc']:
        if not np.array_equal(u.properties[k],conv.properties['Underlying'].properties[k]):raise ValueError('Raw/converted connectivity mismatch')
    return columns,edges,np.asarray(ir).ravel(),np.asarray(jc).ravel()


def sampling(columns):
    frames=np.array([int(x.split('_')[0]) for x in columns['Name']]);out={}
    for marker in ['Histone','Nanog','Gata6','Sox2']:
        if marker+'_raw' not in columns:continue
        raw=columns[marker+'_raw'];interp=columns[marker+'_interp'];norm=columns[marker+'_norm']
        valid=np.isfinite(raw);sample_frames=np.unique(frames[valid]);gaps=np.diff(sample_frames)
        interp_match=np.abs(raw[valid]-interp[valid]);mn=interp.min();mx=interp.max()
        predicted=(interp-mn)/(mx-mn)
        out[marker]=dict(raw_finite=int(valid.sum()),raw_nan=int(np.isnan(raw).sum()),raw_inf=int(np.isinf(raw).sum()),
            interp_nonfinite=int((~np.isfinite(interp)).sum()),observed_frames=sample_frames.tolist(),
            observed_frame_gap_counts={str(x):int((gaps==x).sum()) for x in np.unique(gaps)},
            raw_interp_max_abs=float(interp_match.max()) if valid.any() else None,
            minmax_norm_max_abs=float(np.max(np.abs(predicted-norm))),
            per_frame=[dict(frame=int(f),nodes=int((frames==f).sum()),raw_finite=int((valid&(frames==f)).sum())) for f in np.unique(frames)])
    out['NG_raw_masks_equal']=bool(np.array_equal(np.isfinite(columns['Nanog_raw']),np.isfinite(columns['Gata6_raw'])))
    out['instrument_acquisition_mask_verified']=False
    return out


def traces(columns,edges):
    """Root-to-final paths, with copied ancestors explicitly not independent cells."""
    names=columns['Name'];frames=np.array([int(x.split('_')[0]) for x in names]);n=len(names)
    parent=np.full(n,-1,int);children=np.zeros(n,int)
    for a,b in edges:
        if frames[a]>frames[b]:a,b=b,a
        if frames[a]>=frames[b] or parent[b]!=-1:raise ValueError('Invalid temporal ancestry')
        parent[b]=a;children[a]+=1
    final=np.flatnonzero(frames==frames.max());length=int(frames.max()-frames.min()+1)
    index=np.full((len(final),length),-1,int)
    for r,leaf in enumerate(final):
        current=int(leaf)
        while current!=-1:
            col=int(frames[current]-frames.min())
            if index[r,col]!=-1:raise ValueError('Multiple path nodes in same frame')
            index[r,col]=current;current=int(parent[current])
    valid=index>=0
    result=dict(final_node_names=names[final],frame_grid=np.arange(frames.min(),frames.max()+1),node_index=index,
        division_flag=np.where(valid,children[np.maximum(index,0)]==2,False))
    for key in ['Nanog_raw','Gata6_raw','Nanog_norm','Gata6_norm','Histone_norm']:
        result[key]=np.where(valid,columns[key][np.maximum(index,0)],np.nan)
    result['angle']=np.arctan(result['Nanog_norm']/(result['Gata6_norm']+.01))
    report=dict(final_frame_paths=len(final),full_frame_paths=int(valid.all(axis=1).sum()),
        path_missing_slots=int((~valid).sum()),first_frame_roots=int(((parent==-1)&(frames==frames.min())).sum()),
        later_roots=int(((parent==-1)&(frames>frames.min())).sum()),early_terminals=int(((children==0)&(frames<frames.max())).sum()),
        duplicated_ancestor_entries=int(valid.sum()-len(np.unique(index[valid]))),
        final_ICM_filter_applied=False,independent_observations=False)
    return result,report


def overlap(short,long):
    a,ea=short;b,eb=long
    na=a['Name'].tolist();nb=b['Name'].tolist();ia={v:i for i,v in enumerate(na)};ib={v:i for i,v in enumerate(nb)}
    common=sorted(set(ia)&set(ib));x=np.array([ia[v] for v in common]);y=np.array([ib[v] for v in common]);fields={}
    for k in a.keys()&b.keys()-{'Name'}:
        av=a[k][x];bv=b[k][y];same=(av==bv)|(np.isnan(av)&np.isnan(bv));finite=np.isfinite(av)&np.isfinite(bv)
        fields[k]=dict(differing=int((~same).sum()),missing_mask_differences=int((np.isfinite(av)!=np.isfinite(bv)).sum()),
            max_abs=float(np.max(np.abs(av[finite]-bv[finite]))) if finite.any() else None)
    def edge_set(ns,es):return {tuple(sorted((ns[i],ns[j]))) for i,j in es if ns[i] in ia and ns[j] in ia}
    sa=edge_set(na,ea);sb=edge_set(nb,eb)
    return dict(shared_nodes=len(common),short_only_nodes=len(set(na)-set(nb)),long_only_nodes=len(set(nb)-set(na)),
        short_only_edges_on_short_nodes=len(sa-sb),long_only_edges_on_short_nodes=len(sb-sa),fields=fields)
