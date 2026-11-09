"""Version 2: handle singleton-array strings in converted pandas Name cells.

The first extraction's failure and pinned source remain unchanged. All numerical,
ancestry and serialization checks are identical. Only converted Name cell decoding
changes; no data values are repaired.
"""
import numpy as np
from live_reporter_matio import scalar,decode_csc,sampling,traces,overlap


def string_cells(values):
    out=[]
    for value in np.asarray(values,dtype=object).flat:
        v=scalar(value)
        if not isinstance(v,str):raise ValueError('Non-string name')
        out.append(v)
    return np.array(out,dtype=str)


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
            a=np.array([str(scalar(x)) for x in v.flat]);b=string_cells(frame[key].to_numpy())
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

