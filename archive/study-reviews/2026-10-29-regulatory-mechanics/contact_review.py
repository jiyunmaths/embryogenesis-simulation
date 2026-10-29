"""Post hoc endpoint contact-support comparison, separate from registered gates."""
from pathlib import Path
import hashlib,json
import numpy as np
REPO=Path(__file__).resolve().parents[3]
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/regulatory-mechanics')
read=lambda p:json.loads(Path(p).read_text())
def sha(f):
    with Path(f).open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
p=read(ROOT/'protocol.json');verified=read(REPO/'docs/regulatory_mechanics_review.json');data={};inputs={}
for job in p['jobs']:
    f=ROOT/job['key']/'history.json';inputs[str(f)]=sha(f);assert inputs[str(f)]==verified['consumed_hashes'][str(f)]
    z=read(f)[-1];v=np.asarray(z['volumes']);g=v[:,None]*np.asarray(z['delta']);np.fill_diagonal(g,0);g=(g+g.T)/2
    labels=[tuple(a) for a in z['ancestry']];order=sorted(range(32),key=lambda i:labels[i])
    family=np.array([p['original']['mother_ids'].index(a[0]) for a in labels]);S=np.eye(16)[family].T
    G=S@g@S.T;np.fill_diagonal(G,0)
    for name in job['names']:data[job['branch'],name,job['clock']]=(g[np.ix_(order,order)],G,[labels[i] for i in order])
records=[]
for name in ('near_uniform','patterned'):
    for control,feedback in [('control','material'),('polarity','combined')]:
        rows=[]
        for clock in ('fine','refined'):
            a=data[control,name,clock];b=data[feedback,name,clock];assert a[2]==b[2]
            row=dict(preparation=name,control=control,feedback=feedback,clock=clock)
            for i,kind in enumerate(('cell','family')):
                x=a[i]>0;y=b[i]>0;labels=a[2] if i==0 else p['original']['mother_ids']
                gained=[[labels[u],labels[v]] for u,v in np.argwhere(np.triu(y&~x,1))]
                lost=[[labels[u],labels[v]] for u,v in np.argwhere(np.triu(x&~y,1))]
                row[kind]=dict(gained=gained,lost=lost,before_edges=int(np.triu(x,1).sum()),after_edges=int(np.triu(y,1).sum()))
            rows.append(row)
        for kind in ('cell','family'):assert rows[0][kind]==rows[1][kind]
        records+=rows
out=dict(exploratory=True,definition='positive conductance at endpoint using existing contact cutoff; canonical mother/daughter labels',
         clock_edge_identities_equal=True,comparisons=records,consumed_hashes=inputs,source_sha256=sha(__file__))
text=json.dumps(out,indent=2)+'\n'
(REPO/'docs/regulatory_mechanics_contact_review.json').write_text(text)
Path(__file__).with_name('contact_review.json').write_text(text)
print('Endpoint contact changes match by edge identity across both clocks.')
