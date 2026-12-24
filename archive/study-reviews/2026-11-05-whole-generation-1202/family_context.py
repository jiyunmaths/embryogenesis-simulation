"""Post hoc family-matched spatial diagnostic; never an acceptance gate.

Collapse both daughters to their pre-wave mother, then exclude exactly the
same original sister-family relationships used by the no-division comparison.
This checks whether a correlation rise is solely duplicate sister adjacency.
It does not test chemistry-driven sorting or construct a new tissue axis.
"""
from datetime import datetime,timezone
from pathlib import Path
import hashlib
import json
import numpy as np

HERE=Path(__file__).resolve().parent
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies')


def read(f):return json.loads(Path(f).read_text())
def sha(f):
    with Path(f).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def moran(graph,concentration):
    z=np.log(concentration);z-=z.mean()
    return float(len(z)*(z@graph@z)/(graph.sum()*(z@z)))


def main():
    contexts={};pins={}
    for history,name in [(1202,'whole-generation-formation-h1202'),(1203,'whole-generation-formation-h1203-memory-recovery')]:
        root=BASE/name;p=read(root/'protocol.json');a=read(root/'assessment.json');control=Path(p['baseline'])
        assert a['complete'] and a['aggregate_accepted']
        refs={b:read(v['file']) for b,v in a['branches'].items()}
        for clock in ('fine','refined'):
            file=root/'division'/f'h{history}_division_{clock}'/'history.json';baseline=control/f'h{history}_no_division_{clock}'/'history.json'
            for f,b in ((file,'division'),(baseline,'no_division')):
                assert sha(f)==refs[b]['pinned_sha256'][str(f)];pins[str(f)]=sha(f)
            daughter=read(file)[-1];native=read(baseline)[-1]
            assert daughter['time']==native['time']==24. and len(native['ids'])==32 and len(daughter['ids'])==64
            transfer=np.zeros((64,32))
            for i,address in enumerate(daughter['addresses']):transfer[i,native['addresses'].index(address[:-1])]=1.
            np.testing.assert_array_equal(transfer.sum(1),1.);np.testing.assert_array_equal(transfer.sum(0),2.)
            graph=transfer.T@np.asarray(daughter['conductance'])@transfer;np.fill_diagonal(graph,0.)
            np.testing.assert_allclose(graph,graph.T,rtol=1e-14,atol=1e-14);assert np.all(graph>=0)
            v=np.asarray(daughter['volumes']);N=np.array(daughter['paths']['2']['concentrations'])[0,0]
            familyN=(transfer.T@(v*N))/(transfer.T@v)
            originalN=np.array(native['paths']['2']['concentrations'])[0,0];originalG=np.array(native['conductance'])
            original_parents=np.asarray(native['parents']);same_mask=original_parents[:,None]!=original_parents[None,:]
            assert abs(moran(originalG,originalN)-native['moran'])<1e-12
            assert abs(moran(originalG*same_mask,originalN)-native['moran_without_sisters'])<1e-12
            contexts[f'h{history}_{clock}']=dict(families=32,daughters=64,aggregate_graph_roundoff_asymmetry=float(abs(graph-graph.T).max()),control_moran=native['moran'],
                control_moran_excluding_original_sisters=native['moran_without_sisters'],
                daughter_moran_excluding_new_sisters=daughter['moran_without_sisters'],
                family_collapsed_moran=moran(graph,familyN),
                family_collapsed_excluding_original_sister_families=moran(graph*same_mask,familyN),
                grouping='All 32 five-bit mothers; sum between-family conductances and volume-weight N within each family',
                mask='Original no-division maternal parent IDs; same 32-family exclusion before and after')
    out=dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),post_hoc=True,acceptance_gate=False,
        histories=[1202,1203],new_histories=0,new_simulations=0,contexts=contexts,pinned_sha256=pins,
        sorting_causality_established=False,new_axis_established=False,script_sha256=sha(__file__))
    (HERE/'family_context.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(contexts,indent=2))


if __name__=='__main__':main()
