"""Post-result exploratory load thresholds at the two immutable start states."""
import hashlib
import json
from pathlib import Path
import numpy as np
from embryo.rim_consistent_metric import ConsistentMetricDoublet
from embryo.deformable_loaded_contact import load_shape
from embryo.deformable_gap_contact import SharedShapeGap

ROOT=Path(__file__).resolve().parents[3]
SOURCE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-matched-clock-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def run():
    result={'scope':'post-result instantaneous start-state reaction diagnostic; not a moving threshold or biological calibration','cases':{}}
    paths=[Path(__file__).resolve(),ROOT/'embryo/deformable_gap_contact.py',ROOT/'embryo/deformable_loaded_contact.py',ROOT/'embryo/rim_consistent_metric.py']
    for n in (16,32):
        path=SOURCE/f'control_n{n}_dt16384.npz';paths.append(path)
        with np.load(path) as z:
            x=z['states'][0].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]
            interface=z['interface_faces'].copy();target=z['target_volumes'].copy()
        model=SharedShapeGap(ConsistentMetricDoublet(x,cells,interface,friction_length=.2,target_volumes=target,
            minimum_triangle_quality=.15),load_shape(cells,len(x)))
        reactions=[model.solve(x,0.,f,True)['reaction'] for f in (0.,1.,32.)]
        threshold=reactions[0]/(reactions[0]-reactions[1])
        result['cases'][str(n)]={'reaction_at_zero':reactions[0],'reaction_at_one':reactions[1],
            'reaction_at_32':reactions[2],'affine_error_at_32':abs(reactions[2]-(reactions[0]+32*(reactions[1]-reactions[0]))),
            'instantaneous_reaction_zero_force':threshold}
    result['input_sha256']={str(p):sha(p) for p in paths}
    Path(__file__).with_name('start-reaction-diagnostic.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result['cases'],indent=2))

if __name__=='__main__':run()
