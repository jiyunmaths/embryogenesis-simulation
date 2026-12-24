"""Additive saved-data review; preserves the original contact-reporting failure.

Original run.py compared actual-vs-analytic error to zero for gap identity.
Registered identity is actual-vs-initial. The algebraically rearranged analytic
solution differs by 2.8e-17 even when the actual identity map is exact.
"""
import argparse,hashlib,json,sys,time
from datetime import datetime,timezone
from pathlib import Path
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
import numpy as np
from scipy.linalg import expm
from scipy.spatial.transform import Rotation
from embryo import interface_contact_reference as m
from embryo.doublet_calibration import exchange_check
from embryo.transport import conservative_transport


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def zero_flux_identity(area,volumes=(.02,.05),ell=.3):
    """Compare actual numerical exchange directly to its initial concentrations."""
    initial=np.array([1.,.2]);results={}
    for law,g in [('membrane_P1',area),('bulk_D1',area/ell)]:
        matrix=conservative_transport([[0,g],[g,0]],volumes).delta.toarray()
        error=max(float(np.max(abs(expm(matrix*t)@initial-initial))) for t in [0.,.1,1.,10.])
        results[law]=dict(g=g,actual_initial_error=error,passed=bool(g==0 and error==0))
    return results


def review(root):
    start=time.monotonic();protocol=json.loads((root/'protocol.json').read_text());saved=json.loads((root/'report.json').read_text())
    for path,digest in protocol['source_sha256'].items():
        if sha(path)!=digest:raise ValueError('Source pin changed: '+path)
    for name,digest in json.loads((root/'artifacts.json').read_text()).items():
        if sha(root/name)!=digest:raise ValueError('Artifact changed: '+name)
    s=np.array(protocol['tensions']);endpoint_checks=[]
    for row in saved['planar']:
        u=m.planar(s,tuple(row['pair']),row['dx'],protocol['delta'])
        assert m.energy_force(u,s,row['dx'],protocol['delta'])[0]==row['energy']
    for row in saved['sharp_junctions']:
        fresh=m.sharp_junction(row['tensions'],row['start'])
        assert all(fresh[key]==row[key] for key in fresh)

    with np.load(root/'endpoints.npz',allow_pickle=False) as data:
        assert set(data.files)=={x['key'] for x in saved['paths']}
        for case in saved['paths']:
            u=data[case['key']];energy,force=m.energy_force(u,s,case['dx'],protocol['delta'])
            assert energy==case['final_energy']
            assert float(u[[1,3]].max())==case['final_absent_peak']
            assert float(np.max(abs(u.sum(0)-1)))==case['simplex_error']
            endpoint_checks.append(dict(key=case['key'],reconstructed_exactly=True))
        for pair in saved['paired']:
            assert float(np.max(abs(data[pair['left']]-data[pair['right']])))==pair['max_field_difference']
    contacts=[]
    for row in saved['explicit_contacts']:
        rotation=Rotation.from_rotvec([.3,.7,.2]).as_matrix() if row['rotated'] else np.eye(3)
        a=m.disk_face(row['radius'],row['vertices'],rotation);b=m.disk_face(row['radius'],row['vertices'],rotation,z=row['gap_over_old_epsilon']*.0425)
        area=m.shared_face_area(a,b,rotation[:,2],-rotation[:,2]);assert area==row['area']
        exchange=exchange_check(area,[.02,.05],.3);assert exchange==row['exchange']
        identity=zero_flux_identity(area) if row['gap_over_old_epsilon']>0 else None
        passed=row['error_over_disk_area']<=.01 and all(x['passed'] for x in exchange.values()) and (identity is None or all(x['passed'] for x in identity.values()))
        contacts.append(dict(radius=row['radius'],vertices=row['vertices'],rotated=row['rotated'],gap_over_old_epsilon=row['gap_over_old_epsilon'],area=area,original_passed=row['passed'],zero_flux_identity=identity,corrected_passed=bool(passed)))
    return dict(reviewed_utc=datetime.now(timezone.utc).isoformat(),source_root=str(root),original_report_sha256=sha(root/'report.json'),original_contact_passed=saved['explicit_contact_reference_passed'],
        correction='Compare actual exchange with initial concentration for the exact zero-flux gate; retain independent analytic tolerance 1e-12. No threshold, trajectory or contact estimator changed.',
        original_failed_contact_cases=sum(not x['passed'] for x in saved['explicit_contacts']),verified_source_pins=len(protocol['source_sha256']),endpoints=endpoint_checks,contacts=contacts,
        diffuse_material_passed=saved['diffuse_material_passed'],sharp_junction_reference_passed=saved['sharp_junction_reference_passed'],explicit_contact_reference_passed=all(x['corrected_passed'] for x in contacts),
        diffuse_junction_validated=False,diffuse_to_contact_reconstruction_validated=False,developmental_integration_allowed=False,new_developmental_histories=0,seconds=time.monotonic()-start)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True);parser.add_argument('--out',type=Path,required=True);a=parser.parse_args()
    result=review(a.root);a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['contacts','endpoints']},indent=2))
