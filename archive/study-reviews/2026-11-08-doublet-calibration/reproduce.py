import importlib.util,json,time,hashlib,shutil,sys,tempfile
from pathlib import Path
repo=Path('/home/sji/Documents/Programming/Python/embryogenesis-simulation')
root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/doublet-calibration-20261108')
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(tempfile.mkdtemp(prefix='doublet-review-'))
if len(sys.argv)>1: out.mkdir(exist_ok=False)
spec=importlib.util.spec_from_file_location('doublet_review_runner',repo/'archive/study-runs/2026-11-08-doublet-calibration/run.py');w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
t=time.monotonic();verification={}
for name,fn in [('mechanical_review.json',w.mechanical_audit),('contact_review.json',w.contact_audit)]:
    got=fn(root);saved=w.read(root/name)
    got.pop('reviewed_utc');saved.pop('reviewed_utc')
    assert got==saved,name+' fresh audit differs'
    verification[name]={'fresh_saved_data_reproduction_exact_except_review_timestamp':True,'sha256':w.sha(root/name)}
    shutil.copy2(root/name,out/name)
    print(name,'exact',time.monotonic()-t,flush=True)
p=w.read(root/'protocol.json');w.verify(p)
files=[root/n for n in ['protocol.json','status.json','coordinator.log','mechanical_review.json','contact_review.json']]+sorted((root/'cases').glob('*/result.json'))
shutil.copy2(root/'status.json',out/'status.json')
verification.update(source_root=str(root),source_pin_count=len(p['pins']),source_pins_verified=True,failure_files=[str(x) for x in root.rglob('*failure*')],seconds=time.monotonic()-t,reviewed_utc=w.now(),new_developmental_histories=0)
(out/'verification.json').write_text(json.dumps(verification,indent=2)+'\n')
(out/'source_manifest.json').write_text(json.dumps({str(f):w.sha(f) for f in files},indent=2)+'\n')
shutil.copy2(__file__,out/'reproduce.py')
print(json.dumps(verification,indent=2),flush=True)
