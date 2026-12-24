"""Verify four named acquisitions. Materialize frame arrays without opening any other embryo."""
from pathlib import Path
import csv,sys,json,hashlib,datetime
from xml.etree import ElementTree as ET
import numpy as np,tifffile
from stage import B,IDS
DX=.173333333333333*4; SP=np.array([2.,DX,DX]); SITE=[(17,117,119),(21,134,135),(23,128,112),(19,118,141),(18,137,116),(24,126,132)]
def put(f,obj):f.write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
def sha(f):
    with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def make(S,mode):
    assert mode in ('minute','half_hour')
    table=B/'blastocyst-september-screen-v1/september_measurements.csv'; files=[]
    for name,first in IDS.items():
        assert name.startswith(('200907_','200909_'))
        with table.open() as f:rec=sorted((r for r in csv.DictReader(f) if r['embryo']==name),key=lambda r:float(r['time_h']))[:6]
        folder=B/('blastocyst-first-tests-v1/movie' if name=='200907_e4' else 'blastocyst-september-screen-v1/raw/'+name)
        assert rec[0]['burst']==first and [float(i['time_h']) for i in rec]==[0,.5,1,1.5,2,2.5]
        for k in range(6):
            r=rec[0 if mode=='minute' else k];burst=r['burst'];n=6*k+1 if mode=='minute' else 1
            folder2=folder if n==1 else S/'raw'/name
            file=folder2/f'{burst}__t{n:04d}_Channel_1.tif';xml=folder/f'{burst}__companion.ome'
            assert '201123' not in str(file) and file.name.startswith(burst+'__')
            root=ET.parse(xml).getroot();p=root.find('.//{*}Pixels');assert all(p.get('PhysicalSize'+d+'Unit')=='µm' for d in 'XYZ')
            np.testing.assert_allclose([float(p.get('PhysicalSize'+d)) for d in 'XYZ'],[DX/4,DX/4,2])
            assert p.get('TimeIncrementUnit')=='s' and float(p.get('TimeIncrement'))==10 and p.get('SizeZ')=='41'
            tim=[d for d in p.findall('{*}TiffData') if int(d.get('FirstT'))==n-1];assert len(tim)==1 and int(tim[0].get('PlaneCount'))==41
            if mode=='half_hour':assert (datetime.datetime.strptime(burst[:15],'%Y%m%d_%H%M%S')-datetime.datetime.strptime(first[:15],'%Y%m%d_%H%M%S')).total_seconds()==1800*k
            h=sha(file)
            if n==1:assert h==r['sha256']
            with tifffile.TiffFile(file) as tf:
                desc=ET.fromstring(tf.pages[0].description)
                assert desc.get('UUID')==tim[0].find('{*}UUID').text and desc.find('{*}BinaryOnly').get('UUID')==root.get('UUID')
                assert len(tf.pages)==41
                # Retain the central local field; include the bath strips before spatial cropping.
                stack=[]
                for page in tf.pages:
                    a=page.asarray();assert a.shape==(1024,1024) and a.dtype==np.uint16
                    plane=a.reshape(256,4,256,4).mean(axis=(1,3),dtype='f4')
                    bg=np.median(np.concatenate((plane[:,:30],plane[:,-30:]),1),axis=1)
                    stack.append((plane-bg[:,None])[64:192,64:192])
            out=S/f'{mode}__{name}__{k}.npy';np.save(out,np.array(stack,dtype='f4'))
            files.append(dict(embryo=name,minutes=k*(1 if mode=='minute' else 30),path=str(file),sha256=h,companion_sha256=sha(xml),uuid=desc.get('UUID'),array_sha256=sha(out)))
        print(mode,name,flush=True)
    put(S/(mode+'_inputs.json'),files)
if __name__=='__main__':make(Path(sys.argv[1]),sys.argv[2])
