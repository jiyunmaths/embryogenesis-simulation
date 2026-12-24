"""Descriptive blind screen of all half-hour windows from exactly the four calibration movies."""
from assay import *
from xml.etree import ElementTree as ET
import tifffile,datetime
from prepare import B
def load_full(S,name,rec,k):
    if k<6:return np.load(S/f'half_hour__{name}__{k}.npy',mmap_mode='r')
    folder=B/('blastocyst-first-tests-v1/movie' if name=='200907_e4' else 'blastocyst-september-screen-v1/raw/'+name);b=rec['burst'];assert name in IDS and '201123' not in str(folder)
    p=folder/f'{b}__t0001_Channel_1.tif';x=folder/f'{b}__companion.ome';root=ET.parse(x).getroot();pix=root.find('.//{*}Pixels')
    assert sha(p)==rec['sha256'] and all(pix.get('PhysicalSize'+d+'Unit')=='µm' for d in 'XYZ')
    np.testing.assert_allclose([float(pix.get('PhysicalSize'+d)) for d in 'XYZ'],[SP[1]/4,SP[1]/4,SP[0]])
    code=next(a for a in pix.findall('{*}TiffData') if int(a.get('FirstT'))==0).find('{*}UUID').text
    with tifffile.TiffFile(p) as f:
        desc=ET.fromstring(f.pages[0].description);assert desc.get('UUID')==code and desc.find('{*}BinaryOnly').get('UUID')==root.get('UUID') and len(f.pages)==41
        frames=[]
        for page in f.pages:
            v=page.asarray().reshape(256,4,256,4).mean((1,3),dtype='f4');ref=np.median(np.column_stack((v[:,:30],v[:,-30:])),axis=1)
            frames.append((v-ref[:,None])[64:192,64:192])
    return np.asarray(frames)
def main(S):
    native=[];manifest=[]
    with (B/'blastocyst-september-screen-v1/september_measurements.csv').open() as f:rs=list(csv.DictReader(f))
    for name in IDS:
        records=sorted((x for x in rs if x['embryo']==name),key=lambda x:float(x['time_h']));m=[load_full(S,name,r,k) for k,r in enumerate(records)]
        assert len(m)==(14 if name=='200909_e3' else 16)
        for k,r in enumerate(records):
            stamp=datetime.datetime.strptime(r['burst'][:15],'%Y%m%d_%H%M%S');ref=datetime.datetime.strptime(IDS[name][:15],'%Y%m%d_%H%M%S');assert (stamp-ref).total_seconds()==1800*k
            manifest.append(dict(embryo=name,burst=r['burst'],sha256=r['sha256'],hour=.5*k))
        for k in range(len(m)-5):
            for i,(iz,y,x) in enumerate(SITE):
                center=np.array([iz,y-64,x-64])*SP;pad=np.array([22.,35.,35.])
                tile=tuple(slice(max(0,int(np.floor(a))),min(n,int(np.ceil(b))+1)) for n,a,b in zip(m[0].shape,(center-pad)/SP,(center+pad)/SP))
                org=np.array([a.start for a in tile])*SP;lab,info=segment(m[k][tile]);order=sorted(info,key=lambda j:(-info[j][0],j))
                row=dict(embryo=name,site=i,start_min=30*k,initial_candidates=len(order),frames=0,events=[],volumes_um3=[],reason='fewer_than_two_candidates')
                if len(order)>=2:
                    seed=2*np.rint((np.array([info[j][1] for j in order[:2]])+org)/2);w=window(m[0].shape,seed);fr=[segment(f[w]) for f in m[k:k+6]]
                    tr,v,cen,why=track(fr,local_seeds(seed,w));row.update(frames=len(tr),volumes_um3=v,events=[(30*(k+a),30*(k+b),s) for a,b,s in brackets(v)],reason=why,initial_seeds_um=seed.tolist())
                    if tr:
                        row['initial_spacing_um']=float(np.linalg.norm(cen[0][0]-cen[0][1]));row['initial_axial_extents_um']=[float(SP[0]*((np.ptp(np.where(fr[0][0]==h)[0]))+1)) for h in tr[0]]
                native.append(row)
        print(name,flush=True)
    assert len(manifest)==62 and len(native)==252
    # Every initial six-frame window must reproduce the separate early native scorer.
    orig=json.loads((S/'half_hour_native.json').read_text())
    for a,b in zip([z for z in native if z['start_min']==0],orig):
        assert (a['frames'],a['reason'],a['volumes_um3'])==(b['frames'],b['reason'],[tuple(v) for v in b['volumes_um3']])
    put(S/'all_bursts_native.json',native);put(S/'all_bursts_manifest.json',manifest)
if __name__=='__main__':main(Path(sys.argv[1]))
