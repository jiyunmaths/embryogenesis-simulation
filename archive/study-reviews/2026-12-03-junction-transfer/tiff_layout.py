"""Verify interleaved time/z labels and pixel offsets for every Curie image plane."""
import struct
import sys
from pathlib import Path
import tifffile
from forecast import HERE, digest, record
raw=Path(sys.argv[1]);hp=raw/'170907_e1.header_full';tp=raw/'170907_e1.ifds'
h=hp.read_bytes();tail=tp.read_bytes();base=3839049356
assert len(tail)==3839714690-base and h[:2]==b'MM'
ptr=struct.unpack_from('>I',h,4)[0]
with tifffile.TiffFile(hp) as tf: labels=tf.imagej_metadata['Labels']
i=0
while ptr:
    data,off=(h,ptr) if i==0 else (tail,ptr-base)
    n=struct.unpack_from('>H',data,off)[0];tags={}
    for j in range(n):
        tag,kind,count,val=struct.unpack_from('>HHII',data,off+2+12*j)
        if tag in [273,279]:
            assert kind==4 and count==1
            tags[tag]=val
    assert tags[273]==468428+i*934416 and tags[279]==934416 and f'z:{i%26+1}/26;' in labels[i]
    assert f't:{i//26+1}/' in labels[i];i+=1
    ptr=struct.unpack_from('>I',data,off+2+12*n)[0]
assert i==158*26
record(HERE/'curie_layout.json',dict(header_sha256=digest(hp),ifd_table_sha256=digest(tp),plane_offsets_verified=i,
       bytes_per_plane=934416,axes='TZYX',frames=158,z=26,seconds_per_frame=600.06,lateral_um=1e6/9689922,z_spacing_um=2))
