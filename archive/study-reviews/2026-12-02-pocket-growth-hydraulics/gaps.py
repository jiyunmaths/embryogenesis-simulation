"""Apply the earlier e2 border diagnostic to the two interrupted tracks."""
import json
import xml.etree.ElementTree as ET
import numpy as np
from scipy import ndimage
import tifffile

from shared import HERE, OUT, digest, save
from growth import original, STAGE
from within_burst import gap_readout, shift_between

def main():
    lock=digest(HERE/"gap_protocol.md")
    assert lock=="76546b482b9bd84359ef07c06108ee492b89dcf46bc74180ed9599fc30a2e1dd"
    embryos=json.loads((OUT/"growth.json").read_text())["embryos"]
    result={}
    for name,frames,sources,tests in (("201123_e1",[9,10,11,12],(0,3),(1,2)),
                                     ("201123_e4",[7,8,9],(0,1),(2,))):
        rows=[embryos[name]["frames"][i] for i in frames]
        base=STAGE / "evaluation_raw/november_lightsheet" / name
        signals=[]; labels=[]
        for row in rows:
            b=row["burst"]
            px=ET.parse(base/(b+"__companion.ome")).find(".//{*}Pixels")
            spacing=np.array([float(px.get("PhysicalSize"+k)) for k in "ZYX"])*[1,original.BLOCK,original.BLOCK]
            path=base/(b+"__t0001_Channel_1.tif")
            assert digest(path)==row["sha256"]
            with tifffile.TiffFile(path) as tif:
                s=np.stack([original.preprocess_plane(p.asarray()).astype("float32") for p in tif.pages])
            signals.append(s); labels.append(original.ranked_components(s,1.8,spacing.prod()))
        centers=[r["tissue_center_um"] for r in rows]
        a,b=sources
        check=original.matching(labels[a],labels[b],shift_between(centers,a,b,spacing),spacing)
        measured={}
        for j in tests:
            reading=gap_readout(signals[j],labels,centers,j,a,b,spacing)
            region=np.logical_and.reduce([ndimage.shift((labels[i]==1).astype("uint8"),
                    shift_between(centers,i,j,spacing),order=0,mode="constant",cval=0,prefilter=False)>0 for i in sources])
            assert int(region.sum())==reading["site_voxels"]
            reading["fraction_in_current_leader"]=float(np.mean(labels[j][region]==1))
            measured[rows[j]["clock"]]=reading
        result[name]=dict(source_clocks=[rows[i]["clock"] for i in sources], direct_link=check, readouts=measured)
    save("gap_checks.json",dict(protocol_sha256=lock,producer=digest(HERE/"gaps.py"),embryos=result))

if __name__=="__main__":
    main()
