"""Reproduce the development-movie measurements for S-BIAD1193 embryo 200907_e4."""
import argparse
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
import tifffile


# Single-observer traces in native x,y pixels of optical section 21 (one-based).
# These annotations are specific to this recording, not a prospective detector.
TRACES = {
    3.0: [(493,365),(507,344),(537,326),(566,319),(596,322),(619,336),
          (637,362),(644,395),(638,428),(626,451),(601,464),(573,469),
          (546,459),(526,442),(508,420),(498,395)],
    3.5: [(462,432),(472,396),(491,365),(518,346),(550,336),(585,336),
          (618,342),(647,359),(667,382),(678,410),(684,445),(682,478),
          (676,509),(659,533),(636,544),(602,550),(564,551),(531,546),
          (504,540),(481,528),(468,510),(463,479)],
    5.0: [(477,427),(482,396),(492,365),(508,344),(532,328),(558,316),
          (589,313),(615,316),(634,319),(633,345),(627,370),(619,396),
          (619,423),(624,455),(626,467),(606,465),(585,461),(553,459),
          (526,461),(503,470),(486,473),(480,456)],
    7.0: [(446,395),(454,365),(474,341),(495,319),(525,309),(556,308),
          (590,313),(618,326),(635,349),(644,381),(648,409),(643,436),
          (626,459),(603,474),(574,481),(544,484),(514,478),(492,466),
          (467,450),(453,430)],
    7.5: [(460,407),(469,370),(487,342),(514,321),(545,309),(577,301),
          (615,300),(655,307),(686,320),(711,339),(726,366),(737,398),
          (741,428),(734,454),(720,473),(695,482),(659,490),(624,490),
          (590,488),(554,491),(526,497),(503,486),(480,466),(465,444)],
}
# The ROI leaves more than a cell diameter of bath on either side in XY.
X0, Y0, BLOCK = 240, 180, 4


def corrected_plane(raw):
    binned = raw.reshape(256, BLOCK, 256, BLOCK).mean(axis=(1, 3))
    background = np.median(np.column_stack((binned[:, :60], binned[:, -40:])), axis=1)
    return ndimage.gaussian_filter((binned - background[:, None])[45:210, 60:205], 1.2)


def touches_border(mask):
    return any(np.take(mask, i, axis=k).any() for k in range(mask.ndim) for i in (0, -1))


def cavity_component(signal, seed, threshold, voxel_volume):
    # Include diagonal paths to exterior to avoid declaring a dubious seal.
    labels, _ = ndimage.label(signal < threshold, structure=np.ones((3, 3, 3)))
    index = labels[seed]
    if not index:
        return 'seed outside low-intensity component', None
    component = labels == index
    if touches_border(component):
        return 'connected to image boundary', None
    return 'enclosed in image', int(component.sum()) * voxel_volume


def save_orthogonal_check(signal, seed, dx, dy, dz, out):
    labels, _ = ndimage.label(signal < 1.8, structure=np.ones((3, 3, 3)))
    label = labels[seed]
    if not label or touches_border(labels == label):
        raise ValueError('3.5 h reference component failed closure')
    region = labels == label
    z, y, x = seed
    panel = Image.new('RGB', (910, 355))
    pen = ImageDraw.Draw(panel)
    for column, (name, image, mask, horizontal_um, vertical_um) in enumerate([
            ('XY', signal[z], region[z], dx*BLOCK, dy*BLOCK),
            ('XZ', signal[:, y], region[:, y], dx*BLOCK, dz),
            ('YZ', signal[:, :, x], region[:, :, x], dy*BLOCK, dz)]):
        luminance = np.clip((image+.4)/(np.percentile(image, 99.4)+.4), 0, 1)**.7
        rgb = np.repeat((luminance*255).astype('uint8')[:, :, None], 3, axis=2)
        rgb[mask ^ ndimage.binary_erosion(mask)] = [0, 229, 186]
        # Common physical scale, including the larger spacing between z-sections.
        size = (round(image.shape[1]*horizontal_um*2.6), round(image.shape[0]*vertical_um*2.6))
        panel.paste(Image.fromarray(rgb).resize(size), (column*300, 24))
        pen.text((column*300+4, 5), f'{name}   3.5 h', fill='white')
    panel.save(out/'cavity_3p5h.png')


def area(vertices, pixel_area):
    x, y = np.array(vertices).T
    return abs(x @ np.roll(y, 1) - y @ np.roll(x, 1)) * 0.5 * pixel_area


def analyse(root, out):
    out.mkdir(parents=True, exist_ok=True)
    files = sorted((root / 'movie').glob('*__t0001_Channel_1.tif'))
    if len(files) != 16 or len({f.name.split('__')[0] for f in files}) != 16:
        raise ValueError('Require all 16 distinct raw first stacks.')
    montage = Image.new('RGB', (4*290, 4*356))
    artist = ImageDraw.Draw(montage)
    rows = []
    start = datetime.strptime(files[0].name[:15], '%Y%m%d_%H%M%S')
    for i, f in enumerate(files):
        burst = f.name.split('__')[0]
        hour = (datetime.strptime(burst[:15], '%Y%m%d_%H%M%S')-start).total_seconds()/3600
        if hour != i/2:
            raise ValueError(f'Unexpected acquisition time for {burst}')
        meta = ET.parse(root/'movie'/f'{burst}__companion.ome').find('.//{*}Pixels')
        dims = tuple(int(meta.attrib['Size'+axis]) for axis in 'XYZC')
        if dims != (1024, 1024, 41, 1) or any(meta.attrib['PhysicalSize'+axis+'Unit'] != 'µm' for axis in 'XYZ'):
            raise ValueError(f'Unexpected geometry or units for {burst}')
        dx, dy, dz = (float(meta.attrib['PhysicalSize'+axis]) for axis in 'XYZ')
        with tifffile.TiffFile(f) as tif:
            if len(tif.pages) != dims[2] or any(page.shape != dims[:2] or page.dtype != np.uint16 for page in tif.pages):
                raise ValueError(f'Incomplete or unexpected stack {f}')
            a = np.stack([corrected_plane(pg.asarray()) for pg in tif.pages]).astype('float32')
        with f.open('rb') as stream:
            digest = hashlib.file_digest(stream, 'sha256').hexdigest()
        tissue_face = []
        for face in a[[0, -1]]:
            labels, count = ndimage.label(face > 2.)
            tissue_face.append(int(np.bincount(labels.ravel())[1:].max()) if count else 0)
        v = TRACES.get(hour)
        status = 'no distinct macroscopic cavity on central slice'
        if hour in (4., 4.5):
            status = 'visible cavity, far wall unresolved on central slice'
        if hour == 6.5:
            status = 'small candidate, lower wall ambiguous on central slice'
        if v:
            status = 'visible cortical boundary traced on central slice'
        row = dict(burst=burst, time_h=hour, sha256=digest, dx_um=dx, dy_um=dy, dz_um=dz,
                   size_z=dims[2], within_burst_frames=meta.attrib['SizeT'],
                   within_burst_step_s=meta.attrib['TimeIncrement'], central_z_zero_based=20,
                   first_z_largest_bright_area_um2=tissue_face[0]*BLOCK**2*dx*dy,
                   last_z_largest_bright_area_um2=tissue_face[1]*BLOCK**2*dx*dy,
                   central_status=status, central_cavity_area_um2=area(v, dx*dy) if v else None)
        for threshold in (1.5, 1.8, 2.1):
            key = f'component_{threshold:.1f}'
            row[key+'_qc'], row[key+'_um3'] = 'no manual seed', None
            if v:
                x, y = np.mean(v, axis=0).astype(int)
                seed = (20, (y-Y0)//BLOCK, (x-X0)//BLOCK)
                row[key+'_qc'], row[key+'_um3'] = cavity_component(a, seed, threshold, BLOCK**2*dx*dy*dz)
                if hour == 3.5 and threshold == 1.8:
                    save_orthogonal_check(a, seed, dx, dy, dz, out)
        rows.append(row)
        plane = a[20]
        bright = np.clip((plane+.4)/(np.percentile(plane, 99.4)+.4), 0, 1)**.7
        tile = Image.fromarray((255*bright).astype('uint8')).convert('RGB').resize((290, 330))
        paint = ImageDraw.Draw(tile)
        if v:
            coords = [((x-X0)/2, (y-Y0)/2) for x, y in v]
            paint.line(coords+[coords[0]], fill='#00e5ba', width=2)
        paint.line([(12, 314), (12+10/(2*dx), 314)], fill='white', width=3)
        xoff, yoff = (i % 4)*290, (i // 4)*356
        montage.paste(tile, (xoff, yoff+22))
        artist.text((xoff+3, yoff+3), f'{hour:g} h', fill='white')
    with (out/'measurements.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    montage.save(out/'central_sections.png')
    provenance = {
        'accession': 'S-BIAD1193', 'embryo': '200907_e4',
        'scope': 'single-observer development measurements',
        'protocol_sha256': hashlib.sha256((root/'blastocyst_first_tests_protocol.md').read_bytes()).hexdigest(),
        'analysis_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'raw_manifest': 'selected_source_urls.txt',
        'time_h': 'hours since first recorded burst',
        'central_area': 'manual polygon on native optical section 21; blank indicates an unscored area',
        'sensitivity': '26-connected low-intensity components from the polygon centroid, thresholds in background-subtracted camera counts',
        'figure': '10 µm scale bar in each tile, green outline is the traced wall',
        'source_credit': 'Schliffka et al., S-BIAD1193, CC BY-NC-SA',
    }
    (out/'provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study_root', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    analyse(args.study_root, args.output)
