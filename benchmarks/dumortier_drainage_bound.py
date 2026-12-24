"""Digitize a published Fig. 1B interval and evaluate a conditional slit-flow bound."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from PIL import Image
from embryo.reporting import write_json


def digitize(figure):
    """Use plot-axis positions in the 360 dpi crop described in the assessment."""
    pixels = np.asarray(Image.open(figure).convert('RGB'))
    if pixels.shape[:2] != (824,1033):
        raise ValueError('Expected the registered Figure 1B raster crop')
    x_start,x_end = 158.5,735.5
    bottom,top = 748.5,71.5
    rows = []
    for minute in (260,320):
        x = round(x_start+(x_end-x_start)*minute/400)
        areas = []
        for color,axis_top in [((0,176,240),30),((112,48,160),1200)]:
            ys = np.flatnonzero(np.all(pixels[72:738,x] == color,axis=1))+72
            runs = np.split(ys,np.flatnonzero(np.diff(ys)>1)+1)
            # At 320 min the cyan fit is above the separate cyan marker.
            fit = runs[0]
            if not len(fit):
                raise ValueError(f'No visible curve at {minute} min, color {color}')
            areas.append(float((bottom-np.median(fit))*axis_top/(bottom-top)))
        rows.append(dict(minute=minute,multicellular_um2=areas[0],blastocoel_um2=areas[1]))
    return rows


def slit_flux(gap_nm, pressure_pa, aspect=1., viscosity=.001):
    """Return volume per minute in cubic micrometers from SI units."""
    return ((gap_nm*1e-9)**3 * pressure_pa * aspect/(12*viscosity))*60e18


def aperture_required(volume_per_minute, pressure_pa, aspect=1., viscosity=.001):
    return 100*(volume_per_minute/slit_flux(100,pressure_pa,aspect,viscosity))**(1/3)


def run(figure, output):
    output.mkdir(parents=True,exist_ok=True)
    rows = digitize(figure)
    elapsed = rows[1]['minute']-rows[0]['minute']
    rates = {key:(rows[1][key]-rows[0][key])/elapsed for key in ('multicellular_um2','blastocoel_um2')}
    examples = []
    for pressure in (10,100):
        for aspect in (.25,1.,4.):
            for effective_depth in (1.,5.,10.):
                examples.append(dict(pressure_pa=pressure,width_over_length=aspect,
                    assumed_effective_depth_um=effective_depth,
                    required_nm={key:aperture_required(abs(rate)*effective_depth,pressure,aspect)
                                 for key,rate in rates.items()}))
    write_json(output/'bounds.json',dict(
        scope='Figure 1B curves, pair adjacency and volumetric balance unresolved',
        rates_um2_per_min=rates,
        example_capacity_um3_per_min=[dict(gap_nm=h,pressure_pa=p,flux=slit_flux(h,p))
            for h in (20,50,100) for p in (10,100)],
        illustrative_required_gaps=examples,
        crop_sha256=hashlib.sha256(figure.read_bytes()).hexdigest()))
    with (output/'traces.csv').open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('figure',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    run(args.figure,args.output)
