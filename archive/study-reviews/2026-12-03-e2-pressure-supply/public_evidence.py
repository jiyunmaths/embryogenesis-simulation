"""Audit the e2 imaging channels, the independent tracer movie and published pressure records."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from xml.etree import ElementTree
from zipfile import ZipFile

import numpy as np


URL_SCHLIFFKA='https://static-content.springer.com/esm/art%3A10.1038%2Fs41556-024-01501-z/MediaObjects/'
URL_CHAN='https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1309-x/MediaObjects/'
E2=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-stage5-prediction-v1/evaluation_raw/november_lightsheet/201123_e2')


def file_hash(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def pressure_records(path):
    with ZipFile(path) as book:
        strings=[''.join(s.itertext()) for s in ElementTree.fromstring(book.read('xl/sharedStrings.xml'))]
        records=[]
        for i in (1,2):
            rows=ElementTree.fromstring(book.read(f'xl/worksheets/sheet{i}.xml')).findall('.//{*}row')
            heading=strings[int(rows[0].findtext('.//{*}v'))]
            assert heading==f'Pressure measurement for representative embryo {i}'
            samples=[]
            for row in rows:
                cells=[c.findtext('{*}v') for c in row.findall('{*}c') if c.get('t','n')=='n'
                       and c.get('r')[0] in ('A','B')]
                if len(cells)==2 and None not in cells:
                    samples.append(tuple(map(float,cells)))
            t,p=np.array(samples).T
            np.testing.assert_allclose(t, np.arange(3001)/100, atol=1e-8)
            bins=[float(np.median(p[(t>=a)&(t<a+5)])) for a in range(0,30,5)]
            records.append(dict(label=heading, n=len(t), duration_s=float(t[-1]), bin_medians_Pa=bins))
        return records


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    args=parser.parse_args()
    directory=args.directory
    ome=[]
    for stem in ('20201124_083513_05','20201124_090513_05','20201124_093513_04'):
        path=E2/(stem+'__companion.ome')
        p=ElementTree.parse(path).find('.//{*}Pixels')
        ome.append(dict(burst=stem,sha256=file_hash(path),
                       channels=[c.get('Name') for c in p.findall('{*}Channel')],
                       z=int(p.get('SizeZ')),frames=int(p.get('SizeT')),step_s=float(p.get('TimeIncrement'))))
        assert p.get('SizeC')=='1' and p.get('TimeIncrementUnit')=='s'
    tracer=directory/'tracer.avi'
    stream=json.loads(subprocess.check_output(['ffprobe','-v','error','-show_entries',
        'stream=width,height,nb_frames,r_frame_rate','-of','json',str(tracer)]))['streams'][0]
    assert int(stream['nb_frames'])==61
    pressure=directory/'chan-ed2.xlsx'
    record=dict(e2=ome,archive='https://doi.org/10.6019/S-BIAD1193',
                catalog_sha256=file_hash(directory/'catalog.json'),
                tracer=dict(url=URL_SCHLIFFKA+'41556_2024_1501_MOESM6_ESM.avi',sha256=file_hash(tracer),
                            stream=stream,acquisition_step_s=5),
                pressure=dict(url=URL_CHAN+'41586_2019_1309_MOESM20_ESM.xlsx',sha256=file_hash(pressure),
                              bin_starts_s=list(range(0,30,5)),records=pressure_records(pressure)))
    (directory/'public_evidence.json').write_text(json.dumps(record,indent=2)+'\n')


if __name__=='__main__': main()
