from dataclasses import replace
from zipfile import ZipFile
import numpy as np
import pytest
from embryo.doublet_calibration import workbook,sessions,rim_area,manufactured,exchange_check
from embryo.surface_contact_screen import Settings
from embryo import surface_contact_3d as model


def test_workbook_reads_source_cells_without_executing_formula(tmp_path):
    p=tmp_path/'test.xlsx';ns='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
    with ZipFile(p,'w') as z:
        z.writestr('xl/workbook.xml',f'<workbook xmlns="{ns}" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets><sheet name="Sheet" r:id="r1"/></sheets></workbook>')
        z.writestr('xl/_rels/workbook.xml.rels','<Relationships><Relationship Id="r1" Target="worksheets/sheet1.xml"/></Relationships>')
        z.writestr('xl/sharedStrings.xml',f'<sst xmlns="{ns}"><si><t>Embryo</t></si></sst>')
        z.writestr('xl/worksheets/sheet1.xml',f'<worksheet xmlns="{ns}"><sheetData><row r="1"><c r="A1" t="s"><v>0</v></c><c r="D1"><f>1+1</f><v>2</v></c><c r="F1" t="inlineStr"><is><t>literal</t></is></c></row></sheetData></worksheet>')
    assert workbook(p)=={'Sheet':{1:{'A':'Embryo','D':2.,'F':'literal'}}}


def test_session_reconstruction_rejects_summary_drift():
    a={1:{},2:dict(A='E1',B=1.,D=100.,E=2.,F='E1',G=1.,H=100.,K=2.,N=1.)}
    assert sessions(a)[('E1',1)]['count']==1
    a[2]['K']=3.
    with pytest.raises(ValueError,match='summary mismatch'):sessions(a)


@pytest.mark.parametrize('area',[0.,.001,1.,100.])
def test_conservative_exchange_matches_analytic_unequal_volumes(area):
    records=exchange_check(area,[.02,.05],.3)
    assert all(x['passed'] for x in records.values())
    assert records['membrane_P1']['decay_rate']==pytest.approx(area*(1/.02+1/.05))
    assert records['bulk_D1']['g']==pytest.approx(area/.3)


def test_rim_exact_linear_profile_circle_and_empty():
    c=Settings(dx=.014,radial_extent=.21,axial_half_extent=.28)
    x,y,z=model.coordinates(c);radius=.1
    medium=np.broadcast_to((.5+(np.sqrt(x[:,None,None]**2+y[None,:,None]**2)-radius)),(len(x),len(y),len(z))).copy()
    a=rim_area(medium,c)
    assert a['resolved'] and abs(a['area']/(np.pi*radius**2)-1)<.01
    assert rim_area(np.ones_like(medium),c)['area']==0
    assert not rim_area(np.zeros_like(medium),c)['resolved']


def test_manufactured_gaps_have_simplex_and_lose_dominant_contact():
    c=Settings(dx=.014,radial_extent=.21,axial_half_extent=.28)
    for gap in [0.,.25*c.epsilon,4*c.epsilon]:
        p=manufactured(c,.1,gap)
        np.testing.assert_allclose(p.sum(0),1.,atol=3e-16)
        assert p.min()>=-3e-16
    assert rim_area(p[2],c,1/3)['area']==0


def test_rim_rejects_shape_mismatch():
    with pytest.raises(ValueError):rim_area(np.zeros((2,2,2)),Settings())


def runner():
    import importlib.util
    from pathlib import Path
    p=Path(__file__).resolve().parents[1]/'archive/study-runs/2026-11-08-doublet-calibration/run.py'
    spec=importlib.util.spec_from_file_location('calibration_test_runner',p);w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w);return w


def test_target_panel_physics_and_source_clock_controls():
    w=runner();c=w.read(w.CONFIG);panel=w.jobs(c)
    assert len(panel)==len({x['key'] for x in panel})==4
    assert {x['settings']['dx'] for x in panel}=={.014,.0105}
    assert {x['dt'] for x in panel}=={.00046875,.000234375}
    assert all(x['gain']==w.read(w.HERE/'experimental_target.json')['free_gain'] for x in panel)
    with pytest.raises(ValueError):w.jobs(dict(c,end=60.))


def test_target_is_median_of_embryos_not_contacts(monkeypatch):
    from embryo import doublet_calibration as cal
    cm={('a',1):dict(tension=2.,angle=100.,count=100),('b',1):dict(tension=2.,angle=120.,count=1)}
    cc={('a',1):dict(tension=1.,angle=100.,count=100),('b',1):dict(tension=.5,angle=120.,count=1)}
    monkeypatch.setattr(cal,'workbook',lambda _:dict(ExtendedDataFig1f=cm,ExtendedDataFig1g=cc))
    monkeypatch.setattr(cal,'sessions',lambda x:x)
    r=cal.experimental_target('unused')
    assert r['alpha']==.375 and r['free_gain']==2 and r['n_embryos']==2
    assert not r['independent_angle_validation']


def test_contact_panel_count_and_failed_geometry_survive_reporting(tmp_path,monkeypatch):
    w=runner();c=w.read(w.CONFIG);root=tmp_path/'target';roots=[tmp_path/'old',tmp_path/'refined'];c['accepted_roots']=list(map(str,roots))
    for i,folder in enumerate([*roots,root]):
        folder.mkdir();panel=[]
        if i<2:
            for stretch in [1.,1.08]:
                for dt in [.0009375,.00046875]:
                    s=Settings(dx=.014 if i==0 else .0105,free_gain=2.)
                    panel.append(dict(key=f'{stretch}_{dt}',gain=2.,stretch=stretch,settings=w.asdict(s),dt=dt))
        else:panel=w.jobs(c)
        w.write(folder/'protocol.json',dict(config=c,jobs=panel,pins={}))
        for j in panel:
            out=folder/'cases'/j['key'];out.mkdir(parents=True)
            np.savez(out/'late_fields.npz',**{f'p{k:04d}':np.zeros((3,2,2,2)) for k in range(90,101)})
    monkeypatch.setattr(w.cal,'manufactured_screen',lambda:dict(planar_passed=True,exchange_passed=True,sharp_area_passed={'overlap':True},gap_passed={'overlap':False}))
    def contact(p,s):
        a=dict(resolved=True,area=1.)
        return dict(overlap_area=1.,volumes=[1.,2.],separation=1.,rim_half=a,dominance=a,rim_half_128=a,dominance_128=a,cap_area=1.)
    monkeypatch.setattr(w.cal,'contact_readout',contact)
    r=w.contact_audit(root);w.write(tmp_path/'contact_review.json',r)
    assert len(r['cases'])==12 and len(r['comparisons'])==12
    assert r['numerical_reproducibility_passed'] and not r['sharp_contact_calibration_passed']
    assert not r['developmental_integration_allowed']
    assert w.read(tmp_path/'contact_review.json')==r
