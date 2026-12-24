import zipfile
import pytest

from benchmarks import blastocyst_stage5_prediction as bsp


def test_lock_boundary_blocks_all_heldout_resources():
    for forbidden in [
        'https://ressources.curie.fr/frackening/Fig%204%20-%20S8/mMyh9Chimeras.xlsx',
        'https://ressources.curie.fr/frackening/Fig%202%20-%20S8/mCdh1Chimeras.xlsx',
        '41556_2024_1501_MOESM21_ESM.xlsx',
        'SchliffkaF_3/Contractility_chimeras/mMyh9_WT/e4.tif',
        'SchliffkaF_2/longterm_Ouabain_EIPA_treatment/DMSO/e1.tif',
        '/mnt/data4/november/201123_e1/t0001_Channel_1.tif',
    ]:
        with pytest.raises(PermissionError, match='forbidden during lock phase'):
            bsp.guard_lock_boundary(forbidden)

    # Independent calibration resources are permitted
    bsp.guard_lock_boundary(bsp.CURIE_TENSION_URL)
    bsp.guard_lock_boundary(bsp.CURIE_CURVATURE_URL)


def test_sparse_xlsx_parser_preserves_column_alignment(tmp_path):
    xlsx = tmp_path / 'sparse.xlsx'
    with zipfile.ZipFile(xlsx, 'w') as zf:
        zf.writestr(
            'xl/workbook.xml',
            '<?xml version="1.0"?>'
            '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            '<sheets><sheet name="Chimera" sheetId="1" r:id="rId1"/></sheets></workbook>',
        )
        zf.writestr(
            'xl/_rels/workbook.xml.rels',
            '<?xml version="1.0"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Target="worksheets/sheet1.xml"/></Relationships>',
        )
        zf.writestr(
            'xl/sharedStrings.xml',
            '<?xml version="1.0"?>'
            '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<si><t>Embryo</t></si><si><t>Condition</t></si><si><t>Lumen side</t></si>'
            '<si><t>mMyh9/WT</t></si><si><t>mMyh9</t></si></sst>',
        )
        # Row 2 deliberately omits cell B2 to test sparse column indexing (A2='e1', C2='mMyh9')
        zf.writestr(
            'xl/worksheets/sheet1.xml',
            '<?xml version="1.0"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<sheetData>'
            '<row r="1"><c r="A1" t="s"><v>0</v></c><c r="B1" t="s"><v>1</v></c><c r="C1" t="s"><v>2</v></c></row>'
            '<row r="2"><c r="A2" t="inlineStr"><is><t>e1</t></is></c><c r="C2" t="s"><v>4</v></c></row>'
            '<row r="3"><c r="A3" t="inlineStr"><is><t>e2</t></is></c><c r="B3" t="s"><v>3</v></c><c r="C3" t="s"><v>4</v></c></row>'
            '</sheetData></worksheet>',
        )

    parsed = bsp.parse_xlsx_workbook(xlsx)
    assert parsed['Chimera'] == [
        ['Embryo', 'Condition', 'Lumen side'],
        ['e1', '', 'mMyh9'],
        ['e2', 'mMyh9/WT', 'mMyh9'],
    ]


def test_score_refuses_without_prior_lock_or_on_tampered_protocol(tmp_path):
    with pytest.raises(FileNotFoundError, match='Must execute `lock` phase'):
        bsp.score_heldout(tmp_path, bsp.FIRST_TESTS_ROOT)

    # Create fake lock with mismatched protocol hash and verify score rejects it
    (tmp_path / 'protocol.md').write_text('tampered')
    bsp.write_immutable_json(tmp_path / 'locked_predictions.json', {
        'study': 'test',
        'heldout_files_opened': False,
        'protocol_sha256': '00' * 32,
        'power_network_sha256': bsp.sha256_file(bsp.Path(bsp.__file__).resolve().parent / 'blastocyst_power_network.py'),
    })
    with pytest.raises(ValueError, match='Protocol changed after lock'):
        bsp.score_heldout(tmp_path, bsp.FIRST_TESTS_ROOT)


def test_paired_dumortier_chimera_block_parser_and_scorer():
    rows = [
        ['Date', 'Embryo', 'Genotype', 'Mural TE', 'Polar TE', 'ICM', '', 'Date', 'Embryo', 'Genotype', 'Mural TE', 'Polar TE', 'ICM'],
        ['180412', 'e1', 'mTmG', '10', '3', '7', '', '180419', 'e1', 'mMyh9', '18', '1', '3'],
        ['', '', 'mG', '10', '3', '7', '', '', '', 'mG', '10', '4', '14'],
        ['180412', 'e2', 'mTmG', '8', '4', '8', '', '180419', 'e2', 'mMyh9', '9', '2', '4'],
        ['', '', 'mG', '12', '2', '6', '', '', '', 'mG', '9', '3', '16'],
    ]
    blocks = bsp.parse_dumortier_paired_blocks(rows, 'Dumortier_2019_mMyh9Chimeras')
    assert len(blocks) == 2
    assert blocks[0]['condition'] == 'mTmG/mG'
    assert blocks[1]['condition'] == 'mMyh9/mG'

    sham = bsp.summarize_paired_chimera_block(blocks[0], pred_p=0.9286, pred_geom=0.5, is_contractility_target=False)
    assert sham['n_embryos'] == 2
    assert sham['raw_mural_te_majority']['obs_midpoint_fraction'] == pytest.approx(0.25)

    target = bsp.summarize_paired_chimera_block(blocks[1], pred_p=0.9286, pred_geom=0.5, is_contractility_target=True)
    assert target['n_embryos'] == 2
    assert target['cavity_pole_dipole']['obs_midpoint_fraction'] == pytest.approx(1.0)
    assert target['raw_mural_te_majority']['obs_midpoint_fraction'] == pytest.approx(0.75)
    assert target['passes_dipole_gate'] is True
    assert target['beats_geometry_baseline'] is True

