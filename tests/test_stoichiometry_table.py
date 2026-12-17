"""The oligomer table: adduct fits and their settings (src/render/adducts.py),
its data (src/render/stoichiometry_view.py, drawn by openms-insight's
OligomerTable) and the structure it picks."""
import json

import pytest

from src.parse import stoichiometry
from src.render import adducts, stoichiometry_view
from src.render.structure import StructureStore, apply_structure_action

UNITS = [{'name': 'Na⁺', 'mass': 21.982}, {'name': 'K⁺', 'mass': 37.956}]


# ---- adducts.explain -------------------------------------------------------

def test_explain_bare_within_tolerance():
    assert adducts.explain(-1.0, UNITS) == [{'label': 'bare', 'n': 0, 'mass': 0.0, 'error': -1.0}]


def test_explain_unknown_and_lighter():
    assert adducts.explain(None, UNITS) is None
    assert adducts.explain(float('nan'), UNITS) is None
    assert adducts.explain(-40.0, UNITS) == []


def test_explain_combinations_sorted_by_units():
    fits = adducts.explain(2 * 21.982 + 37.956 + 0.4, UNITS, tolerance=1.0)
    assert fits[0]['label'] == '2 Na⁺ + K⁺'
    assert fits[0]['n'] == 3
    assert fits[0]['error'] == pytest.approx(0.4, abs=0.01)
    assert [f['n'] for f in fits] == sorted(f['n'] for f in fits)


def test_explain_respects_max_units():
    assert adducts.explain(4 * 21.982, UNITS, tolerance=0.5, max_units=3) == []
    assert adducts.explain(4 * 21.982, UNITS, tolerance=0.5, max_units=4)[0]['label'] == '4 Na⁺'


def test_explain_skips_bad_units():
    assert adducts.explain(21.98, [{'name': 'x'}, {'mass': 'a', 'name': 'y'}] + UNITS,
                           tolerance=0.1)[0]['label'] == 'Na⁺'


# ---- ligands from UniProt --------------------------------------------------

def test_ligand_names_cofactors_binding_sites_and_atp():
    entry = {
        'comments': [{'type': 'COFACTOR', 'cofactors': [
            {'name': 'Zn(2+)', 'dbReference': {'type': 'ChEBI', 'id': 'CHEBI:29105'}}]}],
        'features': [{'type': 'BINDING', 'ligand': {
            'name': 'NAD(+)', 'dbReference': {'name': 'ChEBI', 'id': 'CHEBI:57540'}}},
            {'type': 'DOMAIN'}],
        'keywords': [{'value': 'ATP-binding'}],
    }
    names = adducts._ligand_names(entry)
    assert names['Zn(2+)'] == 'CHEBI:29105'
    assert names['NAD(+)'] == 'CHEBI:57540'
    assert {'ATP', 'ADP'} <= set(names)


class _Response:
    def __init__(self, data):
        self._data = data

    def raise_for_status(self):
        pass

    def json(self):
        return self._data


class _Session:
    def __init__(self, routes):
        self.routes = routes

    def get(self, url, **_):
        return _Response(self.routes[url])


def test_fetch_ligands_with_chebi_masses():
    protein = {'features': [{'type': 'BINDING', 'ligand': {
        'name': 'NAD(+)', 'dbReference': {'name': 'ChEBI', 'id': 'CHEBI:57540'}}}]}
    session = _Session({
        adducts.PROTEINS_API.format(accession='P61889'): protein,
        # NAD(1-) as ChEBI gives it: the proton comes back
        adducts.CHEBI_API.format(id='57540'): {'chemical_data': {'monoisotopic_mass': '662.1019', 'charge': -1}},
    })
    ligands = adducts.fetch_ligands('sp|P61889|MDH_ECOLI', session=session)
    assert ligands == [{'name': 'NAD(+)', 'mass': pytest.approx(663.109, abs=0.001), 'chebi': '57540'}]


def test_fetch_ligands_reports_progress():
    protein = {'keywords': [{'value': 'ATP-binding'}]}
    session = _Session({
        adducts.PROTEINS_API.format(accession='P00001'): protein,
        adducts.CHEBI_API.format(id='15422'): {'chemical_data': {'monoisotopic_mass': '507.0', 'charge': 0}},
        adducts.CHEBI_API.format(id='16761'): {'chemical_data': {'monoisotopic_mass': '427.0', 'charge': 0}},
    })
    progress = {}
    assert len(adducts.fetch_ligands('P00001', session=session, progress=progress)) == 2
    assert progress == {'done': 2, 'total': 2}


def test_fetch_ligands_async_runs_in_the_background(monkeypatch):
    import threading

    release = threading.Event()

    def slow(accession, session=None, progress=None):
        progress.update(done=0, total=2)
        release.wait(5)
        progress['done'] = 2
        return [{'name': 'ATP', 'mass': 507.0, 'chebi': '15422'}]

    monkeypatch.setattr(adducts, 'fetch_ligands', slow)
    first = adducts.fetch_ligands_async('sp|Q00001|X_HUMAN')
    assert first['status'] == 'loading'
    running = adducts.lookups_running(['Q00001', 'P99999'])
    assert list(running) == ['Q00001']
    assert adducts.lookup_share(running) == 0.0
    release.set()
    done = adducts.fetch_ligands_async('Q00001', wait=5)
    assert done == {'status': 'done', 'ligands': [{'name': 'ATP', 'mass': 507.0, 'chebi': '15422'}]}
    assert adducts.lookups_running(['Q00001']) == {}


def test_fetch_ligands_async_reports_a_failure(monkeypatch):
    import requests

    def offline(accession, session=None, progress=None):
        raise requests.ConnectionError('no route to host')

    monkeypatch.setattr(adducts, 'fetch_ligands', offline)
    result = adducts.fetch_ligands_async('Q00002', wait=5)
    assert result['status'] == 'failed'
    assert 'no route' in result['error']


def test_lookup_share_unknown_until_every_protein_answered():
    assert adducts.lookup_share({'A': {'done': 0, 'total': None}, 'B': {'done': 1, 'total': 2}}) is None
    assert adducts.lookup_share({'A': {'done': 1, 'total': 4}}) == 0.25
    assert adducts.lookup_share({'A': {'done': 0, 'total': 0}}) == 1.0


# ---- settings --------------------------------------------------------------

def test_validate_clamps_and_drops_bad_values():
    s = adducts.validate({'tolerance': 500, 'max_units': 0, 'custom': [
        {'name': 'Mg', 'mass': 22}, {'name': '', 'mass': 1}, {'name': 'neg', 'mass': -3}, 'x'],
        'picks': {'a|1|0': 2, 'b|1|0': True, 'c|1|0': 'x'}})
    assert s['tolerance'] == 50.0
    assert s['max_units'] == 1
    assert s['custom'] == [{'name': 'Mg', 'mass': 22.0, 'on': True}]
    assert s['picks'] == {'a|1|0': 2}
    assert adducts.validate({'tolerance': 'x'})['tolerance'] == adducts.DEFAULTS['tolerance']
    assert adducts.validate({'calibration_ppm': 500})['calibration_ppm'] == 100.0
    assert adducts.validate({'calibration_ppm': 'x'})['calibration_ppm'] == 0.0


def test_settings_round_trip(tmp_path):
    s = adducts.load_settings(tmp_path)
    assert s == adducts.default_settings()
    s['custom'] = [{'name': 'Mg²⁺', 'mass': 21.969, 'on': True}]
    s = adducts.store_ligands(s, 'sp|P61889|MDH_ECOLI', [{'name': 'NAD(+)', 'mass': 663.109, 'chebi': '57540'}])
    adducts.save_settings(tmp_path, s)
    again = adducts.load_settings(tmp_path)
    assert again['custom'] == s['custom']
    assert again['ligands']['P61889'][0]['name'] == 'NAD(+)'
    assert adducts.missing_ligands(again, ['sp|P61889|MDH_ECOLI', 'P09372']) == ['P09372']


def test_units_for_only_ticked_and_own_ligands():
    s = adducts.default_settings()
    s['common'][0]['on'] = False
    s['ligands'] = {'P61889': [{'name': 'NAD(+)', 'mass': 663.1, 'on': True}],
                    'P09372': [{'name': 'ATP', 'mass': 507.0, 'on': True}]}
    names = {u['name'] for u in adducts.units_for(s, ['sp|P61889|MDH_ECOLI'])}
    assert 'NAD(+)' in names and 'ATP' not in names and 'Na⁺' not in names


def test_store_ligands_keeps_ticks():
    s = adducts.store_ligands(adducts.default_settings(), 'P61889', [{'name': 'NAD(+)', 'mass': 663.1}])
    s['ligands']['P61889'][0]['on'] = False
    s = adducts.store_ligands(s, 'P61889', [{'name': 'NAD(+)', 'mass': 663.1}, {'name': 'X', 'mass': 9}])
    assert [u['on'] for u in s['ligands']['P61889']] == [False, True]


def test_picked():
    s = adducts.default_settings()
    fits = [{'label': 'a'}, {'label': 'b'}]
    assert adducts.picked(s, 'd', 1, 0, None) is None
    assert adducts.picked(s, 'd', 1, 0, fits) == 0
    s['picks'][adducts.pick_key('d', 1, 0)] = -1
    assert adducts.picked(s, 'd', 1, 0, fits) == -1
    s['picks'][adducts.pick_key('d', 1, 0)] = 5
    assert adducts.picked(s, 'd', 1, 0, fits) == 0


# ---- the table's data ------------------------------------------------------

MASS = 32317.0  # one MDH


def _peaks(mass, charges, intensity=1000.0):
    return sorted([[(mass + z * stoichiometry_view.PROTON) / z, intensity] for z in charges]
                  + [[500.0, 5.0], [9000.0, 5.0]])


def test_window_peak():
    peaks = [[100.0, 5.0], [101.0, 50.0], [102.0, 20.0], [200.0, 999.0]]
    assert stoichiometry_view.window_peak(peaks, 100.5, 102.5) == 101.0
    assert stoichiometry_view.window_peak(peaks, 300, 400) is None
    assert stoichiometry_view.window_peak(peaks, None, 400) is None


def test_charge_states_found_missing_and_shared():
    dimer = 2 * MASS
    peaks = _peaks(dimer, [15, 16, 18])
    sp = stoichiometry_view.charge_states(peaks, dimer, 16, k=2)
    states = {s['z']: s for s in sp['states']}
    assert set(states) == set(range(13, 20))
    assert states[16]['role'] == 'own' and states[16]['found'] == 1000.0
    assert states[18]['role'] == 'shared' and states[18]['found'] == 1000.0
    assert states[17]['role'] == 'state' and states[17]['found'] is None
    assert sp['low'] < states[19]['mz'] and sp['high'] > states[13]['mz']
    assert stoichiometry_view.charge_states([], dimer, 16) is None
    assert stoichiometry_view.charge_states(peaks, None, 16) is None


def _spectrum_row():
    return {
        'Scan': 1, 'IsolationLow': 4040.0, 'IsolationHigh': 4045.0, 'Chance': 0.005,
        'Accessions': {'MDH': 'P61889'},
        'Rows': [
            {'kind': 'isolated', 'copies': [['MDH', 1]], 'composition': '1 MDH', 'charge': 8,
             'mass': MASS + 22.0, 'delta': 22.0, 'chance': 0.0, 'best': True, 'k': 1},
            {'kind': 'ms1', 'copies': [['MDH', 2]], 'composition': '2 MDH', 'charge': 16,
             'mass': 2 * MASS, 'delta': None, 'chance': 0.005, 'k': 2, 'inside': False},
        ],
    }


def test_table_payload():
    row = _spectrum_row()
    peaks = _peaks(MASS, [7, 8, 9]) + [[4041.0, 3000.0]]
    fits = [{'label': 'Na⁺', 'n': 1, 'mass': 21.982, 'error': 0.02}]
    payload = stoichiometry_view.table_payload(
        row, sorted(peaks), lambda i, delta: (fits, 0) if i == 0 else (None, None),
        lambda i, r: [{'id': 'alphafold', 'label': 'AlphaFold', 'kind': 'alphafold'}], selected=(1, 'alphafold'))
    first, second = payload['rows']
    assert payload['window'] == {'low': 4040.0, 'high': 4045.0, 'peak': 4041.0} and payload['has_ms1']
    assert payload['caption'] == 'Scan 1 · chance 0.005'
    assert [r['group'] for r in payload['rows']] == ['Isolated ion', 'Larger complexes in MS1']
    assert first['in_window'] and second['in_window']
    assert payload['selected'] == [1, 'alphafold']
    assert first['copies'] == [['MDH', 1, stoichiometry_view.PROTEIN_COLORS[0]]]
    assert first['mz'] == pytest.approx((MASS + 22.0 + 8 * stoichiometry_view.PROTON) / 8, abs=0.001)
    assert first['shifted'] == pytest.approx(first['mz'] + 21.982 / 8, abs=0.001)
    # 2 MDH at 16+ lands where 1 MDH at 8+ does, with twice the offset
    assert second['window_charge'] == 16 and second['charge'] == 16
    assert second['mz'] == pytest.approx(first['mz'], abs=0.001)
    assert second['delta'] == pytest.approx(2 * first['delta'])
    assert second['shifted'] is None and second['inside'] is False
    assert second['spectrum']['states'][3]['role'] == 'own'


def test_window_placement_on_one_scale():
    row = _spectrum_row()
    row['Rows'][1]['charge'] = 15  # the charge MS1 saw it at does not move it in the window
    seen = {}

    def fits_of(i, delta):
        seen[i] = delta
        return None, None

    payload = stoichiometry_view.table_payload(row, [], fits_of, lambda i, r: [], calibration_ppm=10.0)
    first, second = payload['rows']
    assert second['window_charge'] == 16 and second['charge'] == 15
    assert second['mz'] == pytest.approx(first['mz'], abs=0.001)
    # a calibration moves the window and changes every offset in step
    assert payload['window']['low'] == pytest.approx(4040.0 * (1 - 1e-5))
    assert first['delta'] == pytest.approx(22.0 - 4042.5 * 1e-5 * 8, abs=0.01)
    assert second['delta'] == pytest.approx(2 * first['delta'], abs=0.01)
    assert seen == {0: first['delta'], 1: second['delta']}


def test_a_row_outside_the_window_is_placed_too():
    row = _spectrum_row()
    row['Rows'][0]['delta'] = 200.0
    row['Rows'][0]['mass'] = MASS - 156.0
    payload = stoichiometry_view.table_payload(row, [], lambda i, d: (None, None), lambda i, r: [])
    first, second = payload['rows']
    assert first['mz'] is not None and first['in_window'] is False
    assert second['in_window'] is False


def test_row_copies_and_colors():
    row = _spectrum_row()
    row['Rows'].append({'copies': [['GrpE', 2], ['DnaK', 1]]})
    colors = stoichiometry_view.protein_colors(row)
    assert list(colors) == ['MDH', 'GrpE', 'DnaK']
    assert len(set(colors.values())) == 3
    assert stoichiometry_view.row_copies({'copies': [['MDH', 2]]}, {'MDH': 'P61889'}) == {'P61889': 2}
    assert stoichiometry_view.row_copies({'copies': [['X', 1]]}, {'MDH': 'P61889'}) is None


# ---- names and caption -----------------------------------------------------

@pytest.mark.parametrize('name, short', [
    ('sp|P60844|AQPZ_ECOLI', 'AQPZ'), ('MDH', 'MDH'), ('sp|Q1|', ''), ('GrpE_ECOLI', 'GrpE'),
])
def test_short_name(name, short):
    assert stoichiometry_view.short_name(name) == short


def test_caption_and_headline():
    row = {'Scan': 7, 'Chance': 0.0123, 'BasedOn': 'MS1', 'Status': 'undetermined'}
    assert stoichiometry_view.caption_text(row) == 'Scan 7 · chance 0.012 · based on MS1'
    assert stoichiometry_view.caption_text({}) == ''
    payload = stoichiometry_view.table_payload(row, [], lambda i, d: (None, None), lambda i, r: [])
    assert payload['headline'] == 'undetermined' and payload['rows'] == []


# ---- structure the chips pick ----------------------------------------------

@pytest.mark.parametrize('source, ok', [
    ('complex:3hhp:1', True), ('complex:5kka:2', True), ('pdb:9wxs:A', True),
    ('alphafold', True), ('complex:3hhp', False), ('complex:3hhp:1;rm', False),
])
def test_chip_sources_are_accepted(tmp_path, source, ok):
    store = StructureStore(tmp_path)
    changed, _ = apply_structure_action(store, {'op': 'source', 'accession': 'sp|P61889|MDH_ECOLI', 'source': source})
    assert changed is ok


# ---- MS1 peaks file --------------------------------------------------------

def test_peaks_round_trip(tmp_path):
    peaks = [[1000.5, 12.0], [2000.25, 3.5]]
    path = tmp_path / 'oligomer_ms1.tsv'
    stoichiometry.write_peaks(peaks, path)
    assert stoichiometry.read_peaks(path) == peaks
    assert stoichiometry.read_peaks(tmp_path / 'missing.tsv') == []
    (tmp_path / 'empty.tsv').write_text('')
    assert stoichiometry.read_peaks(tmp_path / 'empty.tsv') == []
    json.dumps(peaks)


def test_result_text_shows_entry_name_of_uniprot_header():
    from src.render.stoichiometry_view import result_text
    row = {'Result': '4 sp|P60844|AQPZ_ECOLI', 'Charge': 19}
    assert result_text(row) == '4 AQPZ_ECOLI at 19+'
    assert result_text({'Result': '2 GRPE_ECOLI + 1 DNAK_ECOLI', 'Charge': 21}) == \
        '2 GRPE_ECOLI + 1 DNAK_ECOLI at 21+'


# ---- the native MS1 spectrum (component native_ms1) ------------------------

def _peaks_for(mass, charges, intensity=1000.0):
    return [[(mass + z * stoichiometry.PROTON) / z, intensity] for z in charges]


def test_native_rows_and_kinds():
    rows = [{'kind': 'isolated', 'best': False, 'copies': [['A', 1]]},
            {'kind': 'isolated', 'best': True, 'copies': [['A', 2]]},
            {'kind': 'ms1', 'chance': 0.001}, {'kind': 'ms1', 'chance': 0.4}, {'kind': 'ms1', 'chance': None}]
    chosen = stoichiometry_view.native_rows({'Rows': rows})
    assert chosen[0] is rows[1] and chosen[1:] == rows[2:]
    assert [stoichiometry_view.native_kind(r) for r in chosen] == [
        stoichiometry_view.NATIVE_ISOLATED, stoichiometry_view.NATIVE_COMPLEX,
        stoichiometry_view.NATIVE_WEAK, stoichiometry_view.NATIVE_WEAK]
    assert stoichiometry_view.native_rows({'Rows': []}) == []


def test_native_peak_groups_label_measured_masses():
    monomer = 32337.0
    peaks = _peaks_for(2 * monomer, [15, 16, 17]) + _peaks_for(4 * monomer, [29, 31])
    row = {'Scan': 7, 'IonMz': (2 * monomer + 16 * stoichiometry.PROTON) / 16, 'Rows': [
        {'kind': 'isolated', 'best': True, 'copies': [['P61889|MDH_ECOLI', 2]], 'charge': 16,
         'mass': 2 * monomer, 'chance': 0.005, 'k': 2},
        {'kind': 'ms1', 'copies': [['P61889|MDH_ECOLI', 4]], 'charge': 31, 'mass': 4 * monomer,
         'chance': 0.3, 'k': 4},
        # Its only charge state falls on the dimer's 16+ peak: it shares that peak
        {'kind': 'ms1', 'copies': [['P61889|MDH_ECOLI', 3]], 'charge': 24, 'mass': 3 * monomer,
         'chance': 1.0, 'k': 3},
    ]}
    groups = stoichiometry_view.native_peak_groups(row, peaks)
    assert [g['label'] for g in groups] == ['64.7 kDa', '129.3 kDa', '97.0 kDa']
    # every complex keeps its peaks, also those it shares with another
    assert set(groups[2]['mzs']) <= set(groups[0]['mzs'])
    # ids name the rows, so a click opens the row; the isolated ion's picture
    # stands above its isolated charge state
    assert [g['id'] for g in groups] == ['7:0', '7:1', '7:2']
    assert groups[0]['anchor_mz'] == row['IonMz'] and 'anchor_mz' not in groups[1]
    assert stoichiometry_view.native_group_row('7:2', 7) == 2
    assert stoichiometry_view.native_group_row('8:2', 7) is None
    assert stoichiometry_view.native_group_row(None, 7) is None
    assert 16 in groups[0]['charges'] and len(groups[0]['mzs']) == len(groups[0]['charges'])
    # every complex found has the annotated colour; the spectrum colours the selected one
    assert {g['color'] for g in groups} == {stoichiometry_view.NATIVE_ANNOTATED}
    # the isolated ion is picked first
    assert stoichiometry_view.default_native_group(row) == '7:0'
    assert stoichiometry_view.default_native_group({'Scan': 7, 'Rows': []}) is None
    assert groups[0]['hover'].startswith('Isolated ion: 2×')
    assert groups[0]['image'].startswith('data:image/svg+xml;base64,')


def test_complex_icon_and_native_frame():
    import base64
    icon = stoichiometry_view.complex_icon([['A', 2], ['B', 1]], {'A': '#111111', 'B': '#222222'})
    svg = base64.b64decode(icon.split(',', 1)[1]).decode()
    assert svg.count('<circle') == 3 and svg.count('#111111') == 2
    assert stoichiometry_view.complex_icon([], {}) is None
    # a dimer lies side by side; from five subunits on they sit on a ring
    dimer = base64.b64decode(stoichiometry_view.complex_icon([['A', 2]], {}).split(',', 1)[1]).decode()
    assert dimer.count('cy="32.0"') == 2
    ring = base64.b64decode(stoichiometry_view.complex_icon([['A', 6]], {}).split(',', 1)[1]).decode()
    assert ring.count('<circle') == 6
    frame = stoichiometry_view.native_frame([[500.0, 2.0], [400.0, 1.0]])
    assert frame['peak_mz'][0].to_list() == [400.0, 500.0] and frame['masses'][0].to_list() == []
