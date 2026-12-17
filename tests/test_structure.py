"""Structure lookup for the FLASHTnT Structure View (src/render/structure.py)."""
import json

import pytest
import requests

from src.render import structure
from src.render.layout_editor.catalog import TNT_COMPONENTS, validate_layout
from src.render.structure import (
    StructureStore, apply_structure_action, get_structure, structure_format, structure_key,
    uniprot_accession,
)

PDB = (
    b"ATOM      1  N   MET A   1      11.104   6.134  -6.504  1.00 91.00           N\n"
    b"ATOM      2  CA  MET A   1      11.639   6.071  -5.147  1.00 91.00           C\n"
    b"END\n"
)
CIF = b"data_AF-P60844-F1\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\nATOM 1\n"


@pytest.mark.parametrize('accession, expected', [
    ('sp|P60844|AQPZ_ECOLI', 'P60844'),
    ('tr|A0A023GPI8|A0A023GPI8_CANAL', 'A0A023GPI8'),
    ('P0DOX5', 'P0DOX5'),
    ('P0DOX5-2', 'P0DOX5'),
    ('DECOY_sp|P60844|AQPZ_ECOLI', None),
    ('AQPZ', None),
    ('SigmaMabH', None),
    (None, None),
])
def test_uniprot_accession(accession, expected):
    assert uniprot_accession(accession) == expected


def test_structure_key_falls_back_to_a_safe_file_name():
    assert structure_key('sp|P60844|AQPZ_ECOLI') == 'P60844'
    assert structure_key('NIST mAb/Heavy Chain') == 'NIST_mAb_Heavy_Chain'
    assert structure_key('../..') is None


def test_structure_format():
    assert structure_format('model.pdb', PDB) == 'pdb'
    assert structure_format('model.cif', CIF) == 'cif'
    assert structure_format('model', CIF) == 'cif'
    assert structure_format('model.pdb', b'<html>not found</html>') is None
    assert structure_format('model.cif', PDB) is None


def test_store_roundtrip(tmp_path):
    store = StructureStore(tmp_path / 'structures')
    assert store.find('P60844') is None
    store.save('P60844', PDB, 'pdb', 'upload', 'aqpz.pdb')
    path, meta = store.find('P60844')
    assert path.read_bytes() == PDB
    assert meta['source'] == 'upload'
    # Replacing a structure removes the old file
    store.save('P60844', CIF, 'cif', 'upload', 'aqpz.cif')
    assert sorted(p.name for p in (tmp_path / 'structures').iterdir()) == ['P60844.cif', 'P60844.json']
    assert list(store.list()) == ['P60844']
    store.remove('P60844')
    assert store.list() == {}


class FakeResponse:
    def __init__(self, status, body):
        self.status_code = status
        self.body = body

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(response=self)

    def iter_content(self, size):
        yield self.body


class FakeSession:
    def __init__(self, routes):
        self.routes = routes
        self.calls = []

    def get(self, url, **kwargs):
        self.calls.append(url)
        if url not in self.routes:
            raise requests.ConnectionError('offline')
        return FakeResponse(*self.routes[url])


API = 'https://alphafold.ebi.ac.uk/api/prediction/P60844'
FILE = 'https://alphafold.ebi.ac.uk/files/AF-P60844-F1-model_v4.pdb'
PDB_LIST = 'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P60844'
CHAIN = ('https://www.ebi.ac.uk/pdbe/model-server/v1/{}/atoms'
         '?auth_asym_id={}&model_nums=1&encoding=cif')
ASSEMBLY = 'https://www.ebi.ac.uk/pdbe/model-server/v1/{}/assembly?name=1&model_nums=1&encoding=cif'
FULL = 'https://www.ebi.ac.uk/pdbe/model-server/v1/{}/full?model_nums=1&encoding=cif'


def cif_of(*chains):
    rows = ''.join(f'ATOM {i} CA {chain}\n' for i, chain in enumerate(chains, 1))
    return (b"data_2O9G\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n"
            b"_atom_site.label_atom_id\n_atom_site.auth_asym_id\n" + rows.encode())


ASSEMBLY_CIF = cif_of('A', 'A_2', 'A_3', 'A_4')
NO_PDB = (404, b'{"message":"Requested endpoint does not contain any data"}')
CHAIN_CIF = b"data_2O9G\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\nATOM 1\nATOM 2\n"
HITS = json.dumps({'P60844': [
    {'pdb_id': '2o9g', 'chain_id': 'A', 'experimental_method': 'X-ray diffraction',
     'resolution': 1.9, 'unp_start': 1, 'unp_end': 231, 'coverage': 1.0},
    {'pdb_id': '2o9g', 'chain_id': 'B', 'experimental_method': 'X-ray diffraction', 'resolution': 1.9},
    {'pdb_id': '3nk5', 'chain_id': 'C', 'experimental_method': 'X-ray diffraction',
     'resolution': 2.4, 'unp_start': 1, 'unp_end': 234, 'coverage': 0.98},
    {'pdb_id': '../x', 'chain_id': 'A'},
]}).encode()


@pytest.fixture(autouse=True)
def clear_failures():
    structure._failures.clear()


def test_downloads_alphafold_model_once(tmp_path):
    session = FakeSession({
        API: (200, json.dumps([{'entryId': 'AF-P60844-F1', 'pdbUrl': FILE}]).encode()),
        FILE: (200, PDB),
        PDB_LIST: NO_PDB,
    })
    store = StructureStore(tmp_path)
    result = get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)
    assert result['status'] == 'ok'
    assert result['source'] == 'alphafold'
    assert result['label'] == 'AlphaFold DB model AF-P60844-F1'
    # One structure: nothing to switch between
    assert [s['id'] for s in result['sources']] == ['alphafold']
    assert result['format'] == 'pdb'
    assert result['name'] == 'AF-P60844-F1'
    assert result['data'] == PDB.decode()
    assert result['url'] == 'https://alphafold.ebi.ac.uk/entry/P60844'
    # Stored: no second download
    assert get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)['status'] == 'ok'
    # The model and the (empty) list of PDB entries are looked up once
    assert sorted(session.calls) == sorted([API, FILE, PDB_LIST])


def test_upload_wins_and_downloads_no_structure(tmp_path):
    store = StructureStore(tmp_path)
    store.save('P60844.upload', CIF, 'cif', 'upload', 'mine.cif')
    session = FakeSession({PDB_LIST: NO_PDB})
    result = get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)
    assert (result['status'], result['source'], result['format']) == ('ok', 'upload', 'cif')
    assert result['source_id'] == 'upload'
    assert session.calls == [PDB_LIST]


def test_offline_failure_is_not_retried_on_every_rerun(tmp_path):
    session = FakeSession({})
    store = StructureStore(tmp_path)
    result = get_structure(store, 'P60844', session=session, now=1000)
    assert result['status'] == 'unavailable'
    assert 'no connection' in result['message']
    # The model and the list of PDB entries
    assert len(session.calls) == 2
    get_structure(store, 'P60844', session=session, now=1100)
    assert len(session.calls) == 2
    get_structure(store, 'P60844', session=session, now=1000 + structure.RETRY_AFTER + 1)
    assert len(session.calls) == 4


def test_missing_model(tmp_path):
    session = FakeSession({API: (404, b''), PDB_LIST: NO_PDB})
    result = get_structure(StructureStore(tmp_path), 'P60844', session=session)
    assert result['status'] == 'unavailable'
    assert 'AlphaFold DB: not found' in result['message']


def test_refuses_downloads_outside_alphafold(tmp_path):
    session = FakeSession({
        API: (200, json.dumps([{'pdbUrl': 'http://169.254.169.254/latest'}]).encode()),
    })
    result = get_structure(StructureStore(tmp_path), 'P60844', session=session)
    assert result['status'] == 'unavailable'
    assert sorted(session.calls) == sorted([API, PDB_LIST])


def test_no_download_without_uniprot_accession_or_when_disabled(tmp_path):
    session = FakeSession({})
    store = StructureStore(tmp_path)
    assert get_structure(store, 'SigmaMabH', session=session)['status'] == 'missing'
    assert get_structure(store, 'P60844', download=False, session=session)['status'] == 'missing'
    assert session.calls == []


def test_structure_view_needs_protein_table():
    assert validate_layout([[['protein_table'], ['sequence_view', 'structure_view']]], TNT_COMPONENTS) == ''
    assert 'needs Protein table' in validate_layout([[['structure_view']]], TNT_COMPONENTS)


def test_upload_from_the_viewer_keeps_the_alphafold_model(tmp_path):
    session = FakeSession({
        API: (200, json.dumps([{'entryId': 'AF-P60844-F1', 'pdbUrl': FILE}]).encode()),
        FILE: (200, PDB),
        PDB_LIST: NO_PDB,
    })
    store = StructureStore(tmp_path)
    assert get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)['source'] == 'alphafold'
    action = {'op': 'upload', 'accession': 'sp|P60844|AQPZ_ECOLI', 'name': 'mine.cif', 'data': CIF.decode()}
    assert apply_structure_action(store, action) == (True, None)
    result = get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)
    assert (result['source'], result['format'], result['name']) == ('upload', 'cif', 'mine.cif')
    # Removing the upload goes back to the stored model, without downloading it again
    assert apply_structure_action(store, {'op': 'remove', 'accession': 'sp|P60844|AQPZ_ECOLI'}) == (True, None)
    assert get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)['source'] == 'alphafold'
    assert len(session.calls) == 3


def test_viewer_upload_is_checked(tmp_path):
    store = StructureStore(tmp_path)
    changed, error = apply_structure_action(
        store, {'op': 'upload', 'accession': 'P60844', 'name': 'x.pdb', 'data': '<html></html>'})
    assert not changed and 'not a PDB or mmCIF file' in error
    changed, error = apply_structure_action(
        store, {'op': 'upload', 'accession': '../..', 'name': 'x.pdb', 'data': PDB.decode()})
    assert not changed and error
    assert apply_structure_action(store, {'op': 'remove', 'accession': 'P60844'}) == (False, None)
    assert store.list() == {}


def test_pdb_entries_are_offered_next_to_the_alphafold_model(tmp_path):
    session = FakeSession({
        API: (200, json.dumps([{'entryId': 'AF-P60844-F1', 'pdbUrl': FILE}]).encode()),
        FILE: (200, PDB),
        PDB_LIST: (200, HITS),
        ASSEMBLY.format('2o9g'): (200, ASSEMBLY_CIF),
    })
    store = StructureStore(tmp_path)
    result = get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)
    # Without a pick the AlphaFold model is shown; one chain per PDB entry, in PDBe's order
    assert result['source_id'] == 'alphafold'
    assert [s['id'] for s in result['sources']] == ['alphafold', 'pdb:2o9g:A', 'pdb:3nk5:C']
    pdb = result['sources'][1]
    assert pdb['label'] == 'PDB 2O9G'
    assert pdb['subtitle'] == 'X-ray diffraction · 1.9 Å · residues 1–231 (100% of the protein)'

    # Picking a PDB entry downloads it, with every chain of its assembly, once, and is remembered
    pick = {'op': 'source', 'accession': 'sp|P60844|AQPZ_ECOLI', 'source': 'pdb:2o9g:A'}
    assert apply_structure_action(store, pick) == (True, None)
    assert apply_structure_action(store, pick) == (False, None)
    result = get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)
    assert (result['status'], result['source_id'], result['source'], result['format']) == (
        'ok', 'pdb:2o9g:A', 'pdb', 'cif')
    assert result['data'] == ASSEMBLY_CIF.decode()
    assert result['label'] == 'PDB 2O9G, biological assembly'
    assert result['url'] == 'https://www.ebi.ac.uk/pdbe/entry/pdb/2o9g'
    get_structure(store, 'sp|P60844|AQPZ_ECOLI', session=session)
    assert session.calls.count(ASSEMBLY.format('2o9g')) == 1
    assert session.calls.count(PDB_LIST) == 1

    # A chain that cannot be downloaded says so and keeps the choice open
    store2 = StructureStore(tmp_path / 'other')
    apply_structure_action(store2, {**pick, 'source': 'pdb:3nk5:C'})
    result = get_structure(store2, 'P60844', session=session)
    assert result['status'] == 'unavailable'
    assert result['source_id'] == 'pdb:3nk5:C'
    assert 'PDB 3NK5' in result['message']
    assert len(result['sources']) == 3

    # Offline the stored structures stay available
    offline = get_structure(store, 'P60844', download=False, session=FakeSession({}))
    assert offline['source_id'] == 'pdb:2o9g:A'
    assert [s['id'] for s in offline['sources']] == ['alphafold', 'pdb:2o9g:A']


def test_pdb_entry_is_shown_when_alphafold_has_no_model(tmp_path):
    session = FakeSession({
        API: (404, b''), PDB_LIST: (200, HITS), ASSEMBLY.format('2o9g'): (200, ASSEMBLY_CIF),
    })
    result = get_structure(StructureStore(tmp_path), 'P60844', session=session)
    assert (result['status'], result['source_id']) == ('ok', 'pdb:2o9g:A')


def test_pdb_entry_falls_back_to_the_whole_entry_then_the_chain(tmp_path):
    pick = {'op': 'source', 'accession': 'P60844', 'source': 'pdb:2o9g:A'}

    def shown(routes):
        structure._failures.clear()
        store = StructureStore(tmp_path / str(len(list(tmp_path.iterdir()))))
        apply_structure_action(store, pick)
        session = FakeSession({API: (404, b''), PDB_LIST: (200, HITS), **routes})
        return get_structure(store, 'P60844', session=session)

    # An assembly without the protein's chain is passed over for the whole entry
    whole = cif_of('A', 'B')
    result = shown({ASSEMBLY.format('2o9g'): (200, cif_of('B', 'B_2')), FULL.format('2o9g'): (200, whole)})
    assert (result['data'], result['label']) == (whole.decode(), 'PDB 2O9G, whole entry')
    # Neither available: the chain alone
    result = shown({ASSEMBLY.format('2o9g'): (404, b''), FULL.format('2o9g'): (404, b''),
                    CHAIN.format('2o9g', 'A'): (200, CHAIN_CIF)})
    assert (result['data'], result['label']) == (CHAIN_CIF.decode(), 'PDB 2O9G, chain A alone')
    # Offline: one attempt, then the message
    result = shown({})
    assert result['status'] == 'unavailable'


def test_source_picks_are_checked(tmp_path):
    store = StructureStore(tmp_path)
    for source in ('pdb:../x:A', 'file:/etc/passwd', None, 'pdb:2o9g:A B'):
        assert apply_structure_action(store, {'op': 'source', 'accession': 'P60844', 'source': source}) == (False, None)
    assert store.choice('P60844') is None
    # An upload is shown at once, and removing it lets the view pick again
    apply_structure_action(store, {'op': 'source', 'accession': 'P60844', 'source': 'alphafold'})
    apply_structure_action(store, {'op': 'upload', 'accession': 'P60844', 'name': 'x.pdb', 'data': PDB.decode()})
    assert store.choice('P60844') == 'upload'
    apply_structure_action(store, {'op': 'remove', 'accession': 'P60844'})
    assert store.choice('P60844') is None


def test_name_stored_with_a_chain_is_shown_without_it():
    assert structure._shown_name('PDB 5ZA0, chain A, in its biological assembly') == 'PDB 5ZA0, biological assembly'
    assert structure._shown_name('PDB 5ZA0, chain A alone') == 'PDB 5ZA0, chain A alone'


class SlowResponse(FakeResponse):
    """A download in chunks that waits for ``gate`` after the first one."""

    def __init__(self, body, gate, reached):
        super().__init__(200, body)
        self.headers = {'Content-Length': str(len(body))}
        self.gate, self.reached = gate, reached

    def iter_content(self, size):
        half = len(self.body) // 2
        yield self.body[:half]
        self.reached.set()
        assert self.gate.wait(10)
        yield self.body[half:]


def test_download_runs_in_the_background_and_reports_its_progress(tmp_path):
    import threading
    gate, reached = threading.Event(), threading.Event()
    session = FakeSession({
        API: (200, json.dumps([{'entryId': 'AF-P60844-F1', 'pdbUrl': FILE}]).encode()),
        PDB_LIST: NO_PDB,
    })
    get = session.get
    session.get = lambda url, **kw: SlowResponse(PDB, gate, reached) if url == FILE else get(url, **kw)
    store = StructureStore(tmp_path)

    first = structure.get_structure_async(store, 'P60844', session=session, wait=0.01)
    assert first['status'] == 'loading'
    assert reached.wait(10)
    loading = structure.get_structure_async(store, 'P60844', session=session, wait=0.01)
    assert loading['status'] == 'loading'
    assert loading['message'] == 'Downloading the AlphaFold DB model of P60844'
    assert loading['progress'] == pytest.approx((len(PDB) // 2) / len(PDB))
    # One download, however often the page asks
    assert session.calls.count(API) == 1

    gate.set()
    done = structure.get_structure_async(store, 'P60844', session=session, wait=10)
    assert done['status'] == 'ok'
    assert done['data'] == PDB.decode()
    assert structure._jobs == {}
    # Stored now: answered at once
    assert structure.get_structure_async(store, 'P60844', session=session, wait=10)['status'] == 'ok'


def test_failed_background_download_is_shown_as_unavailable(tmp_path, monkeypatch):
    def broken(*args, **kwargs):
        raise RuntimeError('boom')
    monkeypatch.setattr(structure, 'get_structure', broken)
    result = structure.get_structure_async(StructureStore(tmp_path), 'P60844', wait=10)
    assert result['status'] == 'unavailable'
    assert 'boom' in result['message']


def test_nothing_to_download_is_answered_directly(tmp_path):
    session = FakeSession({})
    result = structure.get_structure_async(StructureStore(tmp_path), 'P60844', download=False,
                                           session=session)
    assert result['status'] == 'missing'
    assert session.calls == []


def test_loading_progress():
    assert structure.loading_progress({'done': 5, 'total': 10}) == 0.5
    assert structure.loading_progress({'done': 5, 'total': None}) is None
    # More than announced (a compressed transfer): never shown as done
    assert structure.loading_progress({'done': 20, 'total': 10}) == 0.99
