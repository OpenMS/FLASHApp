"""PDB assemblies of the complex an oligomeric state names (src/render/structure.py)
and the oligomeric-state panel's data (src/render/stoichiometry_view.py)."""
import json

import pytest

from src.render import structure, stoichiometry_view
from src.render.structure import (
    PDBE_ASSEMBLIES, PDBE_ASSEMBLY_N, PDBE_BEST, PDBE_UNIPROT, StructureStore,
    chain_colors, fetch_complex_entries, get_structure,
)
from tests.test_structure import FakeSession, cif_of

GRPE, DNAK = 'P09372', 'P0A6Y8'


def best(accession, *pdb_ids):
    return PDBE_BEST.format(accession=accession), (200, json.dumps({accession: [
        {'pdb_id': pdb_id, 'chain_id': 'A'} for pdb_id in pdb_ids]}).encode())


def mapping(pdb_id, **entities):
    """{accession: [(entity, chain), ...]} as PDBe's UniProt mapping."""
    return PDBE_UNIPROT.format(pdb=pdb_id), (200, json.dumps({pdb_id: {'UniProt': {
        accession: {'mappings': [{'entity_id': e, 'chain_id': c} for e, c in hits]}
        for accession, hits in entities.items()}}}).encode())


def assemblies(pdb_id, *assemblies_):
    """Each assembly a list of (entity, molecule type, copies)."""
    return PDBE_ASSEMBLIES.format(pdb=pdb_id), (200, json.dumps({pdb_id: [
        {'assembly_id': str(i), 'entities': [
            {'entity_id': e, 'molecule_type': t, 'number_of_copies': n} for e, t, n in entities]}
        for i, entities in enumerate(assemblies_, 1)]}).encode())


def routes():
    return dict([
        best(GRPE, '1dkg', '4ani'), best(DNAK, '1dkg', '4ani', '2kho'),
        # 1dkg: two GrpE and one DnaK, and water
        mapping('1dkg', **{GRPE: [(1, 'A'), (1, 'B')], DNAK: [(2, 'D')]}),
        assemblies('1dkg', [(1, 'polypeptide(L)', 2), (2, 'polypeptide(L)', 1), (3, 'water', 40)]),
        # 4ani holds both, but with two DnaK
        mapping('4ani', **{GRPE: [(1, 'A'), (1, 'B')], DNAK: [(2, 'C'), (2, 'D')]}),
        assemblies('4ani', [(1, 'polypeptide(L)', 2), (2, 'polypeptide(L)', 2)]),
        # 2kho: one DnaK, with a sugar chain and ligands
        mapping('2kho', **{DNAK: [(1, 'A')]}),
        assemblies('2kho', [(1, 'polypeptide(L)', 1), (2, 'carbohydrate polymer', 1), (3, 'bound', 2)]),
        (PDBE_ASSEMBLY_N.format(pdb='1dkg', assembly='1'), (200, cif_of('A', 'B', 'D'))),
        (PDBE_ASSEMBLY_N.format(pdb='2kho', assembly='1'), (200, cif_of('A'))),
    ])


@pytest.fixture(autouse=True)
def clear_failures():
    structure._failures.clear()


def test_finds_only_assemblies_with_exactly_the_copies_found():
    entries = fetch_complex_entries({GRPE: 2, DNAK: 1}, FakeSession(routes()))
    assert entries == [{'pdb_id': '1dkg', 'assembly': '1', 'chains': {GRPE: ['A', 'B'], DNAK: ['D']}}]
    assert fetch_complex_entries({GRPE: 2, DNAK: 2}, FakeSession(routes()))[0]['pdb_id'] == '4ani'
    assert fetch_complex_entries({GRPE: 3, DNAK: 1}, FakeSession(routes())) == []


def test_chain_colors_per_protein_or_per_copy():
    entry = {'chains': {GRPE: ['A', 'B'], DNAK: ['D']}}
    colors = chain_colors({GRPE: 2, DNAK: 1}, entry)
    assert colors['A'] == colors['B'] != colors['D']
    homomer = chain_colors({'P61889': 2}, {'chains': {'P61889': ['A', 'B']}})
    assert homomer['A'] != homomer['B']


def test_complex_is_offered_first_and_shown_with_chain_colors(tmp_path):
    store = StructureStore(tmp_path)
    session = FakeSession(routes())
    result = get_structure(store, f'sp|{GRPE}|GRPE_ECOLI', session=session,
                           complex_copies={GRPE: 2, DNAK: 1},
                           names={GRPE: 'GRPE_ECOLI', DNAK: 'DNAK_ECOLI'})
    assert result['status'] == 'ok'
    assert result['source_id'] == 'complex:1dkg:1'
    assert result['sources'][0]['subtitle'] == 'Assembly 1: 2 × GRPE_ECOLI, 1 × DNAK_ECOLI'
    assert result['chain_colors'] == {'A': '#3157e9', 'B': '#3157e9', 'D': '#ff7501'}
    # Stored: shown again without the network
    again = get_structure(store, f'sp|{GRPE}|GRPE_ECOLI', download=False,
                          complex_copies={GRPE: 2, DNAK: 1})
    assert again['source_id'] == 'complex:1dkg:1'


def test_one_copy_is_only_an_assembly_holding_the_protein_alone(tmp_path):
    # 1dkg holds GrpE too and 4ani two DnaK: neither is one copy of DnaK
    assert fetch_complex_entries({DNAK: 1}, FakeSession(routes())) == [
        {'pdb_id': '2kho', 'assembly': '1', 'chains': {DNAK: ['A']}}]
    result = get_structure(StructureStore(tmp_path), f'sp|{DNAK}|DNAK_ECOLI',
                           session=FakeSession(routes()), complex_copies={DNAK: 1})
    assert result['source_id'] == 'complex:2kho:1'
    assert result['sources'][0]['label'] == 'PDB 2KHO one copy'


def test_no_complex_keeps_the_usual_structures(tmp_path):
    store = StructureStore(tmp_path)
    result = get_structure(store, f'sp|{GRPE}|GRPE_ECOLI', download=False, complex_copies=None)
    assert not any(s['id'].startswith('complex:') for s in result.get('sources', []))


ROW = {
    'Scan': 7, 'Result': '2 GRPE_ECOLI + 1 DNAK_ECOLI', 'Charge': 21, 'Chance': 0.012,
    'BasedOn': 'isolation m/z', 'Status': 'single', 'IsolationLow': 5340.0,
    'IsolationHigh': 5362.0, 'Accessions': {'GRPE_ECOLI': GRPE, 'DNAK_ECOLI': DNAK},
    'Copies': {GRPE: 2, DNAK: 1},
    'Ticks': [{'mz': 5351.2, 'label': '2 GRPE_ECOLI + 1 DNAK_ECOLI z21 (0.3)', 'source': 'isolation'}],
}


def test_panel_table_and_figure():
    frame = stoichiometry_view.table_frame([ROW])
    assert frame.height == 1 and 'Scan' in frame.columns
    figure = stoichiometry_view.figure(ROW, dark=False)
    assert any('z21' in (a.text or '') for a in figure.layout.annotations)
    assert stoichiometry_view.result_text({**ROW, 'Status': 'undetermined'}) == 'undetermined'


def test_heteromer_partners_are_the_other_proteins_of_the_spectrum():
    """In a heteromer, the structure view colours each other protein's
    chains by the fragment ions of its own PrSM in the same spectrum."""
    import pandas as pd
    from src.render.render import _partners

    proteins = pd.DataFrame({
        'index': [0, 1, 2, 3],
        'accession': [f'sp|{GRPE}|GRPE_ECOLI', f'sp|{DNAK}|DNAK_ECOLI',
                      f'sp|{DNAK}|DNAK_ECOLI', f'sp|{DNAK}|DNAK_ECOLI'],
        'Scan': [1, 1, 1, 2],
        'Score': [600.0, 100.0, 260.0, 900.0],
    })
    picked = proteins.iloc[[0]]
    copies, names = {GRPE: 2, DNAK: 1}, {GRPE: 'GRPE_ECOLI', DNAK: 'DNAK_ECOLI'}
    # The best DnaK PrSM of scan 1, not the better one of scan 2
    assert _partners(proteins, picked, copies, names) == [
        {'where': {'proteoform_index': 2}, 'label': 'DNAK_ECOLI'}]
    # A homomer, or no oligomeric state, has no partners
    assert _partners(proteins, picked, {GRPE: 2}, names) == []
    assert _partners(proteins, picked, None, None) == []
    # A partner without a PrSM in the spectrum is left out
    assert _partners(proteins.iloc[[0, 3]], picked, copies, names) == []
