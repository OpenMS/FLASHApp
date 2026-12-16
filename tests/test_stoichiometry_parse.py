"""FLASHAnnotator stoichiometry output -> one oligomeric state per spectrum.

The rows mirror FLASHAnnotator's output for the native E. coli complexes its
authors use as examples (AqpZ, MDH, DnaK-GrpE, DnaK, TnaA)."""
import io

import pandas as pd
import pytest

from src.parse import stoichiometry as so

COLUMNS = ['PrSMIndex', 'Scan', 'ProteinAccession', 'OligomerComposition', 'OligomerCharge',
           'MassDifference', 'IsolationWindow', 'OligomerChance', 'OligomerMS1Composition',
           'OligomerMS1Charge', 'OligomerMS1Multiple', 'OligomerMS1Mass', 'OligomerMS1Chance']

GRPE_DNAK_SEVERAL = ('2 GRPE_ECOLI + 1 DNAK_ECOLI z21 (+33.8); 3 GRPE_ECOLI + 2 DNAK_ECOLI z38 (-59.4); '
                     '4 GRPE_ECOLI + 3 DNAK_ECOLI z55 (+24.1)')


def frame(*rows):
    return pd.DataFrame([dict(zip(COLUMNS, row)) for row in rows], columns=COLUMNS)


def only(df):
    result = so.summarize(df)
    assert len(result) == 1
    return result.iloc[0]


def test_isolation_only_result():
    row = only(frame((0, 1, 'AQPZ', '4 AQPZ', 19, -29.6, '5205.5-5210.5', 0.175, None, None, None, None, None)))
    assert (row.Result, row.Charge, row.Chance) == ('4 AQPZ', 19, 0.175)
    assert row.BasedOn == so.BASED_ON_ISOLATION and row.Status == 'single'
    assert (row.IsolationLow, row.IsolationHigh) == (5205.5, 5210.5)
    assert row.Ticks[0]['mz'] == pytest.approx(5208.0 + 29.6 / 19)
    # A FASTA header without a UniProt accession has no structure to look up
    assert row.Copies is None


def test_ms1_multiple_takes_the_ms1_result():
    row = only(frame((0, 1, 'sp|P61889|MDH_ECOLI', '1 MDH_ECOLI', 8, -1.0, '4040.5-4045.5', 0.0,
                      '2 MDH_ECOLI', 16, 2, 64674.3, 0.005)))
    assert (row.Result, row.Charge, row.Chance) == ('2 MDH_ECOLI', 16, 0.005)
    assert row.BasedOn == so.BASED_ON_MS1
    assert row.Copies == {'P61889': 2}
    assert [t['source'] for t in row.Ticks] == ['isolation', 'ms1']
    assert row.Ticks[1]['mz'] == pytest.approx(64674.3 / 16 + so.PROTON)


def test_complex_rows_become_one_result():
    rows = [(0, 1, acc, '2 GRPE_ECOLI + 1 DNAK_ECOLI', 21, 41.9, '5348.9-5353.9', 0.3,
             '2 GRPE_ECOLI + 1 DNAK_ECOLI', 21, 1, 112316.3, 0.99)
            for acc in ('sp|P09372|GRPE_ECOLI', 'sp|P0A6Y8|DNAK_ECOLI')]
    row = only(frame(*rows))
    # MS1 multiple of 1 with the same composition: the isolation m/z result,
    # confirmed by the MS1 spectrum
    assert (row.Result, row.Charge, row.Chance, row.BasedOn) == (
        '2 GRPE_ECOLI + 1 DNAK_ECOLI', 21, 0.3, so.BASED_ON_CONFIRMED)
    assert row.Copies == {'P09372': 2, 'P0A6Y8': 1}


def test_several_candidates_are_all_listed():
    rows = [(0, 1, acc, GRPE_DNAK_SEVERAL, 21, 33.8, '5348.5-5353.5', 0.31, None, None, None, None, None)
            for acc in ('sp|P09372|GRPE_ECOLI', 'sp|P0A6Y8|DNAK_ECOLI')]
    row = only(frame(*rows))
    assert row.Status == 'several'
    assert [c['charge'] for c in row.Candidates] == [21, 38, 55]
    assert row.Result.count(';') == 2
    assert len(row.Ticks) == 3 and row.Copies is None
    assert row.Ticks[1]['label'] == '3 GRPE_ECOLI + 2 DNAK_ECOLI z38 (-59.4)'


def test_undetermined_ignores_the_ms1_composition():
    row = only(frame((0, 1, 'sp|P0A853|TNAA_ECOLI', 'undetermined', 29, 219.2, '7285.1-7290.1', 0.17,
                      '4 TNAA_ECOLI', 29, 1, 211092.0, 0.97)))
    assert row.Result == so.UNDETERMINED and row.Status == 'undetermined'
    assert row.Copies is None and row.Ticks == []
    assert row.IsolationLow == 7285.1


def test_spectrum_column_and_empty_input():
    df = frame((0, 4, 'sp|P61889|MDH_ECOLI', '1 MDH_ECOLI', 8, -1.0, '4040.5-4045.5', 0.0,
                None, None, None, None, None)).rename(columns={'Scan': 'Spectrum'})
    assert only(df).Scan == 4
    assert so.summarize(pd.DataFrame()).empty
    assert so.read_stoichiometry(io.StringIO('')).empty


def test_names_and_accessions():
    assert so.protein_name('sp|P61889|MDH_ECOLI') == 'MDH_ECOLI'
    assert so.uniprot_accession('sp|P61889|MDH_ECOLI') == 'P61889'
    assert so.uniprot_accession('AQPZ') is None
    assert so.parse_composition('2 GRPE_ECOLI + 1 DNAK_ECOLI') == {'GRPE_ECOLI': 2, 'DNAK_ECOLI': 1}


def test_ms1_confirms_one_of_several_candidates():
    rows = [(0, 1, acc, GRPE_DNAK_SEVERAL, 21, 33.8, '5348.5-5353.5', 0.31,
             '2 GRPE_ECOLI + 1 DNAK_ECOLI', 21, 1, 112316.3, 0.99)
            for acc in ('sp|P09372|GRPE_ECOLI', 'sp|P0A6Y8|DNAK_ECOLI')]
    row = only(frame(*rows))
    assert (row.Result, row.Charge, row.Chance) == ('2 GRPE_ECOLI + 1 DNAK_ECOLI', 21, 0.31)
    assert row.BasedOn == so.BASED_ON_CONFIRMED and row.Status == 'single'
    assert row.Copies == {'P09372': 2, 'P0A6Y8': 1}
    # The other candidates stay listed, the confirmed one is marked
    assert len(row.Candidates) == 3
    assert [t['confirmed'] for t in row.Ticks] == [True, False, False]


def test_ms1_decided_multiple_is_the_isolated_ion():
    """A dimer at 16+ sits on the m/z of the monomer at 8+: when the MS1
    spectrum decided for the dimer, it is listed as the isolated ion and
    marked as the result, with the monomer as the alternative."""
    values = {'OligomerComposition': '1 MDH_ECOLI', 'OligomerCharge': 8, 'MassDifference': -1.0,
              'IsolationWindow': '4040.5-4045.5', 'OligomerChance': 0.0, 'OligomerMS1Multiple': 2,
              'OligomerMS1Evidence': 'k2: anchor z16 64674.3; z15 0.167 z17 0.031 (chance 0.005); '
                                     'k3: anchor z24 97011.4; z23 0.01 (chance 0.6)'}
    rows = so.table_rows(None, values.get)
    isolated = [r for r in rows if r['kind'] == 'isolated']
    assert [r['copies'] for r in isolated] == [[['MDH_ECOLI', 2]], [['MDH_ECOLI', 1]]]
    dimer, monomer = isolated
    assert dimer['from_ms1'] and dimer['best'] and dimer['charge'] == 16 and dimer['k'] == 2
    assert dimer['chance'] == 0.005 and dimer['found'] == {'15': 0.167, '17': 0.031}
    assert dimer['mass'] == pytest.approx(2 * monomer['mass'])
    assert not monomer['best']
    # The decided test is not listed a second time among the larger complexes
    assert [r['k'] for r in rows if r['kind'] == 'ms1'] == [3]
