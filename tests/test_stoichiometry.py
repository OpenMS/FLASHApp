"""Oligomeric state from the isolated ion and the identified subunit mass."""

from pathlib import Path

import polars as pl
import pytest

from src.render import stoichiometry as st_

NATIVE = Path('example-data/workspaces/default/cache/files/example_native_identified')


def test_the_number_whose_complex_fits_the_window_is_found():
    # A hexamer of 50 kDa at charge 41: (300,000 + 41 * proton) / 41
    mz = (6 * 50_000.0 + 41 * st_.PROTON) / 41
    found = st_.candidates(mz, 50_000.0, half_width=2.5)
    assert [c.subunits for c in found] == list(range(1, 9))
    pick = st_.best(found)
    assert pick.subunits == 6 and pick.charge == 41 and abs(pick.delta) < 1e-6
    # an odd charge: no other number of subunits lands on this m/z
    assert [c.subunits for c in st_.fitting(found)] == [6]
    assert st_.found_label(found) == '6'


def test_doubling_subunits_and_charge_fits_too_and_the_charge_decides():
    mz = (4 * 35_000.0 + 26 * st_.PROTON) / 26
    found = st_.candidates(mz, 35_000.0, half_width=5.0)
    assert [c.subunits for c in st_.fitting(found)] == [2, 4, 6, 8]
    assert st_.best(found) is None
    assert st_.found_label(found) == '2, 4, 6 or 8'
    assert st_.best(found, charge=26).subunits == 4


def test_nothing_fits_without_a_window():
    found = st_.candidates(5452.0, 35_400.0, half_width=0.0)
    assert st_.fitting(found) == [] and st_.found_label(found) == ''


def test_mass_shifts_are_added_to_the_subunit_mass():
    plain = st_.subunit_mass('PEPTIDE')
    assert st_.subunit_mass('PEPTIDE', '42.01;79.97') == pytest.approx(plain + 121.98)
    assert st_.subunit_mass('PEPTIDE', [15.99]) == pytest.approx(plain + 15.99)


def test_the_native_example_run():
    windows = st_.isolation_windows(NATIVE / 'out_deconv.mzML')
    assert windows == {1: (5452.0, 5.0, 0)}
    prsms = pl.read_parquet(NATIVE / 'protein_dfs.pq')
    table = st_.summary(prsms, windows)
    row = table.row(0, named=True)
    # GapA without its first methionine
    assert row['subunit_mass'] == pytest.approx(35_401.0, abs=1)
    assert row['found'] == '2, 4, 6 or 8'
