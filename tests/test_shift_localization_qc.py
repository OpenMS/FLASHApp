"""The shift localization counts of the Identification QC panel."""

from pathlib import Path

from src.render import qc_data
from src.workflow.FileManager import FileManager

DEMO = Path('example-data', 'workspaces', 'default')


def test_unexplained_windows_skip_variable_modifications():
    hit = {'ModMass': '42.01;-17.03', 'ModStart': '1;10', 'ModEnd': '1;14', 'ModVariable': '1;0'}
    assert qc_data.unexplained_windows(hit) == [(9, 13)]


def test_unexplained_windows_without_the_variable_column_count_every_shift():
    hit = {'ModMass': '15.99', 'ModStart': '3', 'ModEnd': '5'}
    assert qc_data.unexplained_windows(hit) == [(2, 4)]


def test_a_fragment_holds_a_window_only_whole():
    assert qc_data.holds_window([(0, 12)], [(9, 12)])
    assert not qc_data.holds_window([(0, 11)], [(9, 12)])
    assert qc_data.holds_window([(10, 40), (0, 3)], [(1, 2), (20, 30)])


def test_counts_of_the_example_lysate(tmp_path):
    file_manager = FileManager(tmp_path, cache_path=DEMO / 'cache')
    counts = qc_data.shift_localization_counts(file_manager, 'example_lysate_identified')
    assert counts == {'ms2': 53, 'identified': 12, 'shifted': 7, 'held': 3}
