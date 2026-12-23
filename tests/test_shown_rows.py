"""The Viewer leaves out a component whose result the run lacks: the native
MS1 spectrum of a run given no MS1 file would only fill a row with a note."""
import pytest


@pytest.fixture
def render():
    pytest.importorskip('openms_insight')
    import src.render.render as module
    return module


class Results:
    def __init__(self, *names):
        self.names = set(names)

    def result_exists(self, dataset_id, name):
        return name in self.names


NATIVE = [['native_ms1'], ['stoichiometry', 'structure_view'], ['sequence_view']]


def test_native_ms1_left_out_without_ms1(render):
    rows = render.shown_rows(NATIVE, Results('stoichiometry'), 'run')
    assert rows == [['stoichiometry', 'structure_view'], ['sequence_view']]


def test_native_ms1_kept_with_ms1(render):
    assert render.shown_rows(NATIVE, Results('stoichiometry', 'stoichiometry_ms1'), 'run') == NATIVE


def test_layout_of_nothing_else_stays(render):
    assert render.shown_rows([['native_ms1']], Results(), 'run') == [['native_ms1']]
