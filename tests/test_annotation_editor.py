"""The spectra get the annotation editor, saved in the workspace."""

from pathlib import Path

import pytest

render = pytest.importorskip("src.render.render")


class _Spectrum:
    def __init__(self):
        self.calls = []

    def set_annotation_store(self, store, scope="deconvolved", not_kept=None):
        self.calls.append((store, scope, not_kept))
        return self


def test_folder_per_dataset(tmp_path):
    assert render.annotation_folder(tmp_path, "run_1") == Path(tmp_path, "annotations", "run_1")


def test_store_in_the_workspace(tmp_path, monkeypatch):
    if render.AnnotationStore is None:
        pytest.skip("openms-insight without the annotation editor")
    monkeypatch.setattr(render.st, "session_state", {"workspace": str(tmp_path)})
    spectrum = _Spectrum()
    render._annotation_editor(spectrum, "run_1", "deconvolved")
    store, scope, not_kept = spectrum.calls[0]
    assert store.folder == Path(tmp_path, "annotations", "run_1")
    assert scope == "deconvolved"
    # The matches a sequence view publishes itself are not kept with a version
    assert render.FRAGMENT_MATCHES_IDENTIFIER in not_kept


def test_older_insight_or_no_workspace_leaves_it_off(monkeypatch):
    monkeypatch.setattr(render.st, "session_state", {})
    spectrum = _Spectrum()
    render._annotation_editor(spectrum, "run_1", "deconvolved")
    assert spectrum.calls == []
    # A component without the editor (an older openms-insight) is left alone
    render._annotation_editor(object(), "run_1", "deconvolved")
