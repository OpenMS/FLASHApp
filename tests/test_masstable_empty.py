"""A run whose deconvolved mzML holds no spectrum is reported, not an IndexError."""
import pytest

pyopenms = pytest.importorskip("pyopenms")

from src.parse.masstable import NoDeconvolvedSpectra, parseFLASHDeconvOutput  # noqa: E402


def test_empty_deconvolution_names_the_run(tmp_path):
    annotated = tmp_path / "run_annotated.mzML"
    deconvolved = tmp_path / "run_deconv.mzML"
    for path in (annotated, deconvolved):
        pyopenms.MzMLFile().store(str(path), pyopenms.MSExperiment())
    with pytest.raises(NoDeconvolvedSpectra, match="run_annotated.mzML"):
        parseFLASHDeconvOutput(annotated, deconvolved, file_manager=None, dataset_id="run")
