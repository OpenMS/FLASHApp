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


@pytest.mark.parametrize("scores", [[], [0.4], [0.4, 0.4, 0.4]])
def test_fdr_density_of_few_scores_is_empty(scores):
    import pandas as pd
    from src.parse.deconv import fdr_density_distribution

    df = pd.DataFrame({"Qscore": scores, "TargetDecoyType": [0] * len(scores)})
    target, decoy = fdr_density_distribution(df)
    assert target.empty and decoy.empty
    assert list(target.columns) == ["x", "y"]


def test_fdr_density_of_many_scores():
    import pandas as pd
    from src.parse.deconv import fdr_density_distribution

    df = pd.DataFrame({"Qscore": [0.1, 0.5, 0.9, 0.2], "TargetDecoyType": [0, 0, 1, 1]})
    target, decoy = fdr_density_distribution(df)
    assert len(target) == 200 and len(decoy) == 200
