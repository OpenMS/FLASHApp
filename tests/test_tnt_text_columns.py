"""FLASHTnT's text columns (protein accession and description) as the
parser reads them (``src/parse/masstable.py`` → ``src/parse/tnt.py``).

A FASTA header with an accession only (``>AQPZ``) gives an empty
ProteinDescription in FLASHTnT's tables. pandas reads an empty cell, and text
such as ``NA`` or ``null``, as NaN, a float, and the protein table then
crashed on ``len(description)``. These tests run the whole parser on the
example runs' FLASHTnT output with those columns emptied or set to such text.
"""
import os
import sys
from pathlib import Path

import pandas as pd
import pytest

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(PROJECT_ROOT)

pytest.importorskip("pyopenms")
pytest.importorskip("pyarrow")

from src.parse.masstable import (  # noqa: E402
    FLASHTNT_TEXT_COLUMNS, parseFLASHTaggerOutput, read_flashtnt_table,
)
from src.parse.tnt import (  # noqa: E402
    DESCRIPTION_LENGTH, _linearize_tag_df, parseTnT, short_description,
)
from src.workflow.FileManager import FileManager  # noqa: E402

EXAMPLES = Path(PROJECT_ROOT, 'example-data', 'workspaces', 'default', 'cache', 'files')
IDENTIFIED = sorted(
    p.name for p in EXAMPLES.glob('*') if Path(p, 'protein.tsv').exists() and Path(p, 'tags.tsv').exists()
)

# Text pandas reads as a missing value by default, and an empty cell
MISSING_LOOKING = ['', 'NA', 'N/A', 'NaN', 'nan', 'null', 'NULL', 'None', '#N/A', '<NA>']


class _Logger:
    def log(self, *args, **kwargs):
        pass


@pytest.mark.parametrize('description', [
    None, float('nan'), pd.NA, '', 'Heavy chain', 'x' * DESCRIPTION_LENGTH,
    'x' * (DESCRIPTION_LENGTH + 1), 42,
])
def test_short_description_takes_any_value(description):
    short = short_description(description)
    assert isinstance(short, str)
    assert len(short) <= DESCRIPTION_LENGTH + 3


def test_short_description_cuts_long_text_and_keeps_short():
    assert short_description('Heavy chain') == 'Heavy chain'
    assert short_description('x' * 60) == 'x' * DESCRIPTION_LENGTH + '...'
    assert short_description(None) == ''
    assert short_description(float('nan')) == ''


@pytest.mark.parametrize('value', MISSING_LOOKING)
def test_text_columns_are_read_as_written(tmp_path, value):
    path = Path(tmp_path, 'protein.tsv')
    path.write_text(
        'ProteoformIndex\tProteinAccession\tProteinDescription\tScore\n'
        f'0\t{value}\t{value}\t1.5\n'
        '1\tAQPZ\t\t\n'
    )
    df = read_flashtnt_table(path)
    for column in FLASHTNT_TEXT_COLUMNS:
        assert df[column].tolist() == [value, 'AQPZ' if column == 'ProteinAccession' else '']
    # the other columns keep pandas' reading: numbers, and NaN where empty
    assert df['ProteoformIndex'].tolist() == [0, 1]
    assert df['Score'].iloc[0] == 1.5 and pd.isna(df['Score'].iloc[1])


def test_tables_without_text_columns_still_read(tmp_path):
    path = Path(tmp_path, 'table.tsv')
    path.write_text('a\tb\n1\t2\n')
    assert read_flashtnt_table(path).to_dict('list') == {'a': [1], 'b': [2]}


def test_linearized_tags_keep_empty_descriptions():
    tags = pd.DataFrame({
        'TagIndex': [0, 1], 'ProteoformIndex': ['0', '1;2'],
        'ProteinAccession': ['AQPZ', 'A;NA'], 'ProteinDescription': ['', ';'],
        'Length': [3, 4],
    })
    out = _linearize_tag_df(tags)
    assert out['ProteinAccession'].tolist() == ['AQPZ', 'A', 'NA']
    assert out['ProteinDescription'].tolist() == ['', '', '']


def _run(tmp_path, dataset, protein, tags):
    """parseTnT on ``protein`` and ``tags`` (frames) with the example run's
    tolerance; returns the stored protein and tag tables."""
    fm = FileManager(Path(tmp_path, 'wf'))
    fm.store_data(dataset, 'deconv_tolerance', 10.0)
    protein_tsv, tags_tsv = Path(tmp_path, 'protein.tsv'), Path(tmp_path, 'tags.tsv')
    protein.to_csv(protein_tsv, sep='\t', index=False)
    tags.to_csv(tags_tsv, sep='\t', index=False)
    parseTnT(fm, dataset, None, None, tags_tsv, protein_tsv, logger=_Logger())
    out = fm.get_results(dataset, ['protein_dfs', 'tag_dfs'])
    return out['protein_dfs'], out['tag_dfs']


@pytest.mark.parametrize('dataset', IDENTIFIED)
@pytest.mark.parametrize('value', MISSING_LOOKING)
def test_parser_takes_missing_looking_accessions_and_descriptions(tmp_path, dataset, value):
    tags, protein = parseFLASHTaggerOutput(
        Path(EXAMPLES, dataset, 'tags.tsv'), Path(EXAMPLES, dataset, 'protein.tsv')
    )
    for frame in (protein, tags):
        for column in FLASHTNT_TEXT_COLUMNS:
            frame[column] = value
    protein_df, tag_df = _run(tmp_path, dataset, protein, tags)
    assert len(protein_df) == len(protein)
    assert protein_df['accession'].tolist() == [value] * len(protein)
    assert protein_df['description'].tolist() == [value] * len(protein)
    assert len(tag_df) == len(tags)


@pytest.mark.parametrize('dataset', IDENTIFIED)
def test_parser_keeps_the_example_runs_text(tmp_path, dataset):
    tags, protein = parseFLASHTaggerOutput(
        Path(EXAMPLES, dataset, 'tags.tsv'), Path(EXAMPLES, dataset, 'protein.tsv')
    )
    protein_df, _ = _run(tmp_path, dataset, protein, tags)
    assert protein_df['accession'].tolist() == protein['ProteinAccession'].tolist()
    assert protein_df['description'].tolist() == [
        short_description(d) for d in protein['ProteinDescription']
    ]
