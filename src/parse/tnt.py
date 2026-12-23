import json

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from src.render.sequence_data_store import build_table, ROW_GROUP_SIZE

from io import StringIO
from pyopenms import AASequence

from src.parse.masstable import parseFLASHTaggerOutput, read_flashtnt_table
from src.parse.annotator import (
    read_annotation, read_summary, group_annotation, build_fragments,
    proteoform_offset
)
from src.parse.tag_resolution import build_tagspace_to_proteoform_map
from src.render.sequence import (
    remove_ambigious, getFragmentDataFromSeq, getInternalFragmentDataFromSeq
)

# Many thin rows (one per tag); sort by Scan so row groups carry contiguous
# scan ranges and per-scan pushdown can skip non-matching groups.
TAG_ROW_GROUP_SIZE = 16384

# Descriptions longer than this are cut in the protein table
DESCRIPTION_LENGTH = 50


def short_description(description):
    """A protein description for the protein table: at most
    ``DESCRIPTION_LENGTH`` characters and '...'. A missing description (a FASTA
    header with an accession only) is ''."""
    if description is None or (isinstance(description, float) and description != description):
        return ''
    description = str(description)
    if len(description) > DESCRIPTION_LENGTH:
        return description[:DESCRIPTION_LENGTH] + '...'
    return description


def _coverage_from_ranges(starts, ends, seq_len):
    """Per-residue coverage: number of tags whose inclusive [StartPos, EndPos]
    range contains the position. Equivalent to the old per-position sum, but
    walks each tag once. StartPos/EndPos arrive as float64 (the column carries
    NaN for unplaced tags); NaN tags are skipped, matching the old comparison
    where NaN<=i and NaN>=i are both False. Integer-valued positions cast
    exactly; StartPos=-1 clamps to 0; numpy caps the slice stop."""
    coverage = np.zeros(seq_len, dtype='float')
    for s, e in zip(starts, ends):
        if s != s or e != e:          # NaN positions contribute nothing
            continue
        coverage[(int(s) if s > 0 else 0):int(e) + 1] += 1
    return coverage


def _row_modifications(row):
    """(starts, ends, masses, labels) of a FLASHTnT proteoform row's
    modifications: 1-based windows of the protein, as FLASHTnT writes them."""
    if row['ModCount'] > 0:
        mod_masses = [float(m) for m in str(row['ModMass']).split(';')]
        mod_starts = [int(float(s)) for s in str(row['ModStart']).split(';')]
        mod_ends = [int(float(s)) for s in str(row['ModEnd']).split(';')]
        if pd.isna(row['ModID']):
            mod_labels = [''] * row['ModCount']
        else:
            mod_labels = [s[:-1].replace(',', '; ') for s in str(row['ModID']).split(';')]
        return mod_starts, mod_ends, mod_masses, mod_labels
    return [], [], [], []


def _proteoform_fragments(sequence, start_index, end_index, mod_starts, mod_ends, mod_masses,
                          coverage=None, max_coverage=None):
    """Fragment masses of an identified proteoform (its stretch
    ``start_index..end_index`` of the protein, 0-based), with its modification
    windows moved to the proteoform. A window of one residue shifts the ions
    holding it; a longer window makes the ions cut inside it ambiguous (both
    masses), see ``getFragmentDataFromSeq``."""
    modifications = [(s - start_index, e - start_index, m)
                     for s, e, m in zip(mod_starts, mod_ends, mod_masses)]
    return getFragmentDataFromSeq(
        str(sequence)[start_index:end_index + 1], coverage, max_coverage, modifications
    )


def _linearize_tag_df(tag_df):
    """Expand ';'-packed multi-proteoform tag rows to one row per (tag, proteoform).

    A tag can match N proteoforms; proteoform-specific fields are ';'-packed.
    Only rows whose ProteoformIndex contains ';' expand; the rest pass through
    untouched. Both groups are written to one TSV buffer and re-read, so the
    roundtrip alone determines dtypes — matching the original code exactly
    (the regression comparator checks dtypes strictly; a pd.concat here would
    upcast int->float when the split frame is empty)."""
    is_split = tag_df['ProteoformIndex'].astype(str).str.contains(';', regex=False)

    non_split = tag_df[~is_split].copy()
    non_split['ProteoformIndex'] = non_split['ProteoformIndex'].fillna(-1)

    expanded = {c: [] for c in tag_df.columns}
    for _, row in tag_df[is_split].iterrows():
        no_items = row['ProteoformIndex'].count(';') + 1
        for c in tag_df.columns:
            if isinstance(row[c], str) and (';' in row[c]):
                expanded[c] += row[c].split(';')
            else:
                expanded[c] += [row[c]] * no_items
    split_expanded = pd.DataFrame(expanded, columns=tag_df.columns)

    buf = StringIO()
    non_split.to_csv(buf, sep='\t', index=False)
    if len(split_expanded):
        split_expanded.to_csv(buf, sep='\t', index=False, header=False)
    buf.seek(0)
    return read_flashtnt_table(buf)


def parseTnT(
        file_manager, dataset_id, deconv_mzML, anno_mzML, tag_tsv, protein_tsv,
        annotation_tsv=None, annotated_protein_tsv=None, logger=None
):
    logger.log("Progress of 'processing FLASHTnT results':", level=2)
    logger.log("0.0 %", level=2)

    tolerance = file_manager.get_results(dataset_id, ['deconv_tolerance'])['deconv_tolerance']
    # FLASHAnnotator's -out is the proteoform file with its raw annotation
    # columns appended: use it as the protein table when it is there.
    tag_df, protein_df = parseFLASHTaggerOutput(
        tag_tsv, annotated_protein_tsv if annotated_protein_tsv is not None else protein_tsv
    )
    annotation_summary = read_summary(annotated_protein_tsv)
    annotation_groups = group_annotation(read_annotation(annotation_tsv))
    # Map FLASHTagger tag-space ProteoformIndex -> protein-space index from the
    # raw frames (before protein_df is renamed and tag_df is linearized).
    tagspace_to_proteoform = build_tagspace_to_proteoform_map(tag_df, protein_df)
    logger.log("10.0 %", level=2)
    
    # protein_table
    protein_df['length'] = protein_df['DatabaseSequence'].apply(lambda x : len(x))
    protein_df = protein_df.rename(
        columns={
            'ProteoformIndex' : 'index',
            'ProteinAccession' : 'accession',
            'ProteinDescription' : 'description',
            'DatabaseSequence' : 'sequence'
        }
    )
    protein_df['description'] = protein_df['description'].apply(short_description)
    # Not every FLASHTnT version or setting writes these columns
    for column in ['ModCount', 'ModMass', 'ModStart', 'ModEnd', 'ModID']:
        if column not in protein_df.columns:
            protein_df[column] = 0 if column == 'ModCount' else np.nan
    file_manager.store_data(dataset_id, 'protein_dfs', protein_df)
    logger.log("30.0 %", level=2)

    # tag_table

    # Process tag df into a linear data format
    tag_df = _linearize_tag_df(tag_df)

    # Complete df
    tag_df['StartPosition'] = tag_df['StartPosition'] - 1
    tag_df['EndPos'] = tag_df['StartPosition'] + tag_df['Length'] - 1
    tag_df = tag_df.rename(
        columns={
            'ProteoformIndex' : 'ProteinIndex',
            'DeNovoScore' : 'Score',
            'Masses' : 'mzs',
            'StartPosition' : 'StartPos' 
        }
    )
    tag_df = tag_df.sort_values('Scan', kind='stable', ignore_index=True)
    file_manager.store_data(dataset_id, 'tag_dfs', tag_df, row_group_size=TAG_ROW_GROUP_SIZE)
    logger.log("50.0 %", level=2)

    # sequence_view & internal_fragment_map
    sequence_data = {}
    # internal_fragment_data = {}  # Disabled
    # Compute coverage
    # tag_df['ProteinIndex'] is tag-space; map to protein-space so coverage uses
    # each proteoform's own tags (the two enumerations diverge on large runs).
    proteoform_of_tag = tag_df['ProteinIndex'].map(
        lambda q: tagspace_to_proteoform.get(int(q), -1) if pd.notna(q) else -1
    )
    tag_groups = {
        pid: (g['StartPos'].to_numpy(), g['EndPos'].to_numpy())
        for pid, g in tag_df.groupby(proteoform_of_tag)[['StartPos', 'EndPos']]
    }
    for i, row in protein_df.iterrows():
        pid = row['index']
        sequence = row['sequence']
        L = len(sequence)
        if pid in tag_groups:
            starts, ends = tag_groups[pid]
            coverage = _coverage_from_ranges(starts, ends, L)
        else:
            coverage = np.zeros(L, dtype='float')
        p_cov = np.zeros(len(coverage))
        if np.max(coverage) > 0:
            p_cov = coverage/np.max(coverage)

        proteoform_start = row['StartPosition']
        proteoform_end = row['EndPosition']
        start_index = 0 if proteoform_start <= 0 else proteoform_start - 1
        end_index = len(sequence) - 1 if proteoform_end <= 0 else proteoform_end - 1


        mod_starts, mod_ends, mod_masses, mod_labels = _row_modifications(row)
        sequence = str(sequence)
        sequence_data[pid] = _proteoform_fragments(
            sequence, start_index, end_index, mod_starts, mod_ends, mod_masses, p_cov, np.max(coverage)
        )

        sequence_data[pid]['sequence'] = list(sequence)
        sequence_data[pid]['proteoform_start'] = proteoform_start - 1
        sequence_data[pid]['proteoform_end'] = proteoform_end - 1
        sequence_data[pid]['computed_mass'] = row['ProteoformMass']
        sequence_data[pid]['theoretical_mass'] = remove_ambigious(AASequence.fromString(sequence)).getMonoWeight()
        sequence_data[pid]['modifications'] = [
            {
                # Modfications are zero based
                'start' : s - 1,
                'end' : e - 1,
                'mass_diff' : m,
                'labels' : l
            } for s, e, m, l in zip(mod_starts, mod_ends, mod_masses, mod_labels)
        ]

        # Fragment envelopes FLASHAnnotator accepted on the raw spectrum
        proteoform_sequence = row.get('ProteinSequence', '')
        if not isinstance(proteoform_sequence, str) or len(proteoform_sequence) == 0:
            proteoform_sequence = sequence[start_index:end_index+1]
        # None: not annotated (results of an older pipeline); the frontend
        # then matches theoretical fragments against the deconvolved masses
        if annotation_tsv is None:
            sequence_data[pid]['annotated_fragments'] = None
        else:
            sequence_data[pid]['annotated_fragments'] = build_fragments(
                annotation_groups.get(pid, pd.DataFrame(columns=['IonType'])),
                proteoform_offset(sequence, proteoform_sequence, proteoform_start, proteoform_end),
                len(proteoform_sequence)
            )
        sequence_data[pid]['annotation_summary'] = annotation_summary.get(pid)

        # internal_fragment_data[pid] = getInternalFragmentDataFromSeq(
        #     str(sequence)[start_index:end_index+1], modifications
        # )  # Disabled

    sequence_data_table = build_table(sequence_data)
    with file_manager.parquet_sink(dataset_id, 'sequence_data') as sequence_data_path:
        pq.write_table(sequence_data_table, sequence_data_path, row_group_size=ROW_GROUP_SIZE)
    # file_manager.store_data(
    #     dataset_id, 'internal_fragment_data', internal_fragment_data
    # )  # Disabled
    logger.log("70.0 %", level=2)

    fragments = ['b', 'y']
    if file_manager.result_exists(dataset_id, 'FTnT_parameters_json'):
        tnt_settings_file = file_manager.get_results(
            dataset_id, ['FTnT_parameters_json']
        )['FTnT_parameters_json']
        with open(tnt_settings_file, 'r') as f:
            tnt_settings = json.load(f)
        if 'ion_type' in tnt_settings:
            fragments = tnt_settings['ion_type'].split('\n')
    settings = {
        'tolerance' : tolerance,
        'ion_types' : fragments
    }
    file_manager.store_data(
        dataset_id, 'settings', settings
    )
    logger.log("90.0 %", level=2)

    density_target, density_decoy = fdr_density_distribution(protein_df, logger=logger)
    file_manager.store_data(dataset_id, 'density_id_target', density_target)
    file_manager.store_data(dataset_id, 'density_id_decoy', density_decoy)
    logger.log("100.0 %", level=2)


def _density(values):
    """Kernel density of `values` on 200 points between their minimum and
    maximum. Empty (columns x, y) when there are fewer than two distinct
    values, as a kernel density needs some spread."""
    from scipy.stats import gaussian_kde  # imported here: scipy.stats takes half a second to import

    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if np.unique(values).size < 2:
        return pd.DataFrame(columns=['x', 'y'])
    try:
        kde = gaussian_kde(values)
    except (ValueError, np.linalg.LinAlgError):
        return pd.DataFrame(columns=['x', 'y'])
    x = np.linspace(values.min(), values.max(), 200)
    return pd.DataFrame({'x': x, 'y': kde(x)})


def fdr_density_distribution(df, logger=None):
    """Densities of the target and decoy q-values above 0. A side with fewer
    than two distinct values gets an empty table (the FDR plot then has no
    curve for it), never an error: a run with all identifications at q = 0,
    or a single one above, is a good run."""
    df = df[df['ProteoformLevelQvalue'] > 0]
    is_decoy = df['accession'].astype(str).str.startswith('DECOY_')
    densities = []
    for kind, qvalues in (('target', df[~is_decoy]), ('decoy', df[is_decoy])):
        qvalues = qvalues['ProteoformLevelQvalue'].dropna()
        density = _density(qvalues)
        if density.empty and len(qvalues) > 0 and logger is not None:
            logger.log(
                f"FDR plot: {len(qvalues)} {kind} q-value(s) above 0 with no spread, "
                f"no {kind} density drawn.", level=1
            )
        densities.append(density)
    return densities[0], densities[1]
