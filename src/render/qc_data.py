"""Input frames of the run-level QC panels.

Distributions over a whole run, to catch a failed acquisition, calibration
drift or poor deconvolution before reading identifications (MetaDraw's QC
histograms, TDAuditor's run metrics). Everything comes from results
FLASHDeconv and FLASHTnT already wrote; like insight_data, the module is free
of Streamlit and openms-insight.

Each function returns a lazy frame of (series, x, y) points for a SeriesPlot.
"""

import numpy as np
import polars as pl

from src.render import insight_data, validation_data

POINT_SCHEMA = {'series': pl.String, 'x': pl.Float64, 'y': pl.Float64}
HISTOGRAM_BINS = 50


def _points(rows):
    return pl.DataFrame(rows, schema=POINT_SCHEMA, orient='row').lazy()


def histogram(values_by_series, bins=HISTOGRAM_BINS, value_range=None, integer=False):
    """Counts per bin (bin centres as x) of every series, on shared bins.

    `integer` counts every whole value on its own (charges)."""
    present = {k: np.asarray(v, dtype=float) for k, v in values_by_series.items()}
    present = {k: v[np.isfinite(v)] for k, v in present.items()}
    present = {k: v for k, v in present.items() if v.size}
    if not present:
        return _points([])
    every = np.concatenate(list(present.values()))
    lo, hi = value_range if value_range else (every.min(), every.max())
    if integer:
        edges = np.arange(np.floor(lo) - 0.5, np.ceil(hi) + 1.5)
    else:
        if hi <= lo:
            hi = lo + 1
        edges = np.linspace(lo, hi, bins + 1)
    centres = (edges[:-1] + edges[1:]) / 2
    rows = []
    for series, values in present.items():
        counts, _ = np.histogram(values, bins=edges)
        rows.extend((series, float(c), float(n)) for c, n in zip(centres, counts))
    return _points(rows)


def _masses(file_manager, dataset_id):
    """Every deconvolved mass with its spectrum's MS level and retention time."""
    scans = insight_data.scan_table(file_manager, dataset_id).select(
        pl.col('index').alias('scan_idx'), 'MSLevel', 'RT'
    )
    return (
        insight_data.mass_table(file_manager, dataset_id)
        .join(scans, on='scan_idx')
        .with_columns(pl.format('MS{}', pl.col('MSLevel')).alias('series'))
        .collect()
    )


def _by_level(masses, column):
    return {
        series: group[column].to_numpy()
        for (series,), group in masses.group_by(['series'], maintain_order=True)
    }


def qscore_distribution(file_manager, dataset_id):
    masses = _masses(file_manager, dataset_id).sort('MSLevel')
    return histogram(_by_level(masses, 'QScore'), value_range=(0.0, 1.0))


def mass_distribution(file_manager, dataset_id):
    masses = _masses(file_manager, dataset_id).sort('MSLevel')
    return histogram(_by_level(masses, 'MonoMass'))


def charge_distribution(file_manager, dataset_id):
    """Masses per charge state: a mass counts for every charge from its
    lowest to its highest."""
    masses = _masses(file_manager, dataset_id).sort('MSLevel')
    charges = masses.select(
        'series',
        pl.int_ranges(pl.col('MinCharges'), pl.col('MaxCharges') + 1).alias('charge'),
    ).explode('charge').drop_nulls('charge')
    return histogram(_by_level(charges, 'charge'), integer=True)


def masses_per_spectrum(file_manager, dataset_id):
    """Number of deconvolved masses of every spectrum against its retention
    time, per MS level."""
    scans = insight_data.scan_table(file_manager, dataset_id).collect().sort('RT')
    return (
        scans.select(
            pl.format('MS{}', pl.col('MSLevel')).alias('series'),
            pl.col('RT').cast(pl.Float64).alias('x'),
            pl.col('#Masses').cast(pl.Float64).alias('y'),
        )
        .sort(['series', 'x'])
        .lazy()
    )


def identifications_over_time(file_manager, dataset_id, q_threshold=0.01, window=60.0):
    """Proteoform-spectrum matches per `window` seconds of retention time: the
    best hit of every spectrum, and those within the q-value threshold (when
    FLASHTnT estimated q-values)."""
    proteins = insight_data.proteins(file_manager, dataset_id).filter(pl.col('is_best'))
    scans = insight_data.scan_table(file_manager, dataset_id).select(
        pl.col('index').alias('scan_idx'), 'RT'
    )
    hits = proteins.join(scans, on='scan_idx').select('RT', 'ProteoformLevelQvalue').collect()
    if hits.is_empty():
        return _points([])
    rows = []
    bins = (hits['RT'] // window).cast(pl.Int64)
    for series, mask in (
        ('Best hit per spectrum', np.ones(hits.height, dtype=bool)),
        (f'q ≤ {q_threshold:g}', (
            (hits['ProteoformLevelQvalue'] >= 0) & (hits['ProteoformLevelQvalue'] <= q_threshold)
        ).fill_null(False).to_numpy()),
    ):
        if series != 'Best hit per spectrum' and not mask.any():
            continue
        counts = pl.DataFrame({'bin': bins.to_numpy()[mask]}).group_by('bin').len().sort('bin')
        rows.extend(
            (series, (b + 0.5) * window, float(n))
            for b, n in counts.iter_rows()
        )
    return _points(rows)


def sequence_coverage(file_manager, dataset_id, bins=20):
    """How much of its sequence the fragments of the best hit of every
    spectrum cover: PrSMs per 5 % of sequence coverage."""
    proteins = insight_data.proteins(file_manager, dataset_id).filter(pl.col('is_best'))
    if 'Coverage(%)' not in proteins.collect_schema().names():
        return _points([])
    coverage = proteins.select(pl.col('Coverage(%)').cast(pl.Float64)).collect().to_series()
    return histogram({'PrSMs': coverage.to_numpy()}, bins=bins, value_range=(0, 100))


def fragment_error_over_time(file_manager, dataset_id):
    """Median fragment mass error (ppm) of the best hit of every spectrum
    against its retention time: a trend shows calibration drift."""
    errors = validation_data.fragment_errors(file_manager, dataset_id)
    proteins = insight_data.proteins(file_manager, dataset_id).filter(pl.col('is_best'))
    scans = insight_data.scan_table(file_manager, dataset_id).select(
        pl.col('index').alias('scan_idx'), 'RT'
    )
    return (
        errors.group_by('proteoform_index')
        .agg(pl.col('ppm_error').median().alias('y'))
        .join(proteins.select(pl.col('index').alias('proteoform_index'), 'scan_idx'),
              on='proteoform_index')
        .join(scans, on='scan_idx')
        .select(
            pl.lit('Median fragment error').alias('series'),
            pl.col('RT').cast(pl.Float64).alias('x'),
            pl.col('y').cast(pl.Float64),
        )
        .sort('x')
    )


# -- Shift localization ---------------------------------------------------------

def _numbers(value, cast=float):
    """``;``-separated values of a FLASHTnT modification column (or one number)."""
    if value is None:
        return []
    parts = [value] if isinstance(value, (int, float)) else str(value).split(';')
    out = []
    for part in parts:
        try:
            number = float(part)
        except (TypeError, ValueError):
            out.append(None)
            continue
        out.append(None if np.isnan(number) else cast(number))
    return out


def unexplained_windows(hit):
    """The (first, last) database residues, 0-based, of every mass shift of a
    PrSM the search did not name (``ModVariable`` 0): variable modifications
    such as an N-terminal acetylation and fixed modifications are left out.
    Without ``ModVariable`` every reported shift counts."""
    masses = _numbers(hit.get('ModMass'))
    starts = _numbers(hit.get('ModStart'), int)
    ends = _numbers(hit.get('ModEnd'), int)
    variable = _numbers(hit.get('ModVariable'))
    windows = []
    for i, mass in enumerate(masses):
        if mass is None or i >= len(starts) or starts[i] is None:
            continue
        if i < len(variable) and variable[i] is not None and variable[i] != 0:
            continue
        end = ends[i] if i < len(ends) and ends[i] is not None else starts[i]
        windows.append((starts[i] - 1, end - 1))
    return windows


def fragment_spans(entry, tolerance, ion_types):
    """The database residues (first, last; 0-based) every observed fragment of
    one proteoform covers: FLASHAnnotator's envelopes where the results have
    them, else the fragments the sequence view matches."""
    annotated = entry.get('annotated_fragments')
    if annotated:
        return [(f['start'], f['end']) for f in annotated
                if f.get('start') is not None and f.get('end') is not None]
    entry.setdefault('proteoform_start', entry.get('start_position'))
    entry.setdefault('proteoform_end', entry.get('end_position'))
    start = max(int(entry.get('proteoform_start') or 0), 0)
    end = entry.get('proteoform_end')
    end = int(end) if end is not None and end >= 0 else len(entry.get('sequence') or []) - 1
    spans = []
    for row in validation_data.match_fragments(entry, entry.get('MonoMass'), tolerance, ion_types):
        if row['ion_type'] in validation_data.PREFIX_IONS:
            spans.append((start, row['residue']))
        else:
            spans.append((row['residue'], end))
    return spans


def holds_window(spans, windows):
    """Whether one fragment covers a whole window of a shift."""
    return any(lo <= first and hi >= last for first, last in windows for lo, hi in spans)


def shift_localization_counts(file_manager, dataset_id, q_threshold=0.01):
    """The steps from a run's fragmentation spectra to mass shifts an observed
    fragment ion holds whole: ``ms2`` spectra, those ``identified`` (best hit
    within the q-value threshold, or every best hit when FLASHTnT estimated no
    q-values), the identified ones whose hit carries a shift the search did
    not name (``shifted``) and those where one matched fragment covers the
    whole window of such a shift (``held``)."""
    ms2 = insight_data.scan_table(file_manager, dataset_id).filter(
        pl.col('MSLevel') == 2).select(pl.len()).collect().item()
    counts = {'ms2': int(ms2), 'identified': 0, 'shifted': 0, 'held': 0}
    if insight_data.result_path(file_manager, dataset_id, 'protein_dfs') is None:
        return counts
    hits = insight_data.proteins(file_manager, dataset_id).filter(pl.col('is_best')).collect()
    if 'ProteoformLevelQvalue' in hits.columns:
        q = hits['ProteoformLevelQvalue'].cast(pl.Float64, strict=False)
        if (q >= 0).any():
            hits = hits.filter(((q >= 0) & (q <= q_threshold)).fill_null(False))
    # One identification per spectrum
    hits = hits.unique('scan_idx', keep='first', maintain_order=True)
    counts['identified'] = hits.height
    windows = {}
    for hit in hits.iter_rows(named=True):
        found = unexplained_windows(hit)
        if found:
            windows[hit['index']] = found
    counts['shifted'] = len(windows)
    if not windows or insight_data.result_path(file_manager, dataset_id, 'sequence_data') is None:
        return counts
    settings = {}
    if insight_data.result_path(file_manager, dataset_id, 'settings') is not None:
        settings = file_manager.get_results(dataset_id, ['settings'])['settings'] or {}
    tolerance = float(settings.get('tolerance') or 10.0)
    ion_types = [i for i in (settings.get('ion_types') or ['b', 'c', 'y', 'z'])
                 if i in validation_data.PREFIX_IONS + validation_data.SUFFIX_IONS]
    sequences = insight_data.proteoform_sequences(file_manager, dataset_id).filter(
        pl.col('proteoform_index').is_in(list(windows))).collect()
    held = set()
    for entry in sequences.iter_rows(named=True):
        index = entry['proteoform_index']
        if index not in held and holds_window(fragment_spans(entry, tolerance, ion_types), windows[index]):
            held.add(index)
    counts['held'] = len(held)
    return counts


CHROMATOGRAM_SERIES = {
    'tic': 'TIC (raw)',
    'bpc': 'Base peak (raw)',
    'deconv': 'Deconvolved TIC',
}


def chromatogram_level(file_manager, dataset_id):
    """Lowest MS level of a run's spectra (1 unless it has MS2 only)."""
    level = insight_data.scan_table(file_manager, dataset_id).select(
        pl.col('MSLevel').min()
    ).collect().item()
    return 1 if level is None else int(level)


def chromatograms(file_manager, dataset_id, ms_level=None):
    """Total ion, base peak and deconvolved total intensity of every spectrum
    of one MS level against its retention time. Without
    `ms_level`, the lowest level the run has: MS1, or MS2 for runs of
    fragmentation spectra only.

    One row per (series, spectrum) with the spectrum `index`, so a click on a
    point selects that spectrum. The deconvolved series is the summed
    intensity of the spectrum's deconvolved masses."""
    if ms_level is None:
        ms_level = chromatogram_level(file_manager, dataset_id)
    scans = insight_data.scan_table(file_manager, dataset_id).filter(pl.col('MSLevel') == ms_level).select('index', pl.col('RT').cast(pl.Float64).alias('x'))
    raw = insight_data.spectra(file_manager, dataset_id, 'anno_spectrum').select(
        'index',
        pl.col('SumIntensity_Anno').list.sum().cast(pl.Float64).alias('tic'),
        pl.col('SumIntensity_Anno').list.max().cast(pl.Float64).alias('bpc'),
    )
    frame = scans.join(raw, on='index', how='left')
    value_columns = ['tic', 'bpc']
    if insight_data.result_path(file_manager, dataset_id, 'deconv_spectrum') is not None:
        deconv = insight_data.spectra(file_manager, dataset_id, 'deconv_spectrum').select(
            'index', pl.col('SumIntensity').list.sum().cast(pl.Float64).alias('deconv'),
        )
        frame = frame.join(deconv, on='index', how='left')
        value_columns.append('deconv')
    order = {name: rank for rank, name in enumerate(CHROMATOGRAM_SERIES)}
    return (
        frame.unpivot(index=['index', 'x'], on=value_columns, variable_name='key', value_name='y')
        .with_columns(
            pl.col('y').fill_null(0.0),
            pl.col('key').replace_strict(order, return_dtype=pl.Int64).alias('rank'),
            pl.col('key').replace_strict(CHROMATOGRAM_SERIES, return_dtype=pl.String).alias('series'),
        )
        .sort(['rank', 'x'])
        .select('series', 'x', 'y', 'index')
    )
