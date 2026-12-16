"""FLASHAnnotator stoichiometry output -> one oligomeric state per spectrum.

FLASHAnnotator run with ``-oligomer true`` on the FLASHTnT PrSMs writes one
row per PrSM. A complex identified in one spectrum therefore has one row per
protein, with the same oligomer columns. This module turns those rows into
one result per spectrum, by the rule FLASHAnnotator's authors give:

* ``OligomerComposition`` is ``undetermined``: the result is undetermined
  (``OligomerMS1Composition`` alone is never shown: it can name a state the
  isolation window rules out).
* ``OligomerMS1Multiple`` > 1: the MS1 spectrum shows the isolated ion is a
  multiple of what the isolation m/z alone suggests; report the MS1
  composition, charge and chance.
* otherwise the isolation m/z composition, charge and chance. When the MS1
  test kept a composition (``OligomerMS1Multiple`` 1) that is one of the
  candidates, the result is that candidate, marked as confirmed by MS1; the
  other candidates stay listed.

``OligomerComposition`` may list several candidates (``;``-separated, each as
``<composition> z<charge> (<mass difference>)``); all of them are kept.
A high chance means the result is worth a closer look, not that it is wrong.

Streamlit-free, so the workflow can call it.
"""
import re

import pandas as pd

PROTON = 1.007276

UNDETERMINED = 'undetermined'

# How a result was reached, as the Viewer names it
BASED_ON_ISOLATION = 'isolation m/z'
BASED_ON_MS1 = 'isolation m/z + MS1'
BASED_ON_CONFIRMED = 'isolation m/z, confirmed by MS1'
BASED_ON_NONE = 'none inside the window'

RESULT_COLUMNS = [
    'Scan', 'Result', 'Charge', 'Chance', 'BasedOn', 'Status',
    'Candidates', 'IsolationLow', 'IsolationHigh', 'Accessions',
    'Copies', 'Ticks', 'IonMz', 'IonMass', 'Rows',
]

_CANDIDATE = re.compile(
    r'^\s*(?P<composition>.+?)\s+z(?P<charge>\d+)\s*\((?P<delta>[+-]?[\d.]+)\)\s*$'
)
_PART = re.compile(r'(\d+)\s+(\S+)')
_EVIDENCE = re.compile(
    r'k(?P<k>\d+):\s*anchor\s+z(?P<charge>\d+)\s+(?P<mass>[\d.]+);\s*(?P<found>.*?)\s*\(chance\s+(?P<chance>[\d.eE+-]+)\)'
)
_FOUND = re.compile(r'z(\d+)\s+([\d.eE+-]+)')


def _is_blank(value):
    return value is None or (isinstance(value, float) and pd.isna(value)) or str(value).strip() == ''


def _number(value, cast=float):
    if _is_blank(value):
        return None
    try:
        return cast(float(value))
    except (TypeError, ValueError):
        return None


def parse_window(text):
    """``"5205.5-5210.5"`` -> ``(5205.5, 5210.5)``; anything else -> ``(None, None)``."""
    if _is_blank(text):
        return None, None
    match = re.match(r'^\s*([\d.]+)\s*-\s*([\d.]+)\s*$', str(text))
    if not match:
        return None, None
    return float(match.group(1)), float(match.group(2))


def parse_composition(text):
    """``"2 GRPE_ECOLI + 1 DNAK_ECOLI"`` -> ``{'GRPE_ECOLI': 2, 'DNAK_ECOLI': 1}``."""
    copies = {}
    for count, name in _PART.findall(str(text or '')):
        copies[name] = copies.get(name, 0) + int(count)
    return copies


def parse_candidates(text, charge=None, delta=None):
    """Candidates of ``OligomerComposition`` as dicts with composition,
    charge and mass difference. A single composition without ``z``/``(...)``
    takes ``charge`` and ``delta`` from the row."""
    if _is_blank(text) or str(text).strip() == UNDETERMINED:
        return []
    candidates = []
    for part in str(text).split(';'):
        part = part.strip()
        if not part:
            continue
        match = _CANDIDATE.match(part)
        if match:
            candidates.append({
                'composition': match.group('composition').strip(),
                'charge': int(match.group('charge')),
                'delta': float(match.group('delta')),
            })
        else:
            candidates.append({'composition': part, 'charge': charge, 'delta': delta})
    return candidates


def parse_evidence(text):
    """``OligomerMS1Evidence`` -> one dict per tested multiple ``k``: the
    anchor charge and mass, the other charge states found with their scores
    and the chance. ``"k2: anchor z16 64674.3; z15 0.167 z17 0.031 (chance
    0.005); ..."`` -> ``[{'k': 2, 'charge': 16, 'mass': 64674.3, 'found':
    {15: 0.167, 17: 0.031}, 'chance': 0.005}, ...]``."""
    if _is_blank(text):
        return []
    tests = []
    for match in _EVIDENCE.finditer(str(text)):
        tests.append({
            'k': int(match.group('k')),
            'charge': int(match.group('charge')),
            'mass': float(match.group('mass')),
            'found': {int(z): float(score) for z, score in _FOUND.findall(match.group('found'))},
            'chance': float(match.group('chance')),
        })
    return tests


def _copies_list(composition, times=1):
    """``"2 GRPE_ECOLI + 1 DNAK_ECOLI"`` -> ``[['GRPE_ECOLI', 2], ['DNAK_ECOLI', 1]]``
    in the order written, each count multiplied by ``times``."""
    copies = []
    for count, name in _PART.findall(str(composition or '')):
        copies.append([name, int(count) * times])
    return copies


def _composition_text(copies):
    return ' + '.join(f'{count} {name}' for name, count in copies)


def table_rows(first, get):
    """The rows the stoichiometry table shows for one spectrum: every
    composition that fits the isolation m/z (when none fits, the closest one,
    marked outside the window), then each larger complex the MS1 spectrum was
    tested for. ``get(column)`` reads the spectrum's oligomer columns."""
    composition = '' if _is_blank(get('OligomerComposition')) else str(get('OligomerComposition')).strip()
    charge = _number(get('OligomerCharge'), int)
    delta = _number(get('MassDifference'))
    low, high = parse_window(get('IsolationWindow'))
    center = (low + high) / 2 if low is not None else None
    chance = _number(get('OligomerChance'))
    best_text = '' if _is_blank(get('OligomerBest')) else str(get('OligomerBest')).strip()
    ms1_multiple = _number(get('OligomerMS1Multiple'), int) or 0

    rows = []
    if composition and composition != UNDETERMINED:
        candidates = parse_candidates(composition, charge, delta)
        inside = True
    elif best_text:
        candidates = [{'composition': best_text, 'charge': charge, 'delta': delta}]
        inside = False
    else:
        candidates = []
        inside = False
    best_copies = parse_composition(best_text) if best_text else (
        parse_composition(candidates[0]['composition']) if candidates else {})
    for candidate in candidates:
        copies = _copies_list(candidate['composition'])
        is_best = parse_composition(candidate['composition']) == best_copies
        # Each candidate has its own charge, so its own ion mass at the window centre
        mass = None
        if center is not None and candidate['charge'] and candidate['delta'] is not None:
            mass = round((center - PROTON) * candidate['charge'] - candidate['delta'], 2)
        rows.append({
            'kind': 'isolated',
            'copies': copies,
            'composition': _composition_text(copies),
            'charge': candidate['charge'],
            'mass': mass,
            'delta': candidate['delta'],
            'chance': chance if is_best else None,
            'inside': inside,
            'best': is_best and ms1_multiple <= 1 and inside,
            'k': 1,
        })
    base = _copies_list(best_text) if best_text else (rows[0]['copies'] if rows else [])
    tests = parse_evidence(get('OligomerMS1Evidence'))
    # A complex of k units at k times the charge lands on the isolated ion's
    # m/z, so when the MS1 spectrum decided for one, it is the isolated ion:
    # listed first among its candidates, as the result
    decided = next((t for t in tests if ms1_multiple > 1 and t['k'] == ms1_multiple), None)
    base_row = next((r for r in rows if r['copies'] == base), None)
    if decided is not None and base_row is not None and base_row['charge']:
        copies = [[name, count * decided['k']] for name, count in base]
        rows.insert(0, {
            'kind': 'isolated',
            'copies': copies,
            'composition': _composition_text(copies),
            'charge': base_row['charge'] * decided['k'],
            'mass': None if base_row['mass'] is None else round(base_row['mass'] * decided['k'], 2),
            'delta': None if base_row['delta'] is None else round(base_row['delta'] * decided['k'], 2),
            'chance': decided['chance'],
            'inside': base_row['inside'],
            'best': bool(base_row['inside']),
            'k': decided['k'],
            'found': {str(z): score for z, score in decided['found'].items()},
            'from_ms1': True,
        })
    for test in tests:
        if rows and rows[0].get('from_ms1') and test is decided:
            continue  # listed as the isolated ion
        copies = [[name, count * test['k']] for name, count in base]
        rows.append({
            'kind': 'ms1',
            'copies': copies,
            'composition': _composition_text(copies),
            'charge': test['charge'],
            'mass': test['mass'],
            'delta': None,
            'chance': test['chance'],
            'inside': None,
            'best': test['k'] == ms1_multiple and ms1_multiple > 1 and decided is not None
            and base_row is None,
            'k': test['k'],
            'found': {str(z): score for z, score in test['found'].items()},
        })
    return rows


def protein_name(accession):
    """``sp|P61889|MDH_ECOLI`` -> ``MDH_ECOLI``; a bare header stays as it is."""
    parts = str(accession).split('|')
    return parts[2] if len(parts) >= 3 and parts[2] else parts[-1]


def uniprot_accession(accession):
    """``sp|P61889|MDH_ECOLI`` -> ``P61889``; a header without a UniProt
    accession (``AQPZ``) -> None."""
    parts = str(accession).split('|')
    if len(parts) >= 3 and parts[0] in ('sp', 'tr') and parts[1]:
        return parts[1]
    return None


def _key_column(df):
    for column in ('Scan', 'Spectrum'):
        if column in df.columns:
            return column
    raise ValueError('stoichiometry table has neither a Scan nor a Spectrum column')


def _scan_result(scan, rows):
    first = rows.iloc[0]
    get = lambda column: first[column] if column in rows.columns else None  # noqa: E731

    names = {}
    for value in rows.get('ProteinAccession', pd.Series(dtype=object)).dropna():
        names.setdefault(protein_name(value), uniprot_accession(value))

    composition = '' if _is_blank(get('OligomerComposition')) else str(get('OligomerComposition')).strip()
    charge = _number(get('OligomerCharge'), int)
    chance = _number(get('OligomerChance'))
    delta = _number(get('MassDifference'))
    low, high = parse_window(get('IsolationWindow'))
    center = (low + high) / 2 if low is not None else None

    ms1_multiple = _number(get('OligomerMS1Multiple'), int) or 0
    candidates = parse_candidates(composition, charge, delta)

    ticks = []
    for candidate in candidates:
        tick_charge = candidate['charge']
        tick_delta = candidate['delta']
        if center is None or not tick_charge or tick_delta is None:
            continue
        ticks.append({
            'mz': center - tick_delta / tick_charge,
            'label': f"{candidate['composition']} z{tick_charge} ({tick_delta:+.1f})",
            'source': 'isolation',
            'composition': candidate['composition'],
        })

    ms1_composition = get('OligomerMS1Composition')
    ms1_copies = None if _is_blank(ms1_composition) else parse_composition(ms1_composition)
    confirmed = None
    if ms1_multiple == 1 and ms1_copies:
        confirmed = next((c for c in candidates if parse_composition(c['composition']) == ms1_copies), None)

    if composition == UNDETERMINED or not composition:
        result, result_charge, result_chance = UNDETERMINED, None, None
        based_on, status = BASED_ON_NONE, 'undetermined'
        chosen = None
    elif ms1_multiple > 1:
        result = str(get('OligomerMS1Composition')).strip()
        result_charge = _number(get('OligomerMS1Charge'), int)
        result_chance = _number(get('OligomerMS1Chance'))
        based_on, status = BASED_ON_MS1, 'single'
        chosen = result
        ms1_mass = _number(get('OligomerMS1Mass'))
        if ms1_mass and result_charge:
            ticks.append({
                'mz': ms1_mass / result_charge + PROTON,
                'label': f'{result} z{result_charge} (MS1)',
                'source': 'ms1',
            })
    elif confirmed is not None:
        result = confirmed['composition']
        result_charge = confirmed['charge']
        result_chance = chance
        based_on, status = BASED_ON_CONFIRMED, 'single'
        chosen = result
        for tick in ticks:
            tick['confirmed'] = tick['composition'] == result
    else:
        if len(candidates) > 1:
            result = '; '.join(f"{c['composition']} z{c['charge']}" for c in candidates)
        else:
            result = candidates[0]['composition'] if candidates else composition
        result_charge = charge if len(candidates) <= 1 else None
        result_chance = chance
        based_on = BASED_ON_ISOLATION
        status = 'several' if len(candidates) > 1 else 'single'
        chosen = candidates[0]['composition'] if len(candidates) == 1 else None

    copies = None
    if chosen:
        wanted = parse_composition(chosen)
        accessions = {name: names.get(name) for name in wanted}
        if wanted and all(accessions.values()):
            copies = {accessions[name]: count for name, count in wanted.items()}

    return {
        'Scan': scan,
        'Result': result,
        'Charge': result_charge,
        'Chance': result_chance,
        'BasedOn': based_on,
        'Status': status,
        'Candidates': candidates,
        'IsolationLow': low,
        'IsolationHigh': high,
        'Accessions': {name: acc for name, acc in names.items()},
        'Copies': copies,
        'Ticks': ticks,
        'IonMz': center,
        'IonMass': _number(get('IonMass')),
        'Rows': table_rows(first, get),
    }


def summarize(df):
    """One row per spectrum (see the module docstring for the rule)."""
    if df is None or df.empty or 'OligomerComposition' not in df.columns:
        return pd.DataFrame(columns=RESULT_COLUMNS)
    key = _key_column(df)
    results = [_scan_result(scan, rows) for scan, rows in df.groupby(key, sort=True)]
    return pd.DataFrame(results, columns=RESULT_COLUMNS)


def read_stoichiometry(path):
    """Read a FLASHAnnotator stoichiometry file into one row per spectrum;
    an absent or empty file gives an empty frame."""
    try:
        df = pd.read_csv(path, sep='\t')
    except (pd.errors.EmptyDataError, FileNotFoundError, ValueError):
        return pd.DataFrame(columns=RESULT_COLUMNS)
    return summarize(df)


def ms1_peaks(mzml, limit=5000):
    """The peaks ``[[m/z, intensity], ...]`` of the MS1 spectrum the
    stoichiometry was tested on (the most intense one when the file holds
    several), the ``limit`` most intense kept, in m/z order. The table draws
    the charge states of each composition from them. A file without an MS1
    spectrum (an averaged native scan can be written as MS2) gives its most
    intense spectrum of any level."""
    import pyopenms as oms
    experiment = oms.MSExperiment()
    oms.MzMLFile().load(str(mzml), experiment)
    spectra = [s for s in experiment if s.getMSLevel() == 1] or list(experiment)
    best, best_total = None, -1.0
    for spectrum in spectra:
        _, intensity = spectrum.get_peaks()
        total = float(intensity.sum()) if len(intensity) else 0.0
        if total > best_total:
            best, best_total = spectrum, total
    if best is None:
        return []
    mz, intensity = best.get_peaks()
    order = intensity.argsort()[::-1][:limit]
    return sorted([[round(float(mz[i]), 4), float(intensity[i])] for i in order])


def write_peaks(peaks, path):
    """Write peaks as a two-column TSV (``mz``, ``intensity``)."""
    pd.DataFrame(peaks, columns=['mz', 'intensity']).to_csv(path, sep='\t', index=False)


def read_peaks(path):
    """Peaks written by :func:`write_peaks`; an absent file gives none."""
    try:
        df = pd.read_csv(path, sep='\t')
    except (pd.errors.EmptyDataError, FileNotFoundError, ValueError):
        return []
    return df[['mz', 'intensity']].values.tolist()
