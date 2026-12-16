"""Drawing of the oligomeric state FLASHAnnotator found (``stoichiometry``).

The figure is the isolation window on the m/z axis, shaded, with one tick per
candidate composition at the m/z its complex would have (window centre minus
its mass difference over its charge), labelled ``composition zCharge (Δ)``;
the MS1 result, when FLASHAnnotator used an MS1 spectrum, is a tick of its own.
The table lists every spectrum with its result and links to the spectrum
selection of the other components.

Rows come from :func:`src.parse.stoichiometry.summarize`.
"""

from __future__ import annotations

import re

import plotly.graph_objects as go
import polars as pl

from src.common.plot_style import MATCHED, PEAK, PICKED
from src.parse import stoichiometry
from src.viz.columns import fixed

MS1 = '#c2188b'  # magenta: a result the MS1 spectrum decided

# Colour of a result by what decided it
RESULT_COLORS = {
    stoichiometry.BASED_ON_ISOLATION: MATCHED,
    stoichiometry.BASED_ON_MS1: MS1,
    stoichiometry.BASED_ON_CONFIRMED: MS1,
    stoichiometry.BASED_ON_NONE: PEAK,
}


def tick_color(row: dict, tick: dict) -> str:
    """Blue for the one candidate, orange for one of several, grey when the
    result is undetermined, magenta for the MS1 result."""
    if tick.get('source') == 'ms1':
        return MS1
    if row.get('BasedOn') == stoichiometry.BASED_ON_CONFIRMED:
        # MS1 confirmed this candidate; the others are grey
        return MS1 if tick.get('confirmed') else PEAK
    if row.get('Status') == 'undetermined':
        return PEAK
    if row.get('Status') == 'several':
        return PICKED
    if row.get('BasedOn') == stoichiometry.BASED_ON_MS1:
        # The MS1 result replaced this candidate
        return PEAK
    return MATCHED


def result_text(row: dict) -> str:
    """The result as one line: composition, charge and chance."""
    if row.get('Status') == 'undetermined':
        return 'undetermined'
    # a UniProt header (sp|P60844|AQPZ_ECOLI) reads as its entry name
    text = re.sub(r'\b(?:sp|tr)\|[^|\s]+\|(\S+)', r'\1', str(row.get('Result') or ''))
    if row.get('Charge'):
        text += f" at {int(row['Charge'])}+"
    return text


def figure(row: dict, dark: bool = False) -> go.Figure:
    """The isolation window with a tick per candidate of one spectrum."""
    low, high = row.get('IsolationLow'), row.get('IsolationHigh')
    ticks = list(row.get('Ticks') or [])
    fig = go.Figure()
    band = 'rgba(49, 87, 233, 0.16)' if not dark else 'rgba(120, 145, 241, 0.22)'
    xs = [t['mz'] for t in ticks]
    if low is not None and high is not None:
        fig.add_vrect(x0=low, x1=high, fillcolor=band, line_width=0, layer='below')
        xs += [low, high]
        center = (low + high) / 2
        fig.add_vline(x=center, line=dict(color=PEAK, width=1, dash='dot'))
    if not xs:
        xs = [0.0, 1.0]
    span = max(max(xs) - min(xs), 1.0)
    # Labels sit on a backing so the window's edge does not run through them
    label_bg = 'rgba(255, 255, 255, 0.85)' if not dark else 'rgba(14, 17, 23, 0.85)'
    # Labels alternate between two heights so neighbours do not overlap
    for i, tick in enumerate(sorted(ticks, key=lambda t: t['mz'])):
        color = tick_color(row, tick)
        height = 0.82 if i % 2 == 0 else 0.56
        fig.add_scatter(
            x=[tick['mz'], tick['mz']], y=[0, height], mode='lines',
            line=dict(color=color, width=3), hoverinfo='text',
            hovertext=f"{tick['label']}<br>{tick['mz']:,.2f} m/z", showlegend=False,
        )
        fig.add_annotation(
            x=tick['mz'], y=height, text=tick['label'], showarrow=False, yanchor='bottom',
            font=dict(color=color, size=12), bgcolor=label_bg, borderpad=2,
        )
    if low is not None and high is not None:
        fig.add_annotation(
            x=(low + high) / 2, y=1.0, yref='paper', yanchor='bottom', showarrow=False,
            text=f'Isolation window {low:.2f} to {high:.2f} m/z', font=dict(size=11, color=PEAK),
        )
    fig.update_layout(
        height=260, showlegend=False, margin=dict(l=20, r=20, t=40, b=50),
        xaxis=dict(title='m/z', range=[min(xs) - 0.25 * span, max(xs) + 0.25 * span],
                   tickformat='.1f', showgrid=False),
        yaxis=dict(visible=False, range=[0, 1.12], fixedrange=True),
    )
    return fig


COLUMNS = [
    {"title": "Scan", "field": "Scan", "sorter": "number", "hozAlign": "right", "width": 70},
    {"title": "Oligomeric state", "field": "Result", "widthGrow": 3, "tooltip": True,
     "headerTooltip": "Copies of each protein in the isolated ion. Several candidates are listed "
                      "when the isolation window fits more than one."},
    {"title": "Charge", "field": "Charge", "sorter": "number", "hozAlign": "right", "width": 80},
    {"title": "Chance", "field": "Chance", "sorter": "number", "hozAlign": "right", **fixed(3),
     "headerTooltip": "The chance that a wrong composition fits this well. A high value means "
                      "the result deserves a closer look, not that it is wrong."},
    {"title": "Based on", "field": "BasedOn", "widthGrow": 1},
    {"title": "Proteins", "field": "Proteins", "widthGrow": 2, "tooltip": True},
]


def table_frame(rows) -> pl.DataFrame:
    """The table's rows from the summarized results (plain columns only)."""
    return pl.DataFrame(
        {
            'Scan': [int(r['Scan']) for r in rows],
            'Result': [result_text(r) for r in rows],
            'Charge': [None if r.get('Charge') is None else int(r['Charge']) for r in rows],
            'Chance': [None if r.get('Chance') is None else float(r['Chance']) for r in rows],
            'BasedOn': [r.get('BasedOn') or '' for r in rows],
            'Proteins': [', '.join(sorted((r.get('Accessions') or {}).keys())) for r in rows],
        },
        schema={'Scan': pl.Int64, 'Result': pl.Utf8, 'Charge': pl.Int64, 'Chance': pl.Float64,
                'BasedOn': pl.Utf8, 'Proteins': pl.Utf8},
    )


def table_settings(spectrum: str = 'scan') -> dict:
    return dict(
        column_definitions=COLUMNS, index_field='scan_idx', interactivity={spectrum: 'scan_idx'},
        title='Oligomeric state per spectrum', initial_sort=[{"column": "Scan", "dir": "asc"}],
        layout='fitColumns', default_row=0,
    )


def table_height(rows: int, most: int = 376) -> int:
    return min(most, 124 + 34 * max(rows, 1))


# --- The oligomer table (src/render/stoichiometry_table) ---------------------

PROTON = 1.007276
PEAK_TOLERANCE = 0.6  # m/z: a charge state is found when a peak lies this close
PEAK_FLOOR = 0.005  # ... and holds at least this share of the base peak
STATES_AROUND = 3  # charge states drawn on each side of the row's charge
SPECTRUM_PEAKS = 400  # most peaks sent per mini spectrum

# One colour per protein, in the order the complex names them
PROTEIN_COLORS = ['#3157e9', '#ff7501', '#14a37f', '#c0189a', '#8a5cf6', '#0ea5b7']


def window_peak(peaks, low, high):
    """m/z of the most intense MS1 peak inside the isolation window, or None."""
    inside = [p for p in peaks or [] if low is not None and high is not None and low <= p[0] <= high]
    return max(inside, key=lambda p: p[1])[0] if inside else None


def charge_states(peaks, mass, charge, k=1):
    """The mini spectrum of one row: the MS1 peaks around the charge states
    ``charge - 3`` … ``charge + 3`` of ``mass`` and, per state, where it is
    expected and the peak found there (None when none is).

    ``role`` is 'own' for the row's charge, 'shared' for a state of a complex of
    ``k`` units that the smaller unit has too (its charge a multiple of ``k``),
    else 'state'."""
    if not peaks or mass is None or not charge:
        return None
    charge = int(charge)
    expected = {z: (mass + z * PROTON) / z for z in range(charge - STATES_AROUND, charge + STATES_AROUND + 1)
                if z > 0}
    low, high = min(expected.values()), max(expected.values())
    pad = (high - low) * 0.06 + 2
    low, high = low - pad, high + pad
    base = max(p[1] for p in peaks) or 1.0
    shown = [p for p in peaks if low <= p[0] <= high]
    if len(shown) > SPECTRUM_PEAKS:
        shown = sorted(sorted(shown, key=lambda p: -p[1])[:SPECTRUM_PEAKS])
    states = []
    for z, mz in expected.items():
        near = [p for p in peaks if abs(p[0] - mz) <= PEAK_TOLERANCE and p[1] > PEAK_FLOOR * base]
        hit = max(near, key=lambda p: p[1]) if near else None
        role = 'own' if z == charge else 'shared' if k > 1 and z % k == 0 else 'state'
        states.append({'z': z, 'mz': round(mz, 3), 'found': None if hit is None else round(hit[1], 1),
                       'role': role})
    top = max([p[1] for p in shown] + [s['found'] or 0 for s in states] + [1.0])
    return {'low': round(low, 3), 'high': round(high, 3), 'top': top,
            'peaks': [[round(m, 3), round(i, 1)] for m, i in shown], 'states': states}


def protein_colors(row) -> dict:
    """{protein name: colour}, one colour per protein of the spectrum."""
    names = list((row.get('Accessions') or {}).keys())
    for r in row.get('Rows') or []:
        names += [name for name, _ in r.get('copies') or []]
    return {name: PROTEIN_COLORS[i % len(PROTEIN_COLORS)] for i, name in enumerate(dict.fromkeys(names))}


def row_copies(table_row, accessions) -> dict | None:
    """{UniProt accession: copies} of a table row, None when a protein has no accession."""
    copies = {}
    for name, n in table_row.get('copies') or []:
        acc = (accessions or {}).get(name)
        if not acc:
            return None
        copies[acc] = copies.get(acc, 0) + int(n)
    return copies or None


def short_name(name) -> str:
    """A protein's name in the table: the entry name of a UniProt header
    (sp|P60844|AQPZ_ECOLI reads AQPZ), without its species."""
    parts = str(name).split('|')
    entry = parts[2] if len(parts) >= 3 and parts[2] else parts[-1]
    return re.sub(r'_[A-Z0-9]+$', '', entry)


GROUPS = {'isolated': 'Isolated ion', 'ms1': 'Larger complexes in MS1'}


def caption_text(row: dict) -> str:
    """The line below the result: scan, chance and what decided it."""
    details = [f"Scan {row['Scan']}"] if row.get('Scan') is not None else []
    if row.get('Chance') is not None:
        details.append(f"chance {row['Chance']:.2g}")
    if row.get('BasedOn'):
        details.append(f"based on {row['BasedOn']}")
    return ' · '.join(details)


def window_placement(rows: list, i: int) -> tuple | None:
    """(charge, mass, offset) a row is placed in the isolation window with.

    A candidate of the isolated ion is placed at its own charge. ``k`` copies
    of a composition at ``k`` times its charge land on the very m/z of that
    composition, so a larger complex the MS1 spectrum was tested for is placed
    at that charge, with ``k`` times the composition's mass and offset: every
    row sits on the same m/z scale (2 copies at 16+ where 1 copy at 8+ is)."""
    r = rows[i]
    if r.get('kind') == 'isolated':
        if r.get('mass') is None or not r.get('charge'):
            return None
        return r['charge'], r['mass'], r.get('delta')
    k = int(r.get('k') or 1)
    base = [[name, count // k] for name, count in r.get('copies') or []]
    if k < 1 or any(count % k for _, count in r.get('copies') or []):
        return None
    for b in rows:
        if b.get('kind') == 'isolated' and b.get('copies') == base \
                and b.get('mass') is not None and b.get('charge') and b.get('delta') is not None:
            return b['charge'] * k, b['mass'] * k, b['delta'] * k
    return None


def table_payload(row, peaks, fits_of, chips_of, picked=None, selected=None,
                  calibration_ppm: float = 0.0) -> dict:
    """What the oligomer table (openms-insight ``OligomerTable``) draws for
    one spectrum.

    ``fits_of(i, offset)`` returns (fits, picked index) of a row's mass offset
    (see ``adducts.explain``), ``chips_of(i, table_row)`` its structure chips
    (``[{'id', 'label', 'kind', 'title'}]``, kind 'complex', 'pdb', 'alphafold'
    or 'none'), ``selected`` the (row, chip id) shown in the structure view.
    ``calibration_ppm`` corrects the measured m/z (the window and its peak) by
    that many ppm; the offsets of every row follow on the same scale."""
    scale = 1 - (calibration_ppm or 0.0) * 1e-6
    low, high = row.get('IsolationLow'), row.get('IsolationHigh')
    center = (low + high) / 2 if low is not None and high is not None else None
    if low is not None and high is not None:
        low, high = low * scale, high * scale
    peak = window_peak(peaks, row.get('IsolationLow'), row.get('IsolationHigh'))
    colors = protein_colors(row)
    table_rows = row.get('Rows') or []
    rows = []
    for i, r in enumerate(table_rows):
        z = r.get('charge')
        placed = window_placement(table_rows, i)
        wz, wmass, delta = placed if placed else (None, None, None)
        if delta is not None and center is not None:
            # the offset against the calibrated window centre
            delta = round(delta - center * (1 - scale) * wz, 2)
        mz = (wmass + wz * PROTON) / wz if placed else None
        fits, pick = fits_of(i, delta) if delta is not None else (None, None)
        shown = fits[pick] if fits and pick is not None and pick >= 0 else None
        in_window = None if mz is None or low is None else bool(low <= mz <= high)
        rows.append({
            'group': GROUPS.get(r.get('kind'), r.get('kind')),
            'copies': [[short_name(name), n, colors.get(name, PROTEIN_COLORS[0])]
                       for name, n in r.get('copies') or []],
            'charge': z, 'window_charge': wz, 'delta': delta,
            'chance': r.get('chance'), 'inside': r.get('inside', True), 'in_window': in_window,
            # where the bare complex sits in the window, and with the picked adducts
            'mz': None if mz is None else round(mz, 3),
            'shifted': None if shown is None or mz is None else round(mz + shown['mass'] / wz, 3),
            'fits': fits, 'pick': pick,
            'spectrum': charge_states(peaks, r.get('mass'), z, r.get('k') or 1),
            'chips': chips_of(i, r),
        })
    return {
        'headline': result_text(row),
        'headline_color': RESULT_COLORS.get(row.get('BasedOn')),
        'caption': caption_text(row),
        'window': {'low': low, 'high': high, 'peak': None if peak is None else peak * scale},
        'has_ms1': bool(peaks),
        'rows': rows, 'selected': list(selected) if selected else None,
    }
