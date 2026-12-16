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
    text = str(row.get('Result') or '')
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
