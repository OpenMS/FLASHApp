"""Drawing of the oligomeric state (``stoichiometry``): a bar per number of
subunits in the ion with how far that complex is from the isolated ion, the
isolation window at its charge as a tick, the fitting numbers in blue; and the
columns of the table of every identified spectrum."""

from __future__ import annotations

import plotly.graph_objects as go

from src.common.plot_style import MATCHED, MATCHED_HIDDEN, PEAK
from src.render import stoichiometry
from src.viz.columns import fixed

FLOOR = 0.1  # Da, the bottom of the log axis


def _signed(delta: float) -> str:
    text = f'{abs(delta):,.1f}' if abs(delta) < 100 else f'{abs(delta):,.0f}'
    return ('+' if delta >= 0 else '−') + text


def figure(found, subunit_mass: float, precursor_mz: float, half_width: float,
           charge: int = 0, dark: bool = False) -> go.Figure:
    pick = stoichiometry.best(found, charge)
    fits = {c.subunits for c in stoichiometry.fitting(found)}
    colors = []
    for c in found:
        if pick is not None and c.subunits == pick.subunits:
            colors.append(MATCHED)
        elif c.subunits in fits:
            colors.append(MATCHED if pick is None else MATCHED_HIDDEN)
        else:
            colors.append(PEAK)
    x = [str(c.subunits) for c in found]
    tick = '#e8e6e3' if dark else '#262730'
    hover = [
        f'<b>{c.subunits} subunits ({stoichiometry.name(c.subunits).lower()})</b><br>'
        f'Charge {c.charge} (typical native charge '
        f'{stoichiometry.native_charge(c.subunits * subunit_mass):.0f})<br>'
        f'Complex {c.subunits * subunit_mass:,.1f} Da, Δ {_signed(c.delta)} Da<br>'
        f'Isolation window ±{c.window:,.1f} Da'
        + ('<br><b>fits the isolated ion</b>' if c.fits else '')
        for c in found
    ]
    fig = go.Figure()
    fig.add_bar(
        x=x, y=[max(abs(c.delta), FLOOR) for c in found], marker_color=colors,
        text=[_signed(c.delta) for c in found], textposition='outside', cliponaxis=False,
        hovertext=hover, hoverinfo='text', name='|Δ mass|', width=0.62,
    )
    if half_width > 0:
        fig.add_scatter(
            x=x, y=[c.window for c in found], mode='markers', name='Isolation window',
            marker=dict(symbol='line-ew', size=34, line=dict(width=3, color=tick)),
            hovertemplate='Isolation window ±%{y:,.1f} Da<extra></extra>',
        )
    deltas = [max(abs(c.delta), FLOOR) for c in found] + [c.window for c in found if c.window > 0]
    top = max(deltas) * 6
    fig.update_layout(
        height=380, bargap=0.25, showlegend=False, margin=dict(l=60, r=20, t=50, b=70),
        title=dict(
            text=f'One ion at {precursor_mz:,.1f} m/z (±{half_width:g}), '
                 f'subunit {subunit_mass:,.1f} Da',
            x=0, font=dict(size=14),
        ),
        xaxis=dict(
            title='Subunits in the ion', type='category',
            tickvals=x, ticktext=[f'<b>{c.subunits}</b><br>z {c.charge}' for c in found],
        ),
        yaxis=dict(title='|Mass difference| (Da)', type='log', range=[-1, _log10(top)],
                   dtick=1, exponentformat='none', separatethousands=True),
    )
    return fig


def _log10(value: float) -> float:
    import math

    return math.log10(max(value, FLOOR))


COLUMNS = [
    {"title": "Scan", "field": "Scan", "sorter": "number", "hozAlign": "right", "width": 70},
    {"title": "Protein", "field": "accession", "widthGrow": 2, "tooltip": True},
    {"title": "Subunit (Da)", "field": "subunit_mass", "sorter": "number", "hozAlign": "right", **fixed(1)},
    {"title": "Ion (m/z)", "field": "precursor_mz", "sorter": "number", "hozAlign": "right", **fixed(1)},
    {"title": "Subunits found", "field": "found", "widthGrow": 1,
     "headerTooltip": "Numbers of subunits whose complex fits the isolation window. "
                      "Several numbers fit the same ion when the charge is not known."},
    {"title": "Charge", "field": "charge", "sorter": "number", "hozAlign": "right", "width": 80},
    {"title": "Δ (Da)", "field": "delta", "sorter": "number", "hozAlign": "right", **fixed(1),
     "headerTooltip": "Measured complex minus the subunits' mass, for the closest fitting number."},
    {"title": "Window (±Da)", "field": "window", "sorter": "number", "hozAlign": "right", **fixed(1)},
]


def table_settings(prsm: str = 'protein') -> dict:
    return dict(
        column_definitions=COLUMNS, index_field='index', interactivity={prsm: 'index'},
        title='Oligomers found', initial_sort=[{"column": "Scan", "dir": "asc"}],
        layout='fitColumns', default_row=0,
    )


def table_height(rows: int, most: int = 376) -> int:
    return min(most, 124 + 34 * max(rows, 1))
