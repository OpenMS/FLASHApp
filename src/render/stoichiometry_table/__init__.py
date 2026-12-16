"""The oligomer table of one spectrum: every composition FLASHAnnotator found
for the isolated ion and the larger complexes the MS1 spectrum holds, each with
where it sits in the isolation window, its charge states in the MS1 spectrum,
its chance and the PDB structures that hold it.

Drawn by ``frontend/index.html`` (plain JavaScript, no build step). Python
hears from it when a PDB id is clicked (shown in the structure view) or
another adduct fit is picked for a row.
"""

from pathlib import Path

import streamlit as st
import streamlit.components.v1 as st_components

_table = st_components.declare_component('flash_oligomer_table', path=str(Path(__file__).parent / 'frontend'))

ACTIONS = ('pdb', 'fit')


def oligomer_table(payload: dict, key: str):
    """Draw the table of ``payload`` (``stoichiometry_view.table_payload``).

    Returns the action of this run, or None: ``{'action': 'pdb', 'row', 'source'}``
    when a structure chip was clicked, ``{'action': 'fit', 'row', 'index'}`` when
    another adduct fit was picked (``index`` -1: none of them)."""
    value = _table(payload=payload, key=key, default=None)
    return new_action(value, key, len(payload.get('rows') or []))


def new_action(value, key: str, rows: int):
    """The action ``value`` carries when it is new and well formed, else None."""
    handled_key = f'{key}_handled'
    if not isinstance(value, dict) or value.get('nonce') == st.session_state.get(handled_key):
        return None
    st.session_state[handled_key] = value.get('nonce')
    action, row = value.get('action'), value.get('row')
    if action not in ACTIONS or not isinstance(row, int) or not 0 <= row < rows:
        return None
    if action == 'pdb':
        source = value.get('source')
        return {'action': 'pdb', 'row': row, 'source': source} if isinstance(source, str) else None
    index = value.get('index')
    return {'action': 'fit', 'row': row, 'index': index} if isinstance(index, int) and index >= -1 else None
