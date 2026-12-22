"""Adducts that may explain the mass difference of an oligomer candidate.

A candidate of the oligomer table (``stoichiometry.table_rows``) is the
isolated ion read as a complex of some copies; its mass difference (``delta``)
is how much heavier the ion is than the bare complex. Bound ligands and
common adducts (sodium, potassium, water, acetic acid, phosphoric acid) make
an ion heavier, so :func:`explain` lists every combination of up to
``max_units`` units whose mass lies within ``tolerance`` Da of the difference,
fewest units first. The chance FLASHAnnotator reports does not depend on any
of them: the user picks the fit they believe, or none.

Ligands come from UniProt (through the EBI Proteins API): the cofactors, the
ChEBI ligands of the binding sites, and ATP and ADP for a protein with the
keyword ATP-binding. Their masses are ChEBI's monoisotopic masses of the
neutral molecule (a charged form is given back its protons).

The settings (units, tolerance, most units) and the picked fits are kept per
workspace in ``<workflow_dir>/stoichiometry/adducts.json``. Streamlit-free.
"""

from __future__ import annotations

import itertools
import json
import threading
from collections import Counter
from pathlib import Path

import requests

PROTON = 1.007276

PROTEINS_API = 'https://www.ebi.ac.uk/proteins/api/proteins/{accession}'
CHEBI_API = 'https://www.ebi.ac.uk/chebi/backend/api/public/compound/{id}/'
TIMEOUT = 15

# Adducts native MS commonly shows, monoisotopic mass added to the complex
# (a cation replaces a proton, so Na+ adds 22.990 - 1.008).
COMMON = [
    {'name': 'Na⁺', 'mass': 21.982},
    {'name': 'K⁺', 'mass': 37.956},
    {'name': 'H₂O', 'mass': 18.011},
    {'name': 'AcOH', 'mass': 60.021},
    {'name': 'H₃PO₄', 'mass': 97.977},
]

# ChEBI ids of the neutral nucleotides a protein with keyword ATP-binding may hold
ATP_BINDING = {'ATP': '15422', 'ADP': '16761'}

DEFAULTS = {'tolerance': 3.0, 'max_units': 4, 'calibration_ppm': 0.0}
MAX_UNITS = 6  # combinations grow fast; the panel offers 1 to this many


def _accession(accession: str) -> str:
    """``sp|P61889|MDH_ECOLI`` → ``P61889``."""
    text = str(accession or '').strip()
    parts = text.split('|')
    return parts[1] if len(parts) >= 3 else text


def chebi_mass(chebi_id: str, session=requests) -> float | None:
    """Monoisotopic mass of the neutral form of a ChEBI compound, or None."""
    chebi_id = str(chebi_id).upper().removeprefix('CHEBI:')
    if not chebi_id.isdigit():
        return None
    try:
        r = session.get(CHEBI_API.format(id=chebi_id), timeout=TIMEOUT)
        r.raise_for_status()
        data = r.json().get('chemical_data') or {}
        mass = float(data.get('monoisotopic_mass'))
    except (requests.RequestException, ValueError, TypeError, AttributeError):
        return None
    charge = int(data.get('charge') or 0)
    # A deprotonated form (NAD(1-), ATP(4-)) gets its protons back
    return round(mass - charge * PROTON, 3)


def _ligand_names(entry: dict) -> dict:
    """``{name: chebi id}`` of the cofactors and binding-site ligands of an entry."""
    found = {}
    for comment in entry.get('comments') or []:
        if comment.get('type') != 'COFACTOR':
            continue
        for cofactor in comment.get('cofactors') or []:
            ref = cofactor.get('dbReference') or {}
            if str(ref.get('type') or ref.get('name') or '').upper() == 'CHEBI' and ref.get('id'):
                found.setdefault(cofactor.get('name') or ref['id'], ref['id'])
    for feature in entry.get('features') or []:
        if feature.get('type') != 'BINDING':
            continue
        ligand = feature.get('ligand') or {}
        ref = ligand.get('dbReference') or {}
        if str(ref.get('name') or ref.get('type') or '').upper() == 'CHEBI' and ref.get('id'):
            found.setdefault(ligand.get('name') or ref['id'], ref['id'])
    keywords = {k.get('value') for k in entry.get('keywords') or []}
    if 'ATP-binding' in keywords:
        for name, chebi in ATP_BINDING.items():
            found.setdefault(name, chebi)
    return found


def fetch_ligands(accession: str, session=requests, progress=None) -> list[dict]:
    """The ligands UniProt names for a protein, ``[{'name', 'mass', 'chebi'}]``.

    Raises ``requests.RequestException`` when UniProt cannot be reached, so the
    panel can say so; a ligand whose mass ChEBI does not give is left out.
    ``progress``, a dict, is kept up to date with ``done`` and ``total``, the
    ligands whose mass has been looked up and all of them (None until UniProt
    has named them).
    """
    acc = _accession(accession)
    r = session.get(PROTEINS_API.format(accession=acc), timeout=TIMEOUT,
                    headers={'Accept': 'application/json'})
    r.raise_for_status()
    names = _ligand_names(r.json())
    if progress is not None:
        progress.update(done=0, total=len(names))
    ligands = []
    for name, chebi in names.items():
        mass = chebi_mass(chebi, session=session)
        if progress is not None:
            progress['done'] = progress.get('done', 0) + 1
        if mass is not None and mass > 0:
            ligands.append({'name': name, 'mass': mass, 'chebi': str(chebi).upper().removeprefix('CHEBI:')})
    return ligands


# Ligand lookups running in the background, by accession: see fetch_ligands_async
_jobs: dict[str, dict] = {}
_jobs_lock = threading.Lock()


def _run_job(job, accession):
    try:
        job['ligands'] = fetch_ligands(accession, progress=job['progress'])
    except (requests.RequestException, ValueError) as error:
        job['error'] = str(error) or type(error).__name__
    except Exception as error:  # noqa: BLE001  # pylint: disable=broad-exception-caught
        # Reported to the panel, never left to stop the thread silently
        job['error'] = str(error) or type(error).__name__


def fetch_ligands_async(accession: str, wait: float = 0.0) -> dict:
    """fetch_ligands without holding up the page: the lookup runs in a
    background thread. Returns ``{'status': 'done', 'ligands'}``,
    ``{'status': 'failed', 'error'}`` or, while it runs, ``{'status':
    'loading', 'done', 'total'}`` (``total`` None until UniProt has answered);
    calling again for the same accession follows the same lookup, and a
    finished one is handed out once."""
    acc = _accession(accession)
    with _jobs_lock:
        job = _jobs.get(acc)
        if job is None:
            job = {'progress': {'done': 0, 'total': None}, 'ligands': None, 'error': None}
            job['thread'] = threading.Thread(target=_run_job, args=(job, acc),
                                             name=f'ligands-{acc}', daemon=True)
            _jobs[acc] = job
            job['thread'].start()
    job['thread'].join(wait)
    if job['thread'].is_alive():
        progress = dict(job['progress'])
        return {'status': 'loading', 'done': progress.get('done') or 0, 'total': progress.get('total')}
    with _jobs_lock:
        if _jobs.get(acc) is job:
            del _jobs[acc]
    if job['error'] is not None:
        return {'status': 'failed', 'error': job['error']}
    return {'status': 'done', 'ligands': job['ligands'] or []}


def lookups_running(accessions) -> dict:
    """Progress of the ligand lookups still running for ``accessions``:
    ``{accession: {'done', 'total'}}``, empty when all have finished."""
    running = {}
    with _jobs_lock:
        for acc in dict.fromkeys(_accession(a) for a in accessions if a):
            job = _jobs.get(acc)
            if job is not None and job['thread'].is_alive():
                running[acc] = dict(job['progress'])
    return running


def lookup_share(running: dict) -> float | None:
    """Share (0 to 1) of the ligand masses looked up in ``running``, None
    while UniProt has not named the ligands of every protein yet."""
    totals = [p.get('total') for p in running.values()]
    if not totals or any(t is None for t in totals):
        return None
    total = sum(totals)
    return 1.0 if total == 0 else min(sum(p.get('done') or 0 for p in running.values()) / total, 0.99)


def explain(delta, units: list[dict], tolerance: float = 3.0, max_units: int = 4) -> list[dict] | None:
    """Every combination of up to ``max_units`` units within ``tolerance`` of ``delta``.

    ``units`` are ``{'name', 'mass'}``. Returns None when ``delta`` is unknown,
    ``[{'label': 'bare', 'n': 0, 'mass': 0, 'error': delta}]`` when the
    difference is within the tolerance anyway, else the fits sorted by number of
    units, then by error: ``{'label': '2 Na⁺ + K⁺', 'n', 'mass', 'error'}``.
    A lighter ion (negative difference) has no adduct to explain it: ``[]``.
    """
    try:
        delta = float(delta)
    except (TypeError, ValueError):
        return None
    if delta != delta:  # NaN
        return None
    if abs(delta) <= tolerance:
        return [{'label': 'bare', 'n': 0, 'mass': 0.0, 'error': round(delta, 2)}]
    if delta < 0:
        return []
    masses = {}
    for unit in units:
        try:
            masses.setdefault(str(unit['name']), float(unit['mass']))
        except (KeyError, TypeError, ValueError):
            continue
    names = sorted(masses)
    fits = []
    for n in range(1, max(1, min(int(max_units), MAX_UNITS)) + 1):
        if n * min(masses.values(), default=0) > delta + tolerance:
            break
        for combo in itertools.combinations_with_replacement(names, n):
            mass = sum(masses[c] for c in combo)
            if abs(mass - delta) <= tolerance:
                fits.append((n, abs(mass - delta), combo, mass))
    fits.sort(key=lambda f: (f[0], f[1]))
    return [{'label': _label(combo), 'n': n, 'mass': round(mass, 3), 'error': round(delta - mass, 2)}
            for n, _, combo, mass in fits]


def _label(combo) -> str:
    counts = sorted(Counter(combo).items(), key=lambda kv: (-kv[1], kv[0]))
    return ' + '.join(f'{v} {k}' if v > 1 else k for k, v in counts)


# --- settings kept per workspace -------------------------------------------

def settings_path(workflow_dir) -> Path:
    return Path(workflow_dir, 'stoichiometry', 'adducts.json')


def default_settings() -> dict:
    return {**DEFAULTS,
            'common': [{**u, 'on': True} for u in COMMON],
            'custom': [],
            'ligands': {},
            'picks': {}}


def load_settings(workflow_dir) -> dict:
    """The workspace's settings, with defaults for anything missing."""
    settings = default_settings()
    try:
        stored = json.loads(settings_path(workflow_dir).read_text())
    except (OSError, ValueError):
        stored = {}
    if isinstance(stored, dict):
        settings.update({k: v for k, v in stored.items() if k in settings})
    return validate(settings)


def save_settings(workflow_dir, settings: dict):
    path = settings_path(workflow_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(validate(settings), indent=1, ensure_ascii=False))
    tmp.replace(path)


def _unit_list(value, extra=()) -> list[dict]:
    units = []
    for unit in value if isinstance(value, list) else []:
        if not isinstance(unit, dict):
            continue
        try:
            mass = float(unit['mass'])
            name = str(unit['name']).strip()
        except (KeyError, TypeError, ValueError):
            continue
        if name and mass > 0:
            units.append({'name': name, 'mass': round(mass, 3), 'on': bool(unit.get('on', True)),
                          **{k: unit[k] for k in extra if k in unit}})
    return units


def validate(settings: dict) -> dict:
    """Settings with every value of the right type (an imported file too)."""
    out = default_settings()
    try:
        out['tolerance'] = min(50.0, max(0.1, float(settings.get('tolerance', DEFAULTS['tolerance']))))
    except (TypeError, ValueError):
        pass
    try:
        out['max_units'] = min(MAX_UNITS, max(1, int(settings.get('max_units', DEFAULTS['max_units']))))
    except (TypeError, ValueError):
        pass
    try:
        out['calibration_ppm'] = min(100.0, max(-100.0, float(settings.get('calibration_ppm', 0.0))))
    except (TypeError, ValueError):
        pass
    if 'common' in settings:
        out['common'] = _unit_list(settings.get('common'))
    out['custom'] = _unit_list(settings.get('custom'))
    ligands = settings.get('ligands')
    if isinstance(ligands, dict):
        out['ligands'] = {str(k): _unit_list(v, extra=('chebi',)) for k, v in ligands.items()}
    picks = settings.get('picks')
    if isinstance(picks, dict):
        out['picks'] = {str(k): int(v) for k, v in picks.items()
                        if isinstance(v, (int, float)) and not isinstance(v, bool)}
    return out


def units_for(settings: dict, accessions) -> list[dict]:
    """The ticked units that apply to a complex of these proteins."""
    units = [u for u in settings.get('common', []) + settings.get('custom', []) if u.get('on')]
    for acc in accessions:
        units += [u for u in settings.get('ligands', {}).get(_accession(acc), []) if u.get('on')]
    return units


def missing_ligands(settings: dict, accessions) -> list[str]:
    """Accessions whose ligands have not been fetched yet."""
    return [a for a in dict.fromkeys(_accession(a) for a in accessions if a)
            if a not in settings.get('ligands', {})]


def store_ligands(settings: dict, accession: str, ligands: list[dict]) -> dict:
    """Add the fetched ligands of a protein, keeping the ticks of known ones."""
    acc = _accession(accession)
    known = {u['name']: u.get('on', True) for u in settings.get('ligands', {}).get(acc, [])}
    settings.setdefault('ligands', {})[acc] = [
        {**lig, 'on': known.get(lig['name'], True)} for lig in ligands]
    return settings


def pick_key(dataset: str, scan, row: int) -> str:
    return f'{dataset}|{scan}|{row}'


def picked(settings: dict, dataset: str, scan, row: int, fits: list | None):
    """Index of the fit the user picked (default the first), -1 for none of these."""
    if not fits:
        return None
    choice = settings.get('picks', {}).get(pick_key(dataset, scan, row), 0)
    return choice if choice == -1 or 0 <= choice < len(fits) else 0
