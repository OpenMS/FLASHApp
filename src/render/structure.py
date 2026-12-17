"""3D structures for the FLASHTnT Structure View.

A structure is looked up by the protein's UniProt accession. Files live in one
folder per workspace (``<workspace>/structures/``), so every dataset of the
workspace shares them and a structure that was downloaded once stays available
offline. A file there is a model fetched from the AlphaFold Protein Structure
Database, an experimental structure from the Protein Data Bank (the chain PDBe
maps to the accession) or a PDB/mmCIF file the user uploaded. When there are
several, the view offers them as sources; the one the user picks is
remembered per protein. Without a pick an upload wins, then the AlphaFold
model, then the best PDB entry.

Streamlit-free, so it can be tested and reused outside the viewer.
"""
from __future__ import annotations

import json
import re
import threading
import time
from pathlib import Path
from urllib.parse import urlsplit

import requests

ALPHAFOLD_API = 'https://alphafold.ebi.ac.uk/api/prediction/{accession}'
ALPHAFOLD_ENTRY = 'https://alphafold.ebi.ac.uk/entry/{accession}'
ALPHAFOLD_HOST = 'alphafold.ebi.ac.uk'
# PDB entries mapped to a UniProt accession, best first (PDBe SIFTS)
PDBE_BEST = 'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{accession}'
# An entry as mmCIF, its first model: the biological assembly (every chain of the
# complex, symmetry copies included), else the deposited entry, else one chain
PDBE_ASSEMBLY = ('https://www.ebi.ac.uk/pdbe/model-server/v1/{pdb}/assembly'
                 '?name=1&model_nums=1&encoding=cif')
PDBE_FULL = 'https://www.ebi.ac.uk/pdbe/model-server/v1/{pdb}/full?model_nums=1&encoding=cif'
PDBE_CHAIN = ('https://www.ebi.ac.uk/pdbe/model-server/v1/{pdb}/atoms'
              '?auth_asym_id={chain}&model_nums=1&encoding=cif')
PDBE_ENTRY = 'https://www.ebi.ac.uk/pdbe/entry/pdb/{pdb}'
# The assemblies of an entry with their entities and copies, and which UniProt
# accession each entity is (for the complex an oligomeric state names)
PDBE_ASSEMBLIES = 'https://www.ebi.ac.uk/pdbe/api/pdb/entry/assembly/{pdb}'
PDBE_UNIPROT = 'https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb}'
PDBE_ASSEMBLY_N = ('https://www.ebi.ac.uk/pdbe/model-server/v1/{pdb}/assembly'
                   '?name={assembly}&model_nums=1&encoding=cif')
# At most this many entries holding every protein of a complex are looked into
MAX_COMPLEX_ENTRIES = 12
# Entities that count in a complex's composition: chains of amino acids
# (water, ligands, sugars and nucleic acids do not)
def _is_protein(entity):
    return 'polypeptide' in str(entity.get('molecule_type') or '').lower()
# One colour per protein of a complex, in the order of its composition
CHAIN_COLORS = ('#3157e9', '#ff7501', '#2a9d8f', '#c2188b', '#8e6c00', '#6a4c93')
PDBE_HOST = 'www.ebi.ac.uk'
HOSTS = {ALPHAFOLD_HOST, PDBE_HOST}
# At most this many PDB entries are offered for one protein
MAX_PDB_ENTRIES = 30
# The list of PDB entries is looked up again after this many seconds
PDB_LIST_MAX_AGE = 30 * 24 * 3600
USER_AGENT = 'FLASHApp-StructureView/1.0'
TIMEOUT = 15
MAX_BYTES = 50 * 1024 * 1024
# A failed download is retried after this many seconds, not on every rerun
RETRY_AFTER = 600

FORMATS = {'.pdb': 'pdb', '.ent': 'pdb', '.cif': 'cif', '.mmcif': 'cif'}

# https://www.uniprot.org/help/accession_numbers
_UNIPROT = re.compile(
    r'^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$'
)

_failures: dict[str, tuple[float, str]] = {}

# What the download running in this thread is doing: a dict with ``message``,
# ``done`` and ``total`` (bytes), set by a structure job (get_structure_async)
_progress = threading.local()


def _report(message=None, done=None, total=None):
    """Tell the structure job running in this thread what it is doing."""
    sink = getattr(_progress, 'sink', None)
    if sink is None:
        return
    if message is not None:
        sink.update(message=message, done=0, total=None)
    if total is not None:
        sink['total'] = total
    if done is not None:
        sink['done'] = done


def uniprot_accession(accession) -> str | None:
    """UniProt accession of a FASTA identifier (``sp|P60844|AQPZ_ECOLI``,
    ``P60844``, ``P60844-2``), without isoform suffix; None if there is none."""
    if not isinstance(accession, str):
        return None
    accession = accession.strip()
    if accession.startswith('DECOY_'):
        return None
    parts = accession.split('|')
    candidates = [parts[1]] if len(parts) >= 3 and parts[0] in ('sp', 'tr') else parts
    for candidate in candidates:
        candidate = candidate.strip().split()[0] if candidate.strip() else ''
        if _UNIPROT.match(candidate):
            return candidate.split('-')[0]
    return None


def structure_key(accession) -> str | None:
    """File name stem a structure for this protein is stored under: the UniProt
    accession when there is one, else the identifier made file-name safe."""
    uniprot = uniprot_accession(accession)
    if uniprot is not None:
        return uniprot
    if not isinstance(accession, str) or not accession.strip():
        return None
    key = re.sub(r'[^A-Za-z0-9_.-]+', '_', accession.strip()).strip('._')
    return key[:100] or None


def structure_format(file_name: str, data: bytes) -> str | None:
    """'pdb' or 'cif' from the file name, else from the content; None if it is neither."""
    fmt = FORMATS.get(Path(file_name).suffix.lower())
    head = data[:4096].decode('utf-8', errors='replace')
    looks_cif = head.lstrip().startswith('data_') or '_atom_site.' in data[:200000].decode('utf-8', errors='replace')
    looks_pdb = re.search(r'^(ATOM  |HETATM|HEADER|MODEL |CRYST1|REMARK)', head, re.MULTILINE) is not None
    if fmt == 'cif' and looks_cif:
        return 'cif'
    if fmt == 'pdb' and looks_pdb:
        return 'pdb'
    if fmt is None:
        return 'cif' if looks_cif else ('pdb' if looks_pdb else None)
    return None


class StructureStore:
    """Structure files of one workspace, one per protein key."""

    def __init__(self, root):
        self.root = Path(root)

    def _meta_path(self, key):
        return Path(self.root, f'{key}.json')

    def find(self, key):
        """(path, metadata) of the stored structure, or None."""
        meta_path = self._meta_path(key)
        if not meta_path.exists():
            return None
        try:
            meta = json.loads(meta_path.read_text())
        except (OSError, ValueError):
            return None
        path = Path(self.root, meta.get('file', ''))
        if not meta.get('file') or not path.is_file():
            return None
        return path, meta

    def save(self, key, data: bytes, fmt: str, source: str, name: str, url: str | None = None):
        self.root.mkdir(parents=True, exist_ok=True)
        self.remove(key)
        file_name = f'{key}.{fmt}'
        Path(self.root, file_name).write_bytes(data)
        meta = {'file': file_name, 'format': fmt, 'source': source, 'name': name, 'url': url}
        self._meta_path(key).write_text(json.dumps(meta))
        return Path(self.root, file_name)

    def remove(self, key):
        found = self.find(key)
        if found is not None:
            found[0].unlink(missing_ok=True)
        self._meta_path(key).unlink(missing_ok=True)

    def choice(self, key):
        """Source the user picked for this protein ('upload', 'alphafold',
        'pdb:<id>:<chain>'), or None."""
        try:
            return Path(self.root, 'choices', f'{key}.txt').read_text().strip() or None
        except OSError:
            return None

    def set_choice(self, key, source):
        path = Path(self.root, 'choices', f'{key}.txt')
        if source is None:
            path.unlink(missing_ok=True)
            return
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(source)

    def pdb_entries(self, key):
        """(time looked up, entries) of the PDB entries stored for this protein, or None."""
        try:
            stored = json.loads(Path(self.root, 'pdb-entries', f'{key}.json').read_text())
            return float(stored['fetched']), list(stored['entries'])
        except (OSError, ValueError, KeyError, TypeError):
            return None

    def save_pdb_entries(self, key, entries, now):
        path = Path(self.root, 'pdb-entries', f'{key}.json')
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({'fetched': now, 'entries': entries}))

    def list(self):
        """{key: metadata} of every stored structure."""
        out = {}
        if not self.root.is_dir():
            return out
        for meta_path in sorted(self.root.glob('*.json')):
            found = self.find(meta_path.stem)
            if found is not None:
                out[meta_path.stem] = found[1]
        return out


def _get(session, url, max_bytes=MAX_BYTES):
    parts = urlsplit(url)
    # Only follow links into AlphaFold DB and PDBe themselves
    if parts.scheme != 'https' or parts.hostname not in HOSTS:
        raise ValueError(f'unexpected download location {url}')
    response = session.get(url, timeout=TIMEOUT, stream=True, allow_redirects=False,
                           headers={'User-Agent': USER_AGENT})
    response.raise_for_status()
    try:
        total = int((getattr(response, 'headers', None) or {}).get('Content-Length') or 0)
    except (TypeError, ValueError):
        total = 0
    _report(done=0, total=total)
    data = bytearray()
    for chunk in response.iter_content(65536):
        data.extend(chunk)
        _report(done=len(data))
        if len(data) > max_bytes:
            raise ValueError('structure file too large')
    return bytes(data)


def fetch_alphafold(accession: str, session=None):
    """(data, format, model name, entry url) of the AlphaFold DB model."""
    session = session or requests.Session()
    _report(f'Looking up the AlphaFold DB model of {accession}')
    entries = json.loads(_get(session, ALPHAFOLD_API.format(accession=accession), 1024 * 1024))
    if not entries:
        raise LookupError('no AlphaFold DB model')
    entry = entries[0]
    url = entry.get('pdbUrl') or entry.get('cifUrl')
    if not url:
        raise LookupError('no AlphaFold DB model file')
    _report(f'Downloading the AlphaFold DB model of {accession}')
    data = _get(session, url)
    fmt = structure_format(url, data)
    if fmt is None:
        raise ValueError('AlphaFold DB returned no structure file')
    name = entry.get('entryId') or Path(urlsplit(url).path).stem
    return data, fmt, name, ALPHAFOLD_ENTRY.format(accession=accession)


def fetch_pdb_entries(accession: str, session=None):
    """PDB entries mapped to the UniProt accession, best first: one per entry
    (its best chain) as ``{pdb_id, chain, method, resolution, start, end,
    coverage}``. Empty when the PDB has none."""
    session = session or requests.Session()
    _report(f'Looking up PDB entries of {accession}')
    try:
        body = json.loads(_get(session, PDBE_BEST.format(accession=accession), 4 * 1024 * 1024))
    except requests.HTTPError as error:
        # PDBe answers 404 for an accession without entries
        if error.response is not None and error.response.status_code == 404:
            return []
        raise
    entries, seen = [], set()
    for hit in (body or {}).get(accession, []) if isinstance(body, dict) else []:
        pdb_id = str(hit.get('pdb_id') or '').lower()
        chain = str(hit.get('chain_id') or '')
        if not re.fullmatch(r'[0-9][a-z0-9]{3}', pdb_id) or not re.fullmatch(r'[A-Za-z0-9]{1,4}', chain):
            continue
        if pdb_id in seen:
            continue
        seen.add(pdb_id)
        entries.append({
            'pdb_id': pdb_id, 'chain': chain,
            'method': hit.get('experimental_method'), 'resolution': hit.get('resolution'),
            'start': hit.get('unp_start'), 'end': hit.get('unp_end'), 'coverage': hit.get('coverage'),
        })
        if len(entries) >= MAX_PDB_ENTRIES:
            break
    return entries


def complex_key(copies) -> str:
    """Store key of the complex with ``copies`` ({accession: copies})."""
    return 'complex-' + '_'.join(f'{acc}x{n}' for acc, n in sorted(copies.items()))


def _json(session, url):
    try:
        return json.loads(_get(session, url, 4 * 1024 * 1024))
    except requests.HTTPError as error:
        if error.response is not None and error.response.status_code == 404:
            return {}
        raise


def _matching_assembly(pdb_id, copies, session):
    """(assembly id, {accession: [chains]}) of the first assembly of the entry
    holding exactly ``copies`` of each protein and no other protein, or None."""
    mapping = (_json(session, PDBE_UNIPROT.format(pdb=pdb_id)).get(pdb_id) or {}).get('UniProt') or {}
    entity_of, chains = {}, {}
    for accession, hit in mapping.items():
        for segment in hit.get('mappings') or []:
            entity_of[segment.get('entity_id')] = accession
            if accession in copies and segment.get('chain_id'):
                chains.setdefault(accession, [])
                if segment['chain_id'] not in chains[accession]:
                    chains[accession].append(segment['chain_id'])
    for assembly in _json(session, PDBE_ASSEMBLIES.format(pdb=pdb_id)).get(pdb_id) or []:
        found = {}
        for entity in assembly.get('entities') or []:
            if not _is_protein(entity):
                continue
            accession = entity_of.get(entity.get('entity_id'))
            found[accession] = found.get(accession, 0) + int(entity.get('number_of_copies') or 0)
        if found == copies:
            return str(assembly.get('assembly_id')), chains
    return None


def fetch_complex_entries(copies, session=None):
    """PDB assemblies holding exactly ``copies`` ({UniProt accession: copies})
    and no other protein, best entry first, as ``{pdb_id, assembly, chains}``
    (``chains``: {accession: its chains in the entry}). Looked up in PDBe:
    the entries every protein is in, then their assemblies."""
    session = session or requests.Session()
    order, common = None, None
    for accession in copies:
        ids = [entry['pdb_id'] for entry in fetch_pdb_entries(accession, session)]
        order = ids if order is None else order
        common = set(ids) if common is None else common & set(ids)
    found = []
    for pdb_id in [p for p in order or [] if p in (common or set())][:MAX_COMPLEX_ENTRIES]:
        _report(f'Looking up the assemblies of PDB {pdb_id.upper()}')
        match = _matching_assembly(pdb_id, copies, session)
        if match is not None:
            found.append({'pdb_id': pdb_id, 'assembly': match[0], 'chains': match[1]})
    return found


def fetch_complex_structure(entry, session=None):
    """mmCIF bytes of a complex's assembly (its first model)."""
    session = session or requests.Session()
    _report(f"Downloading PDB {entry['pdb_id'].upper()}, assembly {entry['assembly']}")
    data = _get(session, PDBE_ASSEMBLY_N.format(pdb=entry['pdb_id'], assembly=entry['assembly']))
    if structure_format('entry.cif', data) != 'cif' or b'ATOM' not in data:
        raise LookupError('no atoms in this assembly')
    return data


def _composition_text(copies, names):
    return ', '.join(f'{n} × {names.get(acc, acc)}' for acc, n in copies.items())


def chain_colors(copies, entry):
    """{chain: colour} of a complex: one colour per protein, or, for copies of
    one protein, one colour per chain."""
    chains = entry.get('chains') or {}
    if len(copies) == 1:
        own = chains.get(next(iter(copies)), [])
        return {chain: CHAIN_COLORS[i % len(CHAIN_COLORS)] for i, chain in enumerate(own)}
    colors = {}
    for i, accession in enumerate(copies):
        for chain in chains.get(accession, []):
            colors[chain] = CHAIN_COLORS[i % len(CHAIN_COLORS)]
    return colors


def _cif_chains(data):
    """auth_asym_id of the ATOM records of an mmCIF file (a set, empty if unreadable)."""
    columns, chains = [], set()
    for line in data.decode(errors='replace').splitlines():
        if line.startswith('_atom_site.'):
            columns.append(line.strip()[len('_atom_site.'):])
        elif line.startswith('ATOM') and 'auth_asym_id' in columns:
            fields = line.split()
            if len(fields) == len(columns):
                chains.add(fields[columns.index('auth_asym_id')])
    return chains


def _holds_chain(data, chain):
    chains = _cif_chains(data)
    # A file whose columns cannot be read is trusted; an assembly names copies 'A_2'
    return not chains or chain in chains


# What each download holds, for the label of the structure shown
PDB_FILES = (
    (PDBE_ASSEMBLY, 'biological assembly'),
    (PDBE_FULL, 'whole entry'),
    (PDBE_CHAIN, None),
)


def fetch_pdb_structure(pdb_id: str, chain: str, session=None):
    """(mmCIF bytes, what it holds) of a PDB entry with every chain, its first model.

    The biological assembly is tried first, then the deposited entry, then the one
    chain alone (an entry too large to show whole). A file without the protein's
    chain is passed over."""
    session = session or requests.Session()
    error = None
    for url, what in PDB_FILES:
        _report(f'Downloading PDB {pdb_id.upper()}' + (f' ({what})' if what else f', chain {chain}'))
        try:
            data = _get(session, url.format(pdb=pdb_id, chain=chain))
        except (requests.ConnectionError, requests.Timeout):
            raise
        except (requests.RequestException, ValueError) as caught:
            error = caught
            continue
        if structure_format('entry.cif', data) != 'cif' or b'ATOM' not in data:
            error = LookupError('no atoms in this entry')
            continue
        if what is not None and not _holds_chain(data, chain):
            error = LookupError(f'chain {chain} is not in the {what}')
            continue
        return data, what
    raise error


def pdb_source(entry):
    return f"pdb:{entry['pdb_id']}:{entry['chain']}"


def pdb_key(key, entry):
    """Store key of a downloaded PDB entry (with all its chains)."""
    return f"{key}.pdb-{entry['pdb_id']}-{entry['chain']}-all"


def _pdb_label(entry):
    return f"PDB {entry['pdb_id'].upper()}"


def _pdb_name(entry, what):
    """Name of a downloaded entry: what was downloaded; the chain only when it
    is shown alone (in an assembly or entry every copy of the protein is
    coloured, so no single chain is named)."""
    if what:
        return f"{_pdb_label(entry)}, {what}"
    return f"{_pdb_label(entry)}, chain {entry['chain']} alone"


def _shown_name(name):
    """Name of an entry stored before the chain was left out of it."""
    return re.sub(r'^(PDB \w+), chain \w+, in its ', r'\1, ', name or '')


def _pdb_subtitle(entry):
    parts = []
    if entry.get('method'):
        parts.append(str(entry['method']).capitalize())
    if isinstance(entry.get('resolution'), (int, float)):
        parts.append(f"{entry['resolution']:.2g} Å" if entry['resolution'] < 10 else f"{entry['resolution']:.0f} Å")
    if entry.get('start') is not None and entry.get('end') is not None:
        span = f"residues {entry['start']}–{entry['end']}"
        if isinstance(entry.get('coverage'), (int, float)):
            span += f" ({entry['coverage'] * 100:.0f}% of the protein)"
        parts.append(span)
    return ' · '.join(parts)


def _known_pdb_entries(store, key, lookup, session, now):
    """PDB entries of the protein: stored, or looked up when allowed and the
    stored list is old. A failed lookup is retried after RETRY_AFTER."""
    stored = store.pdb_entries(key)
    if not lookup or (stored is not None and now - stored[0] < PDB_LIST_MAX_AGE):
        return stored[1] if stored is not None else []
    failed = _failures.get(f'pdb-list:{key}')
    if failed is not None and now - failed[0] <= RETRY_AFTER:
        return stored[1] if stored is not None else []
    try:
        entries = fetch_pdb_entries(key, session)
    except (requests.RequestException, LookupError, ValueError, OSError) as error:
        _failures[f'pdb-list:{key}'] = (now, _describe(error))
        return stored[1] if stored is not None else []
    _failures.pop(f'pdb-list:{key}', None)
    store.save_pdb_entries(key, entries, now)
    return entries


def _known_complex_entries(store, ckey, copies, lookup, session, now):
    """PDB assemblies holding the complex ``copies``: stored, or looked up
    when allowed and the stored list is old (as ``_known_pdb_entries``)."""
    stored = store.pdb_entries(ckey)
    if not lookup or (stored is not None and now - stored[0] < PDB_LIST_MAX_AGE):
        return stored[1] if stored is not None else []
    failed = _failures.get(f'pdb-list:{ckey}')
    if failed is not None and now - failed[0] <= RETRY_AFTER:
        return stored[1] if stored is not None else []
    try:
        entries = fetch_complex_entries(copies, session)
    except (requests.RequestException, LookupError, ValueError, OSError) as error:
        _failures[f'pdb-list:{ckey}'] = (now, _describe(error))
        return stored[1] if stored is not None else []
    _failures.pop(f'pdb-list:{ckey}', None)
    store.save_pdb_entries(ckey, entries, now)
    return entries


def _download(key, now, fetch):
    """Run ``fetch`` unless it failed less than RETRY_AFTER ago; the error, or None."""
    failed = _failures.get(key)
    if failed is not None and now - failed[0] <= RETRY_AFTER:
        return failed[1]
    try:
        fetch()
    except (requests.RequestException, LookupError, ValueError, OSError) as error:
        _failures[key] = (now, _describe(error))
        return _failures[key][1]
    _failures.pop(key, None)
    return None


def get_structure(store: StructureStore, accession, download=True, session=None, now=None,
                  complex_copies=None, names=None):
    """Structure for the Structure View, as sent to the frontend.

    ``status`` is 'ok' (with ``format``, ``data``, ``source``, ``name``,
    ``label``, ``url``), 'missing' (nothing stored and nothing to download) or
    'unavailable' (the download failed; ``message`` says why). ``sources``
    lists the structures the user can switch between (``{id, label,
    subtitle}``) and ``source_id`` the one shown.

    ``complex_copies`` ({UniProt accession: copies}, the oligomeric state of
    the spectrum shown) adds the PDB assemblies holding exactly that complex,
    first, with ``chain_colors`` ({chain: colour}, one colour per protein).
    ``names`` gives the proteins' names for their labels."""
    key = structure_key(accession)
    result = {'accession': str(accession)}
    if key is None:
        return {**result, 'status': 'missing',
                'message': 'This protein has no accession to look up a structure for.'}
    now = time.time() if now is None else now
    uniprot = uniprot_accession(accession) is not None
    online = download and uniprot

    upload = store.find(upload_key(key))
    alphafold = store.find(key)
    pdb_entries = _known_pdb_entries(store, key, online, session, now) if uniprot else []

    sources = []
    if upload is not None:
        sources.append({'id': 'upload', 'label': f"Uploaded structure {upload[1].get('name') or ''}".strip(),
                        'subtitle': 'Your file'})
    if alphafold is not None or online:
        sources.append({'id': 'alphafold', 'label': 'AlphaFold DB model', 'subtitle': 'Predicted structure'})
    complexes = {}
    if uniprot and complex_copies and sum(complex_copies.values()) >= 1 \
            and uniprot_accession(accession) in complex_copies:
        ckey = complex_key(complex_copies)
        known = _known_complex_entries(store, ckey, complex_copies, online, session, now)
        complexes = {f"complex:{e['pdb_id']}:{e['assembly']}": e for e in known}
        shown = []
        for source, entry in complexes.items():
            if online or store.find(f"{ckey}.{entry['pdb_id']}-{entry['assembly']}") is not None:
                shown.append({
                    'id': source, 'label': f"PDB {entry['pdb_id'].upper()} "
                                           + ('complex' if sum(complex_copies.values()) > 1 else 'one copy'),
                    'subtitle': f"Assembly {entry['assembly']}: "
                                f"{_composition_text(complex_copies, names or {})}",
                })
        # The complex the spectrum holds is shown first
        sources = shown + sources
    entries = {pdb_source(entry): entry for entry in pdb_entries}
    for source, entry in entries.items():
        if online or store.find(pdb_key(key, entry)) is not None:
            sources.append({'id': source, 'label': _pdb_label(entry), 'subtitle': _pdb_subtitle(entry)})
    ids = [source['id'] for source in sources]
    result['sources'] = sources

    def show(source, found):
        path, meta = found
        label = next((s['label'] for s in sources if s['id'] == source), meta.get('name'))
        if source.startswith('pdb:') and meta.get('name'):
            label = _shown_name(meta['name'])
        if source == 'alphafold':
            label = f"AlphaFold DB model {meta.get('name') or key}"
        return {
            **result, 'status': 'ok', 'source_id': source, 'format': meta.get('format', 'pdb'),
            'data': path.read_text(errors='replace'), 'source': meta.get('source', 'upload'),
            'name': meta.get('name'), 'url': meta.get('url'), 'label': label,
            **({'chain_colors': chain_colors(complex_copies, complexes[source])}
               if source in complexes else {}),
        }

    def resolve(source):
        """(found, error) of one source, downloading it when allowed."""
        if source == 'upload':
            return upload, None
        if source in complexes:
            entry = complexes[source]
            ckey = f"{complex_key(complex_copies)}.{entry['pdb_id']}-{entry['assembly']}"
            found = store.find(ckey)
            if found is not None or not online:
                return found, None

            def fetch_assembly():
                data = fetch_complex_structure(entry, session)
                store.save(ckey, data, 'cif', 'pdb',
                           f"PDB {entry['pdb_id'].upper()}, assembly {entry['assembly']}",
                           PDBE_ENTRY.format(pdb=entry['pdb_id']))
            error = _download(f'{ckey}:{source}', now, fetch_assembly)
            return store.find(ckey), error and f"PDB {entry['pdb_id'].upper()} complex: {error}"
        if source == 'alphafold':
            if alphafold is not None or not online:
                return alphafold, None

            def fetch_model():
                data, fmt, name, url = fetch_alphafold(key, session)
                store.save(key, data, fmt, 'alphafold', name, url)
            error = _download(key, now, fetch_model)
            return store.find(key), error and f'AlphaFold DB: {error}'
        entry = entries[source]
        found = store.find(pdb_key(key, entry))
        if found is not None or not online:
            return found, None

        def fetch_entry():
            data, what = fetch_pdb_structure(entry['pdb_id'], entry['chain'], session)
            name = _pdb_name(entry, what)
            store.save(pdb_key(key, entry), data, 'cif', 'pdb', name,
                       PDBE_ENTRY.format(pdb=entry['pdb_id']))
        error = _download(f'{key}:{source}', now, fetch_entry)
        return store.find(pdb_key(key, entry)), error and f'{_pdb_label(entry)}: {error}'

    choice = store.choice(key)
    errors = []
    for source in [choice] if choice in ids else ids:
        found, error = resolve(source)
        if found is not None:
            return show(source, found)
        if error:
            errors.append(error)
    if choice in ids:
        result['source_id'] = choice
    if errors:
        return {**result, 'status': 'unavailable', 'message': (
            f"No structure for {key} could be downloaded ({'; '.join(errors)}). "
            'Pick another structure or upload a PDB or mmCIF file for it here.'
        )}
    hint = '' if uniprot or not download else (
        ' Its identifier is not a UniProt accession, so none can be downloaded.')
    return {**result, 'status': 'missing', 'message': (
        f'No structure stored for {key}.{hint} Upload a PDB or mmCIF file for it here.'
    )}


# Structure jobs running in the background, by (store, accession, picked
# structure, complex): see get_structure_async
_jobs: dict[tuple, dict] = {}
_jobs_lock = threading.Lock()


def _run_job(job, store, accession, kwargs):
    _progress.sink = job['progress']
    try:
        job['result'] = get_structure(store, accession, **kwargs)
    except Exception as error:  # pylint: disable=broad-exception-caught
        # Shown in the Structure View, never left to stop the thread silently
        job['result'] = {'accession': str(accession), 'status': 'unavailable',
                         'message': f'The structure could not be loaded: {_describe(error)}'}
    finally:
        _progress.sink = None


def loading_progress(progress):
    """Share (0 to 1) of the running download, or None when its size is unknown."""
    total, done = progress.get('total') or 0, progress.get('done') or 0
    if total <= 0:
        return None
    # A compressed transfer may deliver more bytes than it announced
    return min(done / total, 0.99)


def get_structure_async(store: StructureStore, accession, download=True, wait=0.3, **kwargs):
    """get_structure without holding up the page: what has to be downloaded is
    fetched in a background thread. Returns its result when it is ready within
    ``wait`` seconds, else ``{'status': 'loading', 'message', 'progress'}``
    (``progress`` 0 to 1, None while the size is unknown); calling again with
    the same arguments follows the same download."""
    key = structure_key(accession)
    if not download or key is None or uniprot_accession(accession) is None:
        # Nothing to download: only stored files are read
        return get_structure(store, accession, download=download, **kwargs)
    copies = kwargs.get('complex_copies')
    job_key = (str(store.root), str(accession), store.choice(key),
               complex_key(copies) if copies else None)
    with _jobs_lock:
        job = _jobs.get(job_key)
        if job is None:
            job = {'progress': {'message': 'Looking for structures', 'done': 0, 'total': None},
                   'result': None}
            job['thread'] = threading.Thread(
                target=_run_job, args=(job, store, accession, {'download': download, **kwargs}),
                name=f'structure-{key}', daemon=True,
            )
            _jobs[job_key] = job
            job['thread'].start()
    job['thread'].join(wait)
    if job['thread'].is_alive():
        progress = dict(job['progress'])
        return {'accession': str(accession), 'status': 'loading',
                'message': progress.get('message') or 'Looking for structures',
                'progress': loading_progress(progress)}
    with _jobs_lock:
        if _jobs.get(job_key) is job:
            del _jobs[job_key]
    return job['result']


def upload_key(key):
    """Store key of the structure uploaded for a protein."""
    return f'{key}.upload'


def apply_structure_action(store: StructureStore, action) -> tuple[bool, str | None]:
    """Apply an upload or removal sent by the Structure View.

    ``action`` is ``{'op': 'upload', 'accession', 'name', 'data'}`` (the file's
    text), ``{'op': 'remove', 'accession'}`` or ``{'op': 'source',
    'accession', 'source'}`` (the structure picked to be shown). Returns
    (changed, error)."""
    if not isinstance(action, dict):
        return False, None
    key = structure_key(action.get('accession'))
    if key is None:
        return False, 'This protein has no identifier to store a structure under.'
    if action.get('op') == 'source':
        source = action.get('source')
        if not isinstance(source, str) or not re.fullmatch(
                r'upload|alphafold|pdb:[0-9a-z]{4}:[A-Za-z0-9]{1,4}|complex:[0-9a-z]{4}:[A-Za-z0-9_-]{1,8}', source):
            return False, None
        if store.choice(key) == source:
            return False, None
        store.set_choice(key, source)
        return True, None
    if action.get('op') == 'remove':
        if store.find(upload_key(key)) is None:
            return False, None
        store.remove(upload_key(key))
        if store.choice(key) == 'upload':
            store.set_choice(key, None)
        return True, None
    if action.get('op') != 'upload':
        return False, None
    name = str(action.get('name') or 'structure')
    text = action.get('data')
    data = text.encode() if isinstance(text, str) else b''
    if len(data) > MAX_BYTES:
        return False, f'{name} is larger than {MAX_BYTES // (1024 * 1024)} MB.'
    fmt = structure_format(name, data)
    if fmt is None:
        return False, f'{name} is not a PDB or mmCIF file.'
    store.save(upload_key(key), data, fmt, 'upload', Path(name).name)
    store.set_choice(key, 'upload')
    return True, None


def _describe(error):
    if isinstance(error, requests.HTTPError) and error.response is not None:
        if error.response.status_code == 404:
            return 'not found'
        return f'server answered {error.response.status_code}'
    if isinstance(error, (requests.ConnectionError, requests.Timeout)):
        return 'no connection'
    return str(error) or type(error).__name__


def structure_dir(file_manager):
    """Folder of the workspace's structure files, next to its result cache."""
    return Path(file_manager.workflow_dir, 'structures')


def download_enabled(settings) -> bool:
    """Downloads from AlphaFold DB and the PDB are on unless settings.json
    turns them off."""
    return bool((settings or {}).get('structure_view', {}).get('alphafold_download', True))
