"""Oligomeric state of a native complex from the ion picked for MS2
(Streamlit-free).

A native MS2 spectrum is taken from one precursor ion, isolated within a
window around its m/z. Once FLASHTnT identified the protein, its subunit mass
M is known, and every number of subunits n gives a complex of mass n * M. The
charge that puts n * M closest to the isolated m/z is
z = round(n * M / (m/z - proton)), and the complex then sits
delta = (m/z - proton) * z - n * M away from the ion. The isolation window
covers +- (half-width in m/z) * z Da of neutral mass, so only the n whose delta
fits that window can have been isolated: the oligomeric state.

Doubling n and z keeps m/z, so 2 subunits at charge 13 and 4 at charge 26
fit the same ion: the isolated m/z alone cannot tell them apart. The charge
of the ion decides when it is known (the precursor charge FLASHDeconv
determined); otherwise all fitting numbers are reported, each with the charge
a native complex of its mass typically carries, 0.0778 * sqrt(M) (Kaltashov
and Mohimen, Anal. Chem. 2005), as a hint.

``candidates`` lists every n with its charge, delta and window; ``best`` is the
oligomeric state when the ion decides it. ``subunit_mass`` gives the average mass of
an identified proteoform (native complexes are measured by average mass),
``isolation_windows`` reads the precursors of a deconvolved mzML.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

PROTON = 1.007276467
MAX_SUBUNITS = 8
NATIVE_CHARGE_FACTOR = 0.0778


@dataclass(frozen=True)
class Candidate:
    subunits: int
    charge: int
    delta: float  # Da, measured complex minus n * subunit mass
    window: float  # Da, half-width of the isolation window at this charge

    @property
    def fits(self) -> bool:
        return abs(self.delta) <= self.window


def candidates(precursor_mz: float, subunit_mass: float, half_width: float,
               max_subunits: int = MAX_SUBUNITS) -> list[Candidate]:
    """One candidate per number of subunits, 1 to ``max_subunits``; a
    number whose complex cannot carry a positive charge at this m/z is left
    out."""
    if precursor_mz <= PROTON or subunit_mass <= 0:
        return []
    neutral_per_charge = precursor_mz - PROTON
    found = []
    for n in range(1, max_subunits + 1):
        complex_mass = n * subunit_mass
        z = round(complex_mass / neutral_per_charge)
        if z < 1:
            continue
        found.append(Candidate(n, z, neutral_per_charge * z - complex_mass, half_width * z))
    return found


def native_charge(mass: float) -> float:
    """Charge a native complex of ``mass`` Da typically carries."""
    return NATIVE_CHARGE_FACTOR * math.sqrt(max(mass, 0.0))


def fitting(found: list[Candidate]) -> list[Candidate]:
    return [c for c in found if c.fits]


def best(found: list[Candidate], charge: int = 0) -> Candidate | None:
    """The oligomeric state: the only fitting candidate, or the fitting one
    with the ion's ``charge`` when it is known (> 0); None when none fits or
    the ion leaves several open."""
    fits = fitting(found)
    if charge > 0:
        fits = [c for c in fits if c.charge == charge]
    return fits[0] if len(fits) == 1 else None


def subunit_mass(sequence: str, mod_mass=None) -> float:
    """Average mass of a proteoform sequence plus its mass shifts (a number,
    a list of numbers or a separated string of them)."""
    from pyopenms import AASequence  # glue: average residue masses

    mass = AASequence.fromString(sequence).getAverageWeight()
    return mass + sum(_numbers(mod_mass))


def _numbers(value) -> list[float]:
    if value is None:
        return []
    if isinstance(value, (int, float)):
        return [] if value != value else [float(value)]  # NaN
    if isinstance(value, str):
        parts = value.replace(';', ',').replace('|', ',').split(',')
        out = []
        for part in parts:
            try:
                out.append(float(part.strip()))
            except ValueError:
                pass
        return out
    return [x for v in value for x in _numbers(v)]


def isolation_windows(mzml_path) -> dict[int, tuple[float, float, int]]:
    """Precursor m/z, isolation half-width (m/z) and charge (0 when not
    known) per MS2 scan number of an mzML. The half-width is the mean of the lower and upper offsets."""
    import re

    from pyopenms import MSExperiment, MzMLFile

    exp = MSExperiment()
    MzMLFile().load(str(mzml_path), exp)
    windows = {}
    for index, spectrum in enumerate(exp):
        if spectrum.getMSLevel() < 2 or not spectrum.getPrecursors():
            continue
        precursor = spectrum.getPrecursors()[0]
        match = re.search(r'scan=(\d+)', spectrum.getNativeID())
        scan = int(match.group(1)) if match else index + 1
        half = (precursor.getIsolationWindowLowerOffset() + precursor.getIsolationWindowUpperOffset()) / 2
        windows[scan] = (precursor.getMZ(), half, precursor.getCharge())
    return windows


OLIGOMERS = {1: 'Monomer', 2: 'Dimer', 3: 'Trimer', 4: 'Tetramer', 5: 'Pentamer',
             6: 'Hexamer', 7: 'Heptamer', 8: 'Octamer'}


def name(n: int) -> str:
    return OLIGOMERS.get(n, f'{n}-mer')


def found_label(found: list[Candidate], charge: int = 0) -> str:
    """What the ion says: '4', '2, 4 or 6', or '' when nothing fits."""
    pick = best(found, charge)
    if pick is not None:
        return str(pick.subunits)
    numbers = [str(c.subunits) for c in fitting(found)]
    if len(numbers) > 1:
        return ', '.join(numbers[:-1]) + ' or ' + numbers[-1]
    return ''


def summary(prsms, windows: dict, max_subunits: int = MAX_SUBUNITS):
    """One row per PrSM (a polars frame with ``index``, ``Scan``,
    ``accession``, ``ProteinSequence`` and ``ModMass``) whose spectrum has an
    isolated precursor in ``windows``: its subunit mass, ion, the subunits
    the ion fits, and charge, delta and window of the best fit (the
    oligomeric state when the ion decides it, else the fitting candidate
    closest to the ion)."""
    import polars as pl

    rows = []
    for hit in prsms.iter_rows(named=True):
        window = windows.get(hit.get('Scan'))
        if window is None:
            continue
        mz, half, charge = window
        try:
            mass = subunit_mass(hit.get('ProteinSequence') or '', hit.get('ModMass'))
        except Exception:  # pylint: disable=broad-except
            continue  # a sequence pyOpenMS cannot read
        found = candidates(mz, mass, half, max_subunits)
        if not found:
            continue
        pick = best(found, charge) or min(fitting(found) or found, key=lambda c: abs(c.delta))
        rows.append(dict(
            index=hit['index'], Scan=hit.get('Scan'), accession=hit.get('accession') or '',
            subunit_mass=mass, precursor_mz=mz, half_width=half,
            found=found_label(found, charge), decided=best(found, charge) is not None,
            subunits=pick.subunits, charge=pick.charge, delta=pick.delta, window=pick.window,
            fits=pick.fits,
        ))
    schema = dict(index=pl.Int64, Scan=pl.Int64, accession=pl.String, subunit_mass=pl.Float64,
                  precursor_mz=pl.Float64, half_width=pl.Float64, found=pl.String, decided=pl.Boolean,
                  subunits=pl.Int64, charge=pl.Int64, delta=pl.Float64, window=pl.Float64, fits=pl.Boolean)
    return pl.DataFrame(rows, schema=schema)
