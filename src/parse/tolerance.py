"""The fragment mass tolerance a deconvolved run was made with.

FLASHDeconv writes the tolerance it deconvolved each spectrum with into the
spectrum's ``DeconvMassInfo`` (``tol=<ppm>;...``), also when the tolerance was
determined from the data (``-SD:tol -1``). FLASHAnnotator reads only the raw
spectra and the PrSM table, which do not carry it, so the workflow passes the
MS2 tolerance found here as ``-algorithm:tol``: deconvolution, search and
fragment annotation then use one tolerance. Streamlit-free.
"""

import re

_SPECTRUM = re.compile(r'<spectrum[\s>]')
_MS_LEVEL = re.compile(r'accession="MS:1000511"[^>]*value="(\d+)"')
_TOL = re.compile(r'name="DeconvMassInfo"[^>]*value="(?:[^"]*;)?tol=([-+0-9.eE]+)')


def deconvolved_tolerance(deconv_mzml, ms_level=2):
    """The tolerance (ppm) of the first spectrum of `ms_level` in a
    FLASHDeconv mzML, or None when the file has no such spectrum or no
    positive tolerance. The file is read line by line and only up to that
    spectrum."""
    level = None
    try:
        with open(deconv_mzml, encoding='utf-8', errors='replace') as f:
            for line in f:
                if _SPECTRUM.search(line):
                    level = None
                match = _MS_LEVEL.search(line)
                if match:
                    level = int(match.group(1))
                if level != ms_level:
                    continue
                match = _TOL.search(line)
                if match:
                    tol = float(match.group(1))
                    return tol if tol > 0 else None
                if '</spectrumList>' in line:
                    break
    except OSError:
        return None
    return None
