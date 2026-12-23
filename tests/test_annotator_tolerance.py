"""FLASHAnnotator gets the MS2 tolerance the run was deconvolved with
(``src/parse/tolerance.py``), unless one is set on the page."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.parse.tolerance import deconvolved_tolerance  # noqa: E402

MZML = '''<?xml version="1.0" encoding="UTF-8"?>
<mzML>
  <run>
    <spectrumList count="2">
      <spectrum id="scan=1" index="0" defaultArrayLength="1">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <userParam name="DeconvMassInfo" type="xsd:string" value="tol=8.000000;massoffset=0.000000;peaks=1:1,0:1;"/>
      </spectrum>
      <spectrum id="scan=2" index="1" defaultArrayLength="1">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <userParam name="DeconvMassInfo" type="xsd:string" value="tol={ms2}000;massoffset=0.000000;peaks=1:1,0:1;"/>
      </spectrum>
    </spectrumList>
  </run>
</mzML>
'''


def _write(tmp_path, ms2='12.5'):
    path = tmp_path / 'out_deconv.mzML'
    path.write_text(MZML.replace('{ms2}', ms2))
    return path


def test_tolerance_per_ms_level(tmp_path):
    path = _write(tmp_path)
    assert deconvolved_tolerance(path) == 12.5
    assert deconvolved_tolerance(path, ms_level=1) == 8.0
    assert deconvolved_tolerance(path, ms_level=3) is None


def test_missing_file_or_tolerance(tmp_path):
    assert deconvolved_tolerance(tmp_path / 'missing.mzML') is None
    assert deconvolved_tolerance(_write(tmp_path, ms2='-1.0')) is None


def test_annotator_takes_the_deconvolution_tolerance(tmp_path):
    # Imported here: see test_merged_workflow.py
    from src.Workflow import annotator_tolerance
    path = _write(tmp_path)
    assert annotator_tolerance({}, path) == 12.5
    assert annotator_tolerance({'algorithm:tol': -1.0}, path) == 12.5
    # A tolerance set on the page is the tool's own
    assert annotator_tolerance({'algorithm:tol': 5.0}, path) is None
