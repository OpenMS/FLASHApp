# Processing report: flashtnt

|  |  |
|---|---|
| App | FLASHApp 2.0.0-alpha.19 |
| Workflow | flashtnt |
| Started | 2026-12-16 21:32 |
| pyOpenMS | 3.6.0 |
| Python | 3.11.18 |
| Report written | 2026-12-16 21:32 |

## Software

| Tool | Version |
|---|---|
| FLASHDeconv | unknown |
| FLASHTnT | unknown |
| FLASHAnnotator | 3.6.0-pre-HEAD-2026-12-16 |

## Settings

| Setting | Value |
|---|---|
| fasta-file | natval.fasta |
| identify | true |
| quantification | none |
| oligomer | true |
| few_proteins | true |
| oligomer-ms1 | 06142024 - Fraction 3 - MS1 - 1.mzML |

## Input files

Every tool that worked on each input file, in order. A tool call that took several files at once is listed under each of them. The parameters of each call are listed under **Tool calls**.

### Native-complex_MDH-dimer_HCD.mzML

| Step | Tool | Version | Status | Time | Wrote |
|---|---|---|---|---|---|
| 1 | FLASHDeconv | unknown | done | 3 s | out.tsv, spec1.tsv, spec2.tsv, spec3.tsv, spec4.tsv, out_deconv.mzML, quant.tsv, anno_annotated.mzML, toppic_ms1.msalign, toppic_ms2.msalign, toppic_ms1.feature, toppic_ms2.feature |
| 2 | FLASHTnT (with 1 other file) | unknown | done | 21 s | tags.tsv, protein.tsv, prsms.tsv |
| 3 | FLASHAnnotator (with 1 other file) | 3.6.0-pre-HEAD-2026-12-16 | done | 1 s | annotated.tsv, fragments.tsv |
| 4 | FLASHAnnotator (with 2 other files) | 3.6.0-pre-HEAD-2026-12-16 | done | 1 s | stoichiometry.tsv |

### database.fasta

| Step | Tool | Version | Status | Time | Wrote |
|---|---|---|---|---|---|
| 2 | FLASHTnT (with 1 other file) | unknown | done | 21 s | tags.tsv, protein.tsv, prsms.tsv |
| 3 | FLASHAnnotator (with 1 other file) | 3.6.0-pre-HEAD-2026-12-16 | done | 1 s | annotated.tsv, fragments.tsv |
| 4 | FLASHAnnotator (with 2 other files) | 3.6.0-pre-HEAD-2026-12-16 | done | 1 s | stoichiometry.tsv |

### 06142024 - Fraction 3 - MS1 - 1.mzML

| Step | Tool | Version | Status | Time | Wrote |
|---|---|---|---|---|---|
| 4 | FLASHAnnotator (with 2 other files) | 3.6.0-pre-HEAD-2026-12-16 | done | 1 s | stoichiometry.tsv |

## Tool calls

Parameters that differ from the tool's defaults.

### Step 1: FLASHDeconv

Version: unknown · Status: done · Time: 3 s

| Parameter | Value |
|---|---|
| iq:type | none |

### Step 2: FLASHTnT

Version: unknown · Status: done · Time: 21 s

| Parameter | Value |
|---|---|
| native | true |
| ion_type | b, y |

### Step 3: FLASHAnnotator

Version: 3.6.0-pre-HEAD-2026-12-16 · Status: done · Time: 1 s

| Parameter | Value |
|---|---|
| algorithm:internal_ions | true |
| ion_type | b, y |
| algorithm:tol | 10.0 |

### Step 4: FLASHAnnotator

Version: 3.6.0-pre-HEAD-2026-12-16 · Status: done · Time: 1 s

| Parameter | Value |
|---|---|
| algorithm:internal_ions | true |
| ion_type | b, y |
| algorithm:tol | 10.0 |
| oligomer | true |

### Step 5: Processing results

Version: unknown · Status: done · Time: 0 s

Parameters were not recorded for this call.
