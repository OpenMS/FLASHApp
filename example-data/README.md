# Example data

`build_examples.py` builds the example results of the demo workspace; its docstring names the
datasets the label-free and isobaric examples come from.

## Protein databases

The FASTA files in `workspaces/default/flashtnt/input-files/fasta-file/` (and their copies with
decoys in the cached example results) hold protein sequences from
[UniProtKB](https://www.uniprot.org/), mostly the *Escherichia coli* K-12 proteome, plus a few
sequences added for the examples (antibody standards and expression constructs). UniProt data
are available under the [Creative Commons Attribution 4.0 International (CC BY 4.0)
license](https://creativecommons.org/licenses/by/4.0/); see the
[UniProt license page](https://www.uniprot.org/help/license). Decoy entries (`DECOY_`) are
reversed or shuffled copies made by DecoyDatabase.
