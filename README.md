# Ulva GenBank Toolkit

Python research workflows for processing downloaded GenBank records and preparing *Ulva* sequences for submission.

## Workflows

| Folder | Purpose |
| --- | --- |
| [processing_GBrecords](processing_GBrecords/) | Extract metadata and DNA sequences from downloaded GenBank records into CSV and FASTA files. |
| [GB_submission](GB_submission/) | Match specimen metadata with DNA sequences and prepare submission FASTA, source modifiers and feature annotations. |

Each folder contains a README describing its inputs, outputs and use. The submission workflow requires further review before use; it does not upload files to GenBank.

## Research background

The original GenBank processing script was developed in 2018 and contributed to our 2022 paper, [*An appraisal of Ulva (Ulvophyceae, Chlorophyta) taxonomy*](https://doi.org/10.1007/s10811-022-02815-x).

These workflows help organize sequence data and specimen information while reducing repetitive manual editing.

The GenBank submission script was also used to prepare > 200 specimens (~ 600 sequence submissions for all 3 genes) for two studies:

- [*Genetic insights into species diversity and taxonomy of Ulva (Ulvales, Chlorophyta) in coastal Korea*](https://doi.org/10.4490/algae.2026.41.3.3).
- [*Molecular assessment of Ulva (Ulvales, Chlorophyta) diversity in Vietnam including the new species U. vietnamensis*](https://doi.org/10.1111/pre.12507).
