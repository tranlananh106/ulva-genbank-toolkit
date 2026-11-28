# Prepare sequences for GenBank submission

This research script combines specimen metadata with DNA sequences to prepare a modifiers table, submission FASTA and feature annotations. It does not upload files to GenBank. The current workflow concerns **rbcL** sequences.

## Purpose and practical impact

The script was used to prepare GenBank sequence submissions for two studies:

- [*Genetic insights into species diversity and taxonomy of Ulva (Ulvales, Chlorophyta) in coastal Korea*](https://doi.org/10.4490/algae.2026.41.3.3).
- [*Molecular assessment of Ulva (Ulvales, Chlorophyta) diversity in Vietnam including the new species U. vietnamensis*](https://doi.org/10.1111/pre.12507).

The script matches DNA sequences from a FASTA file with specimen metadata from an Excel table and prepares GenBank submission files in batches, reducing manual copying. The included files are from the Korean rbcL dataset.

## Inputs

| File | Contents |
| --- | --- |
| `TableS2_specimenlist_2023.xlsx` | Excel specimen metadata |
| `TableS2_specimenlist_2023.csv` | Existing CSV metadata; differs from the Excel version and must not be overwritten without review |
| `rbcl_Korea_all.fas` | 98 input DNA sequences in FASTA format |

The script copy reviewed is `format_seq_GB - Kr.py`, currently outside this folder. Its old paths and column mappings require revision before running it with these files.

## Workflow

1. Read specimen metadata and sequence identifiers.
2. Match sequences to specimen IDs or alternative collection codes.
3. Export sequence headers, source modifiers and feature annotations.
4. Review matching and formatting before submission.

## Existing outputs

| File | Contents |
| --- | --- |
| `modifiers_file.txt` | Source information for 130 specimens |
| `rbcl_GB_upload.fasta` | 92 sequences with organism and voucher headers |
| `rbcl_delete_modifiers_file.txt` | 38 metadata IDs absent from the submission FASTA |
| `rbcl_GB_upload_updates.txt` | Five sequence entries also present in the main FASTA |
| `rbcl_feature_updates.txt` | Feature annotations for three sequences |

**The main `rbcl_feature.txt` is missing.** The supplied outputs contain corrections not reflected in the reviewed script. Preserve these files while reviewing the workflow.

## Review status

Input/output IDs and DNA symbols have been checked. Before submission, reconcile the Excel/CSV versions, prepare a matching 92-row modifiers table, normalize coordinates and fix the feature-table columns and CDS annotations.

See [the file review](FILE_REVIEW.md) for verified counts, missing files, suggested code improvements and links to current NCBI requirements. No submission files or code were modified during this review.
