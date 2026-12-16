# Roadmap

Status of this repository, kept at the top level; the folder-level `ROADMAP.md` files hold the detail of each
analysis step.

## Where the project stands (16 December 2026)

- The manuscript was submitted to BMC Plant Biology on 23 October 2026, a major revision was received on
  4 December 2026, and the revised manuscript with the point-by-point response was submitted on 16 December 2026.
- Every analysis cited in that revision is in this repository, with its script, log and session info.
- The manuscript, the response letter and the Additional files are not tracked here: they live in the authors'
  Dropbox and are distributed through the journal and Zenodo.

## How to navigate

- [README.md](README.md) opens with three tables: where to find each part of the paper, what every quality check
  tested and what it found, and what each folder holds.
- [TRACEABILITY_TABLE.md](TRACEABILITY_TABLE.md) maps every figure and Additional file of the submitted revision
  to the script that produced it.
- [workflow/](workflow/README.md) holds four Snakemake pipelines (server preprocessing, local analysis, server
  structures, gene models) with their settings in [config/](config).
- [docs/subway/](docs/subway/README.md) draws the same four pipelines as subway maps; the `.yaml` files are the
  source, rendered with slitherFlow.

## What the revision added

See "Analyses added for the December 2026 revision" in `README.md` for the folder-by-folder list: fragment-level
recounting, RNA integrity (TIN/DegNorm), low-count-filter and mapping-rate checks, reference-time retention,
within-genotype time and clock-covariate checks, WGCNA modules and hubs, GO/KEGG/GSEA/STRING enrichment with
robustness checks, and the isogenic reference magnitude from Froussios et al. 2019.

## What is deliberately not here

- Bulk per-library and per-run outputs (TIN per transcript, featureCounts per library, every enriched term of every
  run, annotation maps, raw STRING downloads). The `.gitignore` names the script that regenerates each one.
- Raw sequencing data: NCBI BioProject PRJNA1358055.
- Processed matrices and supplementary tables: Zenodo 10.5281/zenodo.21623285 and 10.5281/zenodo.23579867.
- Working notes, HPC job logs and anything carrying local paths or cluster names.

## Open items

- If the journal asks for further revision, the five items left out of this submission are listed in the authors'
  revision notes (status labels for two replies, one clause in Additional file 1, one duplicated sentence, a
  Limitations sentence on gene-specific reference bias, and replacing "dosage" with "number of Rpv loci").
- Planned for future work, not part of this manuscript: interaction contrasts of the form
  (resistant 6 h - resistant 0 h) - (susceptible 6 h - susceptible 0 h) instead of comparing DEG counts, and a
  formal fold-change threshold test (`lfcThreshold` / s-values) in place of the FDR + |log2FC| selection rule.
