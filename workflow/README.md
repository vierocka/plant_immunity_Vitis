# Pipelines

Four Snakemake workflows describe the analysis in the order it was run. They call the scripts that are in this
repository and that produced the published results; the published results themselves were not produced by
Snakemake, so a re-run reproduces them rather than replacing them.

| Pipeline | Where it runs | From | To | Map |
|---|---|---|---|---|
| [server_preprocessing](server_preprocessing/Snakefile) | HPC | raw FASTQ (PRJNA1358055) | count matrix, QC tables | [map](../docs/subway/server_preprocessing_subway.png) |
| [local_analysis](local_analysis/Snakefile) | laptop | count matrix | DESeq2, expression distance, network, ontologies, figures | [map](../docs/subway/local_analysis_subway.png) |
| [server_structures](server_structures/Snakefile) | HPC, GPU node | protein pairs | AlphaFold2-Multimer interactions, domains, promiscuity panel | [map](../docs/subway/server_structures_subway.png) |
| [gene_models](gene_models/Snakefile) | laptop or HPC | the 43-gene interaction set | the same loci in four annotations, predictions repeated | [map](../docs/subway/gene_models_subway.png) |

## The four pipelines as maps

Click a map for the lossless SVG; the specs and the render commands are in [docs/subway/](../docs/subway/README.md).

[![Server pipeline](../docs/subway/server_preprocessing_subway.png)](../docs/subway/server_preprocessing_subway.svg)

[![Local pipeline](../docs/subway/local_analysis_subway.png)](../docs/subway/local_analysis_subway.svg)

[![Structure pipeline](../docs/subway/server_structures_subway.png)](../docs/subway/server_structures_subway.svg)

[![Gene-model pipeline](../docs/subway/gene_models_subway.png)](../docs/subway/gene_models_subway.svg)

Each pipeline has its own configuration file in [`config/`](../config). Cluster paths (raw reads, reference,
scratch space, ColabFold, Pfam) must be set there before a run; everything inside the repository is referenced
by its repository path.

```bash
snakemake -s workflow/local_analysis/Snakefile --configfile config/local_analysis.yaml -n   # dry run
snakemake -s workflow/local_analysis/Snakefile --configfile config/local_analysis.yaml -j 4
snakemake -s workflow/local_analysis/Snakefile --configfile config/local_analysis.yaml --rulegraph | dot -Tpdf > rulegraph.pdf
```

`server_preprocessing/` also holds four small helpers used by its rules: `merge_counts.py`,
`collect_star_logs.py`, `reads_overview.py` and `collect_tin.py`.
