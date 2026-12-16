# Subway maps

Four maps, one per pipeline. Each `.yaml` is the source; the `.svg` is the render, the `.png` the same picture
for viewing in the browser. Click a map to see it at full size, or open the `.svg` for lossless zoom.

## server_preprocessing — FASTQ to the count matrix

[![server_preprocessing map](server_preprocessing_subway.png)](server_preprocessing_subway.svg)

*Trunk: read QC, trimming, mapping on a combined host + pathogen index, fragment counting, low-count filter.
Three checks branch off it: read retention per library and the mapping statistics feed the sequencing-batch test
(green and yellow), RNA integrity is measured from coverage (orange), and the optional line re-counts fragments
against the 2023 read-level counts (dashed).*

## local_analysis — count matrix to the figures

[![local_analysis map](local_analysis_subway.png)](local_analysis_subway.svg)

*Trunk: batch assessment, then DESeq2 with apeglm shrinkage. Four tracks leave it: differential expression and
the volcano panels (pink), genome-wide expression distance with its noise control and the temporal classes
(green and yellow), the co-transcriptional network with its robustness checks (orange), and the gene ontologies
(blue). Every genotype comparison is descriptive: one genotype per locus combination.*

## server_structures — protein pairs to interactions

[![server_structures map](server_structures_subway.png)](server_structures_subway.svg)

*Trunk: pair list, then AlphaFold2-Multimer with five models per pair. Scoring and the two pass rules run on the
trunk; Pfam domains and the interface map, and the 100-protein promiscuity panel, branch off. The dashed line
points to the gene-model map, which is where the main caveat of the screen lives.*

## gene_models — one locus, four annotations

[![gene_models map](gene_models_subway.png)](gene_models_subway.svg)

*Three annotation lines (T2T GenBank, RefSeq Gnomon on T2T, Phytozome v2.1 on 12X) join the trunk at the
comparison station, after each v4 locus has been placed on the other assemblies. The predictions are then run
again with the longest model of each locus and scored by the screen's own rules.*

## How they are drawn

Drawn with [slitherFlow](https://github.com/mikemartinez99/slitherFlow). Drafts come from
`snakemake --rulegraph`; station names, tools and rows were then edited by hand.

```bash
pip install git+https://github.com/mikemartinez99/slitherFlow
# draft from a pipeline's rule graph
slitherflow draft local --rulegraph <(snakemake -s workflow/local_analysis/Snakefile \
    --configfile config/local_analysis.yaml --rulegraph --nolock) -o draft.yaml
# render (--png needs rsvg-convert; without it, convert the SVG with cairosvg)
for m in server_preprocessing local_analysis server_structures gene_models; do
  slitherflow render docs/subway/${m}_subway.yaml -o docs/subway/${m}_subway.svg --png
done
```

Without `rsvg-convert`, the PNGs in this folder were written from the SVGs with cairosvg:

```bash
pip install cairosvg
python3 -c "import cairosvg,sys; cairosvg.svg2png(url=sys.argv[1], write_to=sys.argv[2], scale=2, background_color='white')" \
    docs/subway/local_analysis_subway.svg docs/subway/local_analysis_subway.png
```

`--strict` reports overlapping labels; the row numbers and the `gap:` values in the specs were set until it
reported none. The four `.yaml` files in this folder are the hand-edited maps; the renders come from the loop above.
