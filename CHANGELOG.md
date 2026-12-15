# Changelog

## v0.2.1

- `build` warns when a STRING-db `meta.json` reports genes but its `enrichment.csv`,
  `id_mapping.csv` or `network.svg` is missing or empty; the report would otherwise
  show no terms or network without saying why.
- `--species mm38` (rna-seq-star-deseq2's name for GRCm38) maps to mouse.

## v0.2.0

- `--mapping-rates CSV`: bar chart of the mapping rate per sample in the Samples tab.

## v0.1.0

First release.

- `rnaseq-report build`: one self-contained HTML report with volcano and MA plots,
  per-gene normalised counts, a filterable results table, STRING-db networks and
  enriched terms, and a Samples tab with PCA and sample distances from a VST matrix.
- `rnaseq-report string-db`: STRING-db enrichment and network for the up- or
  down-regulated genes of one comparison, against the genes DESeq2 tested.
- `--split SET_ID COLUMN` shows host and viral genes (the `class` column of
  rna-seq-star-deseq2) in separate tabs; `string-db --filter class=...` keeps STRING-db
  to the host genes.
- `--vst-filter ID REGEX` limits a VST matrix to matching feature ids, so the Samples
  tab can offer all features and host genes only.
- Volcano plots draw genes with padj = 0 as triangles just above the largest real value.
- Reads the DESeq2 CSVs of rna-seq-star-deseq2, rna-seq-salmon-deseq2 (gene and
  transcript level) and rna-seq-star-tetranscripts (genes and TEs).
