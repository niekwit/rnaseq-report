# rnaseq-report

One self-contained, interactive HTML report for DESeq2 results, shared by the
Snakemake RNA-seq workflows:

- [rna-seq-star-deseq2](https://github.com/niekwit/rna-seq-star-deseq2)
- [rna-seq-salmon-deseq2](https://github.com/niekwit/rna-seq-salmon-deseq2)
- [rna-seq-star-tetranscripts](https://github.com/niekwit/rna-seq-star-tetranscripts)

Each workflow installs a tagged release of this package in a conda env and calls its
command-line interface, so the report code lives in one place.

## What the report shows

One tab per result set (for example genes, transcripts or transposable elements),
each with a comparison selector and these sub-tabs:

- **Plots**: volcano (log2 fold change vs -log10 padj) and MA (log10 baseMean vs log2
  fold change) plots with the significance thresholds drawn in. Genes with padj = 0
  (p-values too small for a double-precision number, which DESeq2 reports as 0) are drawn as triangles along the top of the
  volcano plot, just above the largest real value, so they do not compress the y-axis.
  Colour by significance,
  baseMean or lfcSE. Click a point, or search for a gene, to label it in both plots and
  show its normalised counts per sample, grouped by condition.
- **Table**: every gene, sortable, with header filters (numeric filters accept `<0.05`,
  `>=1` and `abs>1`), links to Ensembl, NCBI Gene and GeneCards, and a download of the
  filtered rows as CSV.
- **STRING-db up / down** (when STRING-db outputs are given): the STRING network of the
  top genes, and the enriched terms beside the plots, where checking a term highlights
  its genes.

A **Samples** tab (when a VST matrix or mapping rates are given) shows:

- The mapping rate of each sample, from the workflow's `mapping_rates.csv`, as bars
  coloured by condition.

- PCA on the 500 most variable rows of the variance-stabilised matrix, centred and not
  scaled, as `DESeq2::plotPCA` does. Any pair of PC1-PC4, coloured by condition and
  shaped by batch.
- Euclidean distances between samples as a heatmap, ordered by complete-linkage
  hierarchical clustering.

The report is one HTML file with plotly.js and Tabulator inlined. It opens offline;
only the gene information popup in the STRING-db tabs fetches from the internet.

## Installation

```bash
pip install git+https://github.com/niekwit/rnaseq-report.git@v0.2.0
```

In a workflow, a conda env file does this:

```yaml
channels:
  - conda-forge
dependencies:
  - python=3.12
  - pandas
  - numpy
  - plotly
  - scipy
  - scikit-learn
  - requests
  - git
  - pip
  - pip:
      - git+https://github.com/niekwit/rnaseq-report.git@v0.2.0
```

## Usage

### STRING-db enrichment (optional, needs internet)

Run once per comparison and direction:

```bash
rnaseq-report string-db \
  --results results/deseq2/KO_vs_WT.csv --direction up \
  --species hg38 --fdr 0.05 --lfc 0.5 --top-genes 100 \
  --outdir results/interactive_report/stringdb/genes/KO_vs_WT/up
```

Genes with `padj < fdr` and `log2FoldChange > lfc` (or `< -lfc` for `down`), sorted
by padj, are sent to STRING-db: the most significant 2000 for enrichment, and the top
`--top-genes` for the network image. Gene names are used as identifiers, with the
Ensembl id when a gene has no name.

The enrichment background is, by default, every gene DESeq2 tested (non-NA padj),
because only expressed genes can be called differentially expressed. A whole-genome
background inflates enrichment of terms for genes the cells express. Use
`--background genome` for STRING's default instead.

The output directory gets `enrichment.csv` (terms with STRING FDR < 0.05),
`network.svg`, `id_mapping.csv`, `string_version.txt` and `meta.json`. When no genes
pass the thresholds, the outputs are written empty and the report says so.

`--filter COLUMN=VALUE` (repeatable) uses only matching rows, for both the genes sent to
STRING-db and the background. With a viral genome in rna-seq-star-deseq2, for example,
`--filter class=hg38` leaves out the viral genes. The filter is recorded in `meta.json`.

`--species` takes `human`, `mouse` or a genome build (`hg19`, `hg38`, `GRCh38`, `mm10`,
`mm39`, ...).

### Build the report

```bash
rnaseq-report build \
  --samples config/samples.csv --species hg38 --fdr 0.05 --lfc 0.5 \
  --results genes "Genes" results/deseq2/KO_vs_WT.csv results/deseq2/OE_vs_WT.csv \
  --vst genes "Genes" results/deseq2/vst.csv.gz \
  --string results/interactive_report/stringdb/genes/*/*/meta.json \
  --title "rna-seq-star-deseq2" \
  --output results/interactive_report.html
```

- `--results SET_ID LABEL CSV...` adds one tab; repeat it for more result sets.
- `--split SET_ID COLUMN` shows each value of a column as its own tab, largest first.
  rna-seq-star-deseq2 with a viral genome writes host and viral genes into one CSV,
  marked by its `class` column; `--split genes class` gives the tabs "Genes: hg38" and
  "Genes: Human betaherpesvirus 5". When the column has a single value (no viral
  genome), the set stays one tab. The split only changes what is plotted together: padj
  is as DESeq2 computed it, across all rows of the CSV.
- `--mapping-rates CSV` adds the workflow's `results/plots/mapping_rates.csv` (columns
  `sample` and `mapping_rate`, in %) to the Samples tab. Samples not in `samples.csv`
  are left out.
- `--vst ID LABEL PATH` adds a VST matrix to the Samples tab; repeatable. With more than
  one, the tab gets a data selector.
- `--vst-filter ID REGEX` uses only the rows of VST matrix `ID` whose feature id matches
  the regular expression. Giving the same file twice, once filtered, lets the Samples
  tab switch between all features and host genes, so viral genes or TEs cannot dominate
  the PCA unseen:

  ```bash
  --vst all "All features" results/deseq2/vst.csv.gz \
  --vst host "Host genes" results/deseq2/vst.csv.gz --vst-filter host '^ENS'
  ```
- `--string META_JSON...` takes the `meta.json` files from `string-db`. Each is matched
  to its tab and comparison by the set id and comparison name it records. In a split set,
  it is shown only in the tab whose value its `--filter` named.

Results stored in separate CSVs, such as rna-seq-star-tetranscripts' genes and TEs,
are separate `--results` sets and so separate tabs:

```bash
--results genes "Genes" results/deseq2/*_genes.csv \
--results te "TEs" results/deseq2/*_te.csv
```

## Input formats

**DESeq2 CSV**, one per comparison, as the workflows write them:

- an id column, `ensembl_transcript_id` or `ensembl_gene_id` (other ids, such as
  TEtranscripts' `L1Md_T:L1:LINE`, work too);
- optional `external_gene_name`, used as the label (the id is used when it is empty);
- `baseMean`, `log2FoldChange`, `pvalue`, `padj`, and optionally `lfcSE` and `stat`;
- one normalised count column per sample, named as in `samples.csv`;
- optional `contrast_name`, the comparison's name (else the file name is used).

Other columns are shown in the table.

**samples.csv**: a `sample` column, and either a `condition` column or `genotype` and
`treatment` columns, which are joined as `genotype_treatment` after dropping any with a
single value. An optional `batch` column sets the PCA symbols.

**VST matrix**: CSV (optionally gzipped) with an id column and one column per sample,
as written by `DESeq2::vst(dds, blind = TRUE)`.

## Development

```bash
pip install -e ".[test]"
playwright install chromium   # or have Google Chrome installed
pytest
black --check src tests
```

`tests/test_browser.py` opens a fixture report in headless Chromium, switches every tab
and comparison, searches and clicks genes, and fails on any JavaScript error. It is
skipped when no browser is available.

## Citations

If you use the report, please cite the tools it builds on:

- DESeq2: Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and
  dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550.
  [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)
- STRING: Szklarczyk D *et al.* (2023). The STRING database in 2023. *Nucleic Acids
  Research* 51:D638-D646. [doi:10.1093/nar/gkac1000](https://doi.org/10.1093/nar/gkac1000)
- SciPy (sample distances and clustering): Virtanen P *et al.* (2020). SciPy 1.0.
  *Nature Methods* 17:261-272.
  [doi:10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2)
- scikit-learn (PCA): Pedregosa F *et al.* (2011). Scikit-learn: machine learning in
  Python. *JMLR* 12:2825-2830.

## Licence

MIT. Tabulator, inlined into the report, is MIT-licensed too
(`src/rnaseq_report/html/vendor/TABULATOR_LICENSE`).
