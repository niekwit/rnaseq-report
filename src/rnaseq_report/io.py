"""Load DESeq2 results tables, sample sheets and VST matrices written by the
RNA-seq workflows, and normalise them into one shape.

The workflows write slightly different CSVs (see README): the id column is
``ensembl_gene_id`` or ``ensembl_transcript_id``, gene names may be missing
(transposable-element tables), ``stat`` is absent when apeglm shrinkage was
used, and extra metadata columns (``class``, ``lfc_shrinkage``) may be
present. Every table also carries one normalised-count column per sample in
that comparison.
"""

import logging
import os
from dataclasses import dataclass, field

import pandas as pd

ID_COLUMNS = ("ensembl_transcript_id", "ensembl_gene_id")
NAME_COLUMN = "external_gene_name"
REQUIRED_STATS = ("baseMean", "log2FoldChange", "pvalue", "padj")
OPTIONAL_STATS = ("lfcSE", "stat")
# Display order of the stats columns, as DESeq2 writes them.
STATS_ORDER = ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
# Columns that describe the table rather than a gene, never shown as data.
DROPPED_COLUMNS = ("contrast_name",)


@dataclass
class Comparison:
    """One DESeq2 contrast, normalised.

    table: one row per feature, columns ``id``, ``label`` and the stats
    columns present, then any extra metadata columns, in file order.
    counts: normalised counts, same row order as ``table``, one column per
    sample in this comparison.
    """

    name: str
    path: str
    id_column: str
    table: pd.DataFrame
    counts: pd.DataFrame
    stats: list = field(default_factory=list)
    extra_columns: list = field(default_factory=list)


@dataclass
class SampleSheet:
    """Samples in sheet order, the condition each belongs to, and an
    optional batch."""

    samples: list
    condition: dict
    batch: dict

    def conditions_in_order(self, samples=None):
        """Unique conditions in sheet order, limited to ``samples`` if given."""
        wanted = set(self.samples if samples is None else samples)
        seen = []
        for s in self.samples:
            c = self.condition[s]
            if s in wanted and c not in seen:
                seen.append(c)
        return seen


def read_samples(path):
    """Read a workflow's ``config/samples.csv``.

    The condition of a sample follows the workflows' own rule (``comb`` in
    their deseq2.R): a ``condition`` column if there is one, otherwise
    genotype and treatment joined with ``_``, leaving out whichever of the
    two has a single level.
    """
    df = pd.read_csv(path, dtype=str).fillna("")
    if "sample" not in df.columns:
        raise ValueError(f"{path} has no 'sample' column")
    df["sample"] = df["sample"].str.strip()

    if "condition" in df.columns:
        condition = df["condition"]
    else:
        factors = [
            c
            for c in ("genotype", "treatment")
            if c in df.columns and df[c].nunique() > 1
        ]
        if not factors:
            factors = [c for c in ("genotype", "treatment") if c in df.columns][:1]
        if not factors:
            raise ValueError(
                f"{path} needs a 'condition' column or 'genotype'/'treatment' columns"
            )
        condition = df[factors].agg("_".join, axis=1)

    batch = df["batch"] if "batch" in df.columns else pd.Series([""] * len(df))
    samples = df["sample"].tolist()
    return SampleSheet(
        samples=samples,
        condition=dict(zip(samples, condition)),
        batch=dict(zip(samples, batch.astype(str))),
    )


def _comparison_name(df, path):
    if "contrast_name" in df.columns:
        names = df["contrast_name"].dropna().astype(str).unique()
        if len(names) == 1:
            return names[0]
        if len(names) > 1:
            logging.warning(f"{path} has several contrast names; using the file name")
    stem = os.path.basename(path)
    for suffix in (".csv.gz", ".csv", ".tsv"):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
            break
    return stem


def load_results(path, samples=None):
    """Load one DESeq2 results CSV written by any of the workflows.

    samples: a SampleSheet. Columns named after one of its samples become
    the normalised counts. Without one, no counts are loaded.
    """
    df = pd.read_csv(path)
    if df.columns[0].startswith("Unnamed"):
        df = df.drop(columns=df.columns[0])

    id_column = next((c for c in ID_COLUMNS if c in df.columns), None)
    if id_column is None:
        raise ValueError(f"{path} has none of the id columns {', '.join(ID_COLUMNS)}")
    missing = [c for c in REQUIRED_STATS if c not in df.columns]
    if missing:
        raise ValueError(f"{path} lacks DESeq2 columns: {', '.join(missing)}")

    name = _comparison_name(df, path)
    ids = df[id_column].astype(str)
    if NAME_COLUMN in df.columns:
        names = df[NAME_COLUMN].astype("string").str.strip()
        label = names.where(names.notna() & (names != ""), ids).astype(str)
    else:
        label = ids

    sample_columns = []
    if samples is not None:
        sample_columns = [c for c in df.columns if str(c) in set(samples.samples)]
    stats = [c for c in STATS_ORDER if c in df.columns]
    used = {id_column, NAME_COLUMN, *stats, *sample_columns, *DROPPED_COLUMNS}
    # Other id columns (e.g. ensembl_gene_id next to ensembl_transcript_id)
    # and annotation columns pass through to the table.
    extra = [c for c in df.columns if c not in used]

    table = pd.DataFrame({"id": ids.values, "label": label.values})
    for c in stats:
        table[c] = pd.to_numeric(df[c], errors="coerce").values
    for c in extra:
        table[c] = df[c].values
    counts = df[sample_columns].apply(pd.to_numeric, errors="coerce")
    counts.columns = [str(c) for c in counts.columns]
    counts = counts.reset_index(drop=True)

    logging.info(
        f"Loaded {path}: comparison {name}, {len(table)} rows, "
        f"{len(sample_columns)} count columns"
    )
    return Comparison(
        name=name,
        path=path,
        id_column=id_column,
        table=table,
        counts=counts,
        stats=stats,
        extra_columns=extra,
    )


def parse_filter(text):
    """ "COLUMN=VALUE" -> (column, value)."""
    column, sep, value = str(text).partition("=")
    if not sep or not column:
        raise ValueError(f"A filter must look like COLUMN=VALUE, not {text!r}")
    return column, value


def column_values(comparison, column):
    """A results column as strings (missing values as ""), for splitting
    and filtering on columns such as ``class``."""
    t = comparison.table
    if column not in t.columns:
        raise ValueError(f"{comparison.path} has no column {column!r}")
    return t[column].astype("string").fillna("").astype(str)


def subset(comparison, mask):
    """The rows of a Comparison where the boolean mask is True."""
    mask = pd.Series(mask).to_numpy(dtype=bool)
    return Comparison(
        name=comparison.name,
        path=comparison.path,
        id_column=comparison.id_column,
        table=comparison.table[mask].reset_index(drop=True),
        counts=comparison.counts[mask].reset_index(drop=True),
        stats=comparison.stats,
        extra_columns=comparison.extra_columns,
    )


def filter_rows(comparison, filters):
    """Keep the rows matching every (column, value) pair in filters."""
    mask = pd.Series(True, index=comparison.table.index)
    for column, value in filters:
        mask &= column_values(comparison, column) == value
    return subset(comparison, mask)


def load_mapping_rates(path, samples):
    """Read a workflow's ``results/plots/mapping_rates.csv`` (columns
    ``sample`` and ``mapping_rate``, in percent).

    Returns samples in sample-sheet order with their condition and rate.
    Samples missing from the sheet are left out with a warning.
    """
    df = pd.read_csv(path)
    missing = [c for c in ("sample", "mapping_rate") if c not in df.columns]
    if missing:
        raise ValueError(f"{path} lacks columns: {', '.join(missing)}")
    rates = dict(
        zip(
            df["sample"].astype(str).str.strip(),
            pd.to_numeric(df["mapping_rate"], errors="coerce"),
        )
    )
    extra = sorted(set(rates) - set(samples.samples))
    if extra:
        logging.warning(f"{path}: samples not in the sample sheet: {', '.join(extra)}")
    keep = [s for s in samples.samples if s in rates]
    if not keep:
        raise ValueError(f"{path} has no samples from the sample sheet")
    return {
        "samples": keep,
        "conditions": [samples.condition[s] for s in keep],
        "batches": [samples.batch[s] for s in keep],
        "rates": [None if pd.isna(rates[s]) else float(rates[s]) for s in keep],
    }


def load_vst(path):
    """Load a VST matrix written by the workflows: first column the feature
    id, one column per sample. Returns a DataFrame indexed by id."""
    df = pd.read_csv(path)
    df = df.set_index(df.columns[0])
    df.index = df.index.astype(str)
    df.columns = [str(c) for c in df.columns]
    return df.apply(pd.to_numeric, errors="coerce").dropna()
