"""Per-comparison report data for DESeq2 results.

Plots are drawn in the browser from compact column arrays, not from Plotly
figures serialised here: a transcript-level table can have 200k rows, and
one figure per plot would repeat the data several times. Each comparison's
data is gzip-compressed and base64-encoded, and the page decompresses it the
first time the comparison is opened.
"""

import base64
import gzip
import html
import json
import re

import numpy as np
import pandas as pd

from ..string_db import select_genes
from . import string_panel

SIGNIFICANT_DIGITS = 4


def slugify(text):
    return re.sub(r"[^A-Za-z0-9_-]", "-", str(text))


def round_significant(values, digits=SIGNIFICANT_DIGITS):
    """Round to `digits` significant digits; NaN and inf become None so
    the result is valid JSON."""
    x = np.asarray(values, dtype=float)
    out = x.copy()
    finite = np.isfinite(x) & (x != 0)
    mags = np.floor(np.log10(np.abs(x[finite])))
    # Values near the float limits are left as they are: their scale factor
    # would overflow.
    safe = mags > -290
    scale = 10.0 ** (digits - 1 - mags[safe])
    vals = x[finite]
    vals[safe] = np.round(vals[safe] * scale) / scale
    out[finite] = vals
    return [None if not np.isfinite(v) else float(v) for v in out]


def _column_values(series):
    if pd.api.types.is_numeric_dtype(series) and not pd.api.types.is_bool_dtype(series):
        return round_significant(series)
    return [None if pd.isna(v) else str(v) for v in series]


def comparison_payload(comparison, samples):
    """Column arrays for one comparison: the table, and the normalised
    counts with the condition of each sample."""
    t = comparison.table
    columns = {"id": t["id"].tolist(), "label": t["label"].tolist()}
    for c in comparison.stats + comparison.extra_columns:
        columns[c] = _column_values(t[c])
    count_samples = [s for s in samples.samples if s in comparison.counts.columns]
    return {
        "columns": columns,
        "stats": comparison.stats,
        "extra": comparison.extra_columns,
        "counts": {
            "samples": count_samples,
            "conditions": [samples.condition[s] for s in count_samples],
            "values": [round_significant(comparison.counts[s]) for s in count_samples],
        },
    }


def encode(payload):
    """gzip + base64 of the compact JSON; decoded in the page with
    DecompressionStream."""
    raw = json.dumps(payload, separators=(",", ":"), allow_nan=False).encode()
    return base64.b64encode(gzip.compress(raw, mtime=0)).decode("ascii")


def _fmt(value):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "NA"
    return f"{value:.3g}"


def string_view(comparison, meta, fdr, lfc):
    """Terms and network for one direction of one comparison, from a
    `rnaseq-report string-db` output directory (meta: see load_meta)."""
    preferred_to_query = string_panel.load_id_mapping(meta["id_mapping_path"])
    terms = string_panel.load_terms(meta["enrichment_path"], preferred_to_query)
    for term in terms:
        term["direction"] = meta["direction"]

    t = comparison.table
    row_of_label = {}
    for i, label in enumerate(t["label"].astype(str)):
        row_of_label.setdefault(label, i)

    # Network nodes are labelled with STRING's preferred names; map each
    # back to its row so hovering or clicking a node can use our data.
    selected = select_genes(t, meta["direction"], fdr, lfc)
    rank_of_label = {}
    for label in selected["label"].astype(str):
        rank_of_label.setdefault(label, len(rank_of_label) + 1)
    rank_by_name, row_by_name, hover_by_name = {}, {}, {}
    for preferred, queries in preferred_to_query.items():
        for q in queries:
            if q in row_of_label:
                row = row_of_label[q]
                row_by_name[preferred] = row
                if q in rank_of_label:
                    rank_by_name[preferred] = rank_of_label[q]
                r = t.iloc[row]
                hover_by_name[preferred] = (
                    f"<b>{html.escape(q)}</b><br>"
                    f"log2FC: {_fmt(r['log2FoldChange'])}<br>"
                    f"padj: {_fmt(r['padj'])}<br>"
                    f"baseMean: {_fmt(r['baseMean'])}"
                )
                break

    svg = string_panel.prepare_svg(meta["svg_path"], rank_by_name)
    return {
        "direction": meta["direction"],
        "n_genes": meta.get("n_genes", 0),
        "n_network_genes": meta.get("n_network_genes", 0),
        "string_version": meta.get("string_version"),
        "background": meta.get("background"),
        "terms": terms,
        "svg": svg,
        "row_by_name": row_by_name,
        "hover_by_name": hover_by_name,
    }
