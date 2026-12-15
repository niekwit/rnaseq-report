"""Turn `rnaseq-report string-db` outputs into report data: enriched terms
for the term-highlight list, and the network SVG prepared for embedding.

The SVG helpers are ported from crispr-screens'
workflow/scripts/results_report/common.py.
"""

import json
import logging
import os
import re
import xml.etree.ElementTree as ET

import pandas as pd

SVG_NS = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG_NS)
ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")

# STRING-db always draws nodes with radius 20; the baseline for resizing.
DEFAULT_NODE_RADIUS = 20
MIN_NODE_RADIUS = 12
MAX_NODE_RADIUS = 32

# STRING-db's edge evidence-channel colours, as in its own legend.
EDGE_COLOR_LEGEND = [
    ("rgb(31,120,180)", "Databases"),
    ("rgb(166,206,227)", "Textmining"),
    ("rgb(227,26,28)", "Experiments"),
    ("rgb(254,178,76)", "Co-expression"),
    ("rgb(28,140,30)", "Gene neighborhood"),
    ("rgb(118,201,98)", "Gene co-occurrence"),
    ("rgb(178,223,138)", "Gene fusions"),
]


def load_meta(meta_path):
    """Read a meta.json written by `rnaseq-report string-db` and add the
    paths of its sibling output files."""
    with open(meta_path) as fh:
        meta = json.load(fh)
    outdir = os.path.dirname(meta_path)
    meta["enrichment_path"] = os.path.join(outdir, "enrichment.csv")
    meta["svg_path"] = os.path.join(outdir, "network.svg")
    meta["id_mapping_path"] = os.path.join(outdir, "id_mapping.csv")
    _check_files(meta, outdir)
    return meta


def _missing(path):
    return not os.path.exists(path) or os.path.getsize(path) == 0


def _check_files(meta, outdir):
    """Warn when meta.json reports results whose files are missing or empty.

    The readers treat a missing file as "no data", which is right for a
    query without genes but would otherwise hide lost output: the report
    would show no network or no terms without saying why.
    """
    n_genes = meta.get("n_genes") or 0
    n_network = meta.get("n_network_genes") or 0
    expected = []
    if n_genes:
        expected += [("enrichment_path", "enriched terms"), ("id_mapping_path", "")]
    if n_network:
        expected.append(("svg_path", "network"))
    for key, shown in expected:
        if _missing(meta[key]):
            logging.warning(
                f"STRING-db output in {outdir}: meta.json reports {n_genes} genes "
                f"but {os.path.basename(meta[key])} is missing or empty, so the "
                f"report shows no {shown or 'gene mapping'} for "
                f"{meta.get('comparison')} ({meta.get('direction')}). Re-run "
                "`rnaseq-report string-db` for it."
            )


def load_id_mapping(path):
    """preferred_name -> list of query genes (our labels).

    STRING labels nodes and lists term genes by its own preferred name,
    which can differ from the name we sent (e.g. an alias resolving to the
    current symbol)."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return {}
    df = pd.read_csv(path, dtype=str).dropna(subset=["query_gene", "preferred_name"])
    out = {}
    for query, preferred in zip(df["query_gene"], df["preferred_name"]):
        out.setdefault(preferred, []).append(query)
    return out


def load_terms(path, preferred_to_query=None):
    """Enriched terms as {label, genes}, genes given as our own labels."""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return []
    try:
        df = pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return []
    if df.empty or "preferredNames" not in df.columns:
        return []
    preferred_to_query = preferred_to_query or {}
    terms = []
    for _, row in df.iterrows():
        genes = []
        for g in str(row["preferredNames"]).split(","):
            g = g.strip()
            if g:
                genes.extend(preferred_to_query.get(g, [g]))
        if genes:
            category = row.get("category", "")
            terms.append(
                {
                    "label": f"{row['description']} (FDR={float(row['fdr']):.3g})",
                    "category": "" if pd.isna(category) else str(category),
                    "genes": sorted(set(genes)),
                }
            )
    logging.info(f"Loaded {len(terms)} STRING-db terms from {path}")
    return terms


def resize_nodes_by_rank(svg_text, rank_by_name):
    """Scale each node circle, and move its label with it, by the gene's
    rank among the nodes drawn: the most significant node is biggest."""
    if not rank_by_name:
        return svg_text
    try:
        root = ET.fromstring(svg_text)
    except ET.ParseError as exc:
        logging.warning(f"Could not parse STRING-db SVG for node resizing: {exc}")
        return svg_text
    ns = {"svg": SVG_NS}
    nodes = root.findall(".//svg:g[@class='nwnodecontainer']", ns)
    ranks = [
        rank_by_name[g.get("data-safe_div_label")]
        for g in nodes
        if g.get("data-safe_div_label") in rank_by_name
    ]
    if not ranks:
        return svg_text
    lo, hi = min(ranks), max(ranks)
    for g in nodes:
        rank = rank_by_name.get(g.get("data-safe_div_label"))
        if rank is None:
            continue
        norm = 1.0 if hi == lo else (hi - rank) / (hi - lo)
        new_r = MIN_NODE_RADIUS + norm * (MAX_NODE_RADIUS - MIN_NODE_RADIUS)
        scale = new_r / DEFAULT_NODE_RADIUS
        cx = cy = None
        for circle in g.findall("svg:circle", ns):
            cx, cy = float(circle.get("cx")), float(circle.get("cy"))
            circle.set("r", f"{new_r:.2f}")
        if cx is None:
            continue
        for text in g.findall("svg:text", ns):
            x, y = float(text.get("x")), float(text.get("y"))
            text.set("x", f"{cx + (x - cx) * scale:.2f}")
            text.set("y", f"{cy + (y - cy) * scale:.2f}")
    return ET.tostring(root, encoding="unicode")


def mark_connectivity(svg_text):
    """Tag every node with data-connected="true"/"false" so the report can
    hide nodes without edges."""
    try:
        root = ET.fromstring(svg_text)
    except ET.ParseError as exc:
        logging.warning(f"Could not parse STRING-db SVG for connectivity: {exc}")
        return svg_text
    ns = {"svg": SVG_NS}
    connected = set()
    for edge in root.findall(".//svg:g[@class='nwlinkwrapper']", ns):
        m = re.match(r"edge\.(\d+)\.(\d+)", edge.get("id") or "")
        if m:
            connected.update(m.groups())
    for g in root.findall(".//svg:g[@class='nwnodecontainer']", ns):
        node_id = (g.get("id") or "").removeprefix("node.")
        g.set("data-connected", "true" if node_id in connected else "false")
    return ET.tostring(root, encoding="unicode")


def edge_legend(svg_text):
    """Edge evidence channels that occur in this network, legend order."""
    return [(color, label) for color, label in EDGE_COLOR_LEGEND if color in svg_text]


def prepare_svg(svg_path, rank_by_name):
    """Network SVG ready to embed, or None when there is no network."""
    if not svg_path or not os.path.exists(svg_path) or os.path.getsize(svg_path) == 0:
        return None
    with open(svg_path) as fh:
        svg = fh.read()
    svg = resize_nodes_by_rank(svg, rank_by_name)
    svg = mark_connectivity(svg)
    return {
        "svg": svg,
        "edge_legend": edge_legend(svg),
        "has_isolated_nodes": 'data-connected="false"' in svg,
    }
