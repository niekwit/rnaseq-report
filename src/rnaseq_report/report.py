"""Build the report from DESeq2 results, VST matrices and STRING-db outputs."""

import logging
import os
from collections import Counter
from dataclasses import dataclass, field

from .html.render import render
from .io import (
    column_values,
    load_mapping_rates,
    load_results,
    load_vst,
    read_samples,
    subset,
)
from .species import taxon_id_for
from .views import deseq2, samples as samples_views, string_panel


@dataclass
class ResultSet:
    """One tab of the report: DESeq2 tables of one kind (e.g. genes,
    transcripts, transposable elements), one per comparison."""

    id: str
    label: str
    results: list
    # Column whose values each get their own tab, e.g. "class" when a table
    # holds host and viral genes. A column with one value gives one tab.
    split: str = None


@dataclass
class VstSet:
    id: str
    label: str
    path: str
    # Regular expression; only rows whose feature id matches it are used.
    id_pattern: str = None


@dataclass
class ReportInput:
    samples: str
    result_sets: list
    vst_sets: list = field(default_factory=list)
    string_metas: list = field(default_factory=list)
    species: str = None
    fdr: float = 0.05
    lfc: float = 0.0
    title: str = "RNA-seq results"
    mapping_rates: str = None


def _looks_like_genes(ids):
    """True when most ids are Ensembl ids, so gene links make sense."""
    ids = list(ids)
    if not ids:
        return False
    ens = sum(1 for i in ids if str(i).upper().startswith("ENS"))
    return ens >= 0.5 * len(ids)


def _counts(table, fdr, lfc):
    tested = table.dropna(subset=["padj", "log2FoldChange"])
    sig = tested["padj"] < fdr
    return {
        "n_tested": int(len(tested)),
        "n_up": int((sig & (tested["log2FoldChange"] > lfc)).sum()),
        "n_down": int((sig & (tested["log2FoldChange"] < -lfc)).sum()),
    }


def _tabs(rs, sheet):
    """The tabs of one result set: one, or with rs.split one per value of
    that column (largest first), each with its comparisons' rows."""
    loaded = [load_results(path, sheet) for path in rs.results]
    if not rs.split:
        return [{"id": rs.id, "label": rs.label, "value": None, "comparisons": loaded}]
    values = {c.path: column_values(c, rs.split) for c in loaded}
    sizes = Counter()
    for v in values.values():
        sizes.update(v)
    if len(sizes) < 2:
        # e.g. no viral genome: every row has the same class
        return [{"id": rs.id, "label": rs.label, "value": None, "comparisons": loaded}]
    tabs = []
    for value, _ in sorted(sizes.items(), key=lambda kv: -kv[1]):
        comps = [subset(c, values[c.path] == value) for c in loaded]
        comps = [c for c in comps if len(c.table)]
        tabs.append(
            {
                "id": deseq2.slugify(f"{rs.id}-{value or 'NA'}"),
                "label": f"{rs.label}: {value or 'NA'}",
                "value": value,
                "comparisons": comps,
            }
        )
    logging.info(f"Split {rs.id} by {rs.split}: {', '.join(t['label'] for t in tabs)}")
    return tabs


def _meta_fits(meta, split, value):
    """Whether a STRING-db output belongs to a tab. In a split set it must
    have been run with a filter on that tab's value of the split column."""
    if value is None:
        return True
    return (meta.get("filter") or {}).get(split) == value


def build(spec, output):
    """Write the HTML report for a ReportInput to output."""
    sheet = read_samples(spec.samples)
    taxon_id = taxon_id_for(spec.species)
    if spec.species and taxon_id is None:
        logging.warning(f"Unknown species {spec.species!r}: no STRING-db gene info")

    metas = {}
    for path in spec.string_metas:
        meta = string_panel.load_meta(path)
        key = (meta["set"], meta["comparison"], meta["direction"])
        metas.setdefault(key, []).append(meta)
    used_metas = set()

    sets, payloads, keys = [], {}, set()
    for rs in spec.result_sets:
        for tab in _tabs(rs, sheet):
            comparisons, gene_links = [], None
            for comp in tab["comparisons"]:
                if gene_links is None:
                    gene_links = _looks_like_genes(comp.table["id"].head(1000))
                key = deseq2.slugify(f"{tab['id']}--{comp.name}")
                base, k = key, 2
                while key in keys:
                    key, k = f"{base}-{k}", k + 1
                keys.add(key)
                payloads[key] = deseq2.encode(deseq2.comparison_payload(comp, sheet))
                string = {}
                for direction in ("up", "down"):
                    for n, meta in enumerate(
                        metas.get((rs.id, comp.name, direction), [])
                    ):
                        if _meta_fits(meta, rs.split, tab["value"]):
                            used_metas.add((rs.id, comp.name, direction, n))
                            string[direction] = deseq2.string_view(
                                comp, meta, spec.fdr, spec.lfc
                            )
                            break
                comparisons.append(
                    {
                        "key": key,
                        "name": comp.name,
                        **_counts(comp.table, spec.fdr, spec.lfc),
                        "string": string,
                    }
                )
                logging.info(f"Added {tab['id']}/{comp.name}")
            sets.append(
                {
                    "id": tab["id"],
                    "label": tab["label"],
                    "gene_links": bool(gene_links),
                    "taxon_id": taxon_id if gene_links else None,
                    "comparisons": comparisons,
                }
            )

    for key, group in sorted(metas.items()):
        for n in range(len(group)):
            if (*key, n) not in used_metas:
                logging.warning(
                    f"STRING-db output for {key} (filter {group[n].get('filter')}) "
                    "matches no results tab"
                )

    samples_data, vst_cache = [], {}
    for vs in spec.vst_sets:
        if vs.path not in vst_cache:
            vst_cache[vs.path] = load_vst(vs.path)
        vst = vst_cache[vs.path]
        if vs.id_pattern:
            vst = vst[vst.index.str.contains(vs.id_pattern, regex=True)]
            logging.info(
                f"VST {vs.id}: {len(vst)} rows with ids matching {vs.id_pattern!r}"
            )
            if vst.empty:
                raise ValueError(
                    f"No rows of {vs.path} have ids matching {vs.id_pattern!r}"
                )
        view = samples_views.samples_view(vst, sheet)
        samples_data.append({"id": vs.id, "label": vs.label, **view})
        logging.info(f"Added sample QC for {vs.label} ({view['n_rows']} rows)")

    mapping = None
    if spec.mapping_rates:
        mapping = load_mapping_rates(spec.mapping_rates, sheet)
        logging.info(f"Added mapping rates of {len(mapping['samples'])} samples")

    page = render(
        spec.title,
        {
            "title": spec.title,
            "fdr": spec.fdr,
            "lfc": spec.lfc,
            "sets": sets,
            "samples": samples_data,
            "mapping_rates": mapping,
        },
        payloads,
    )
    out_dir = os.path.dirname(output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(output, "w", encoding="utf-8") as fh:
        fh.write(page)
    logging.info(f"Wrote {output} ({len(page) / 1e6:.1f} MB)")
    return output
