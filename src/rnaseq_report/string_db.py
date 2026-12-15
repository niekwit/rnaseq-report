"""Query STRING-db for one DESeq2 comparison and direction (up or down).

Ported from crispr-screens' workflow/scripts/string_db.py, with two changes
for RNA-seq:

- genes are selected by padj and log2 fold change thresholds;
- the enrichment background is, by default, every gene DESeq2 tested
  (non-NA padj) rather than the whole genome, because only expressed genes
  can come out of a differential expression test.

Outputs, all in one directory:

- enrichment.csv     significant terms (STRING's own FDR < enrichment_fdr)
- network.svg        STRING network of the top genes (empty if none)
- id_mapping.csv     query_gene -> string_id, preferred_name for every gene
                     sent to STRING (the background, or the input genes)
- string_version.txt STRING version the queries used
- meta.json          what was run, read back by `rnaseq-report build`
"""

import io
import json
import logging
import os
import re
import time

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from . import __version__
from .io import filter_rows, load_results
from .species import taxon_id_for

STRING_API = "https://string-db.org/api"
CALLER_IDENTITY = f"rnaseq-report/{__version__}"
# STRING's enrichment endpoint is meant for gene sets of at most a few
# thousand genes; larger sets are cut to the most significant ones.
MAX_ENRICHMENT_GENES = 2000
MAPPING_CHUNK = 2000
ENRICHMENT_COLUMNS = [
    "category",
    "term",
    "number_of_genes",
    "number_of_genes_in_background",
    "ncbiTaxonId",
    "inputGenes",
    "preferredNames",
    "p_value",
    "fdr",
    "description",
]


def make_session():
    """requests session that retries like crispr-screens' string_db.py.

    STRING answers 400, not 429, when it is rate limiting, so 400 is
    retried too. allowed_methods must list POST, otherwise urllib3 does not
    retry it.
    """
    retry = Retry(
        total=5,
        backoff_factor=2,
        status_forcelist=[400, 429, 500, 502, 503, 504],
        allowed_methods=frozenset(["GET", "POST"]),
        raise_on_status=False,
    )
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=retry))
    return session


def select_genes(table, direction, fdr, lfc):
    """Significant rows of a normalised results table in one direction,
    most significant first."""
    if direction not in ("up", "down"):
        raise ValueError(f"direction must be 'up' or 'down', not {direction!r}")
    t = table.dropna(subset=["padj", "log2FoldChange"])
    if direction == "up":
        mask = (t["padj"] < fdr) & (t["log2FoldChange"] > lfc)
    else:
        mask = (t["padj"] < fdr) & (t["log2FoldChange"] < -lfc)
    return t[mask].sort_values("padj", kind="stable")


def _unique(values):
    seen = set()
    out = []
    for v in values:
        if v and v not in seen:
            seen.add(v)
            out.append(v)
    return out


class StringClient:
    """Thin wrapper over the STRING REST API calls this tool needs."""

    def __init__(self, taxon_id, session=None, pause=1.0):
        self.taxon_id = taxon_id
        self.session = session or make_session()
        # STRING asks API users to wait a second between calls.
        self.pause = pause

    def _post(self, endpoint, data):
        data = {**data, "caller_identity": CALLER_IDENTITY}
        response = self.session.post(f"{STRING_API}/{endpoint}", data=data, timeout=120)
        time.sleep(self.pause)
        if response.status_code != 200:
            raise RuntimeError(
                f"STRING-db {endpoint} failed with status "
                f"{response.status_code}: {response.text[:500]}"
            )
        return response.text

    def version(self):
        response = self.session.get(f"{STRING_API}/json/version", timeout=60)
        if response.status_code != 200:
            raise RuntimeError(
                f"STRING-db version request failed with status {response.status_code}"
            )
        return response.json()[0]["string_version"]

    def map_ids(self, identifiers):
        """query_gene -> string_id, preferred_name, best match only.
        Identifiers STRING does not know are left out."""
        frames = []
        for start in range(0, len(identifiers), MAPPING_CHUNK):
            chunk = identifiers[start : start + MAPPING_CHUNK]
            text = self._post(
                "tsv/get_string_ids",
                {
                    # "%0d" as separator, as in STRING's own API examples.
                    "identifiers": "%0d".join(chunk),
                    "species": self.taxon_id,
                    "limit": 1,
                },
            )
            if not text.strip():
                continue
            df = pd.read_csv(io.StringIO(text), sep="\t")
            df["query_gene"] = [chunk[i] for i in df["queryIndex"]]
            frames.append(df)
        if not frames:
            return pd.DataFrame(columns=["query_gene", "string_id", "preferred_name"])
        df = pd.concat(frames, ignore_index=True)
        df = df.rename(
            columns={"stringId": "string_id", "preferredName": "preferred_name"}
        )
        return df[["query_gene", "string_id", "preferred_name"]].drop_duplicates(
            "query_gene"
        )

    def enrichment(self, string_ids, background_ids=None):
        data = {"identifiers": "%0d".join(string_ids), "species": self.taxon_id}
        if background_ids:
            data["background_string_identifiers"] = "%0d".join(background_ids)
        text = self._post("tsv/enrichment", data)
        if not text.strip():
            return pd.DataFrame(columns=ENRICHMENT_COLUMNS)
        return pd.read_csv(io.StringIO(text), sep="\t")

    def network_svg(self, string_ids):
        text = self._post(
            "svg/network",
            {
                "identifiers": "%0d".join(string_ids),
                "species": self.taxon_id,
                # Without this, nodes with 3D structure data get a picture
                # inside the bubble, which looks like a meaningful border.
                "block_structure_pics_in_bubbles": 1,
            },
        )
        # STRING draws a gradient "3D bubble" circle on top of every node
        # and has no option to turn it off; strip it for flat nodes.
        return re.sub(r"<circle[^>]*fill='url\(#bubble_gradient[^']*'[^>]*/>", "", text)


def run(
    results,
    direction,
    species,
    fdr,
    lfc,
    outdir,
    top_genes=100,
    set_id="genes",
    background="tested",
    enrichment_fdr=0.05,
    filters=(),
    client=None,
):
    """Run the STRING-db queries for one comparison/direction and write the
    outputs described in the module docstring to outdir.

    filters: (column, value) pairs; only rows matching all of them are used,
    for both the gene selection and the tested-genes background. For example
    ("class", "hg38") keeps host genes when the table also holds viral genes.
    """
    taxon_id = taxon_id_for(species)
    if taxon_id is None:
        raise ValueError(f"Unknown species {species!r}; STRING-db needs human or mouse")
    if background not in ("tested", "genome"):
        raise ValueError("background must be 'tested' or 'genome'")
    os.makedirs(outdir, exist_ok=True)
    paths = {
        "enrichment": os.path.join(outdir, "enrichment.csv"),
        "svg": os.path.join(outdir, "network.svg"),
        "id_mapping": os.path.join(outdir, "id_mapping.csv"),
        "version": os.path.join(outdir, "string_version.txt"),
        "meta": os.path.join(outdir, "meta.json"),
    }

    filters = [tuple(f) for f in filters]
    comparison = load_results(results)
    if filters:
        n_all = len(comparison.table)
        comparison = filter_rows(comparison, filters)
        logging.info(
            f"Kept {len(comparison.table)} of {n_all} rows matching "
            + ", ".join(f"{c}={v}" for c, v in filters)
        )
    table = comparison.table
    selected = select_genes(table, direction, fdr, lfc)
    query_genes = _unique(selected["label"].astype(str))
    logging.info(
        f"{comparison.name} {direction}: {len(query_genes)} genes with padj < {fdr} "
        f"and |log2FC| > {lfc}"
    )

    meta = {
        "set": set_id,
        "comparison": comparison.name,
        "direction": direction,
        "filter": dict(filters),
        "results": os.path.abspath(results),
        "species": species,
        "taxon_id": taxon_id,
        "fdr": fdr,
        "lfc": lfc,
        "top_genes": top_genes,
        "background": background,
        "enrichment_fdr": enrichment_fdr,
        "n_genes": len(query_genes),
        "n_enrichment_genes": 0,
        "n_network_genes": 0,
        "n_terms": 0,
        "string_version": None,
        "tool_version": __version__,
    }

    if not query_genes:
        pd.DataFrame(columns=ENRICHMENT_COLUMNS).to_csv(
            paths["enrichment"], index=False
        )
        pd.DataFrame(columns=["query_gene", "string_id", "preferred_name"]).to_csv(
            paths["id_mapping"], index=False
        )
        open(paths["svg"], "w").close()
        with open(paths["version"], "w") as fh:
            fh.write("NA\n")
        with open(paths["meta"], "w") as fh:
            json.dump(meta, fh, indent=2)
        logging.warning("No significant genes; wrote empty STRING-db outputs")
        return meta

    client = client or StringClient(taxon_id)
    version = client.version()
    meta["string_version"] = version
    with open(paths["version"], "w") as fh:
        fh.write(f"{version}\n")

    if background == "tested":
        tested = _unique(table.dropna(subset=["padj"])["label"].astype(str))
        mapping = client.map_ids(tested)
    else:
        mapping = client.map_ids(query_genes)
    mapping.to_csv(paths["id_mapping"], index=False)
    string_id_of = dict(zip(mapping["query_gene"], mapping["string_id"]))
    logging.info(f"STRING-db resolved {len(mapping)} identifiers")

    input_ids = _unique(string_id_of.get(g) for g in query_genes)
    enrichment_ids = input_ids[:MAX_ENRICHMENT_GENES]
    network_ids = input_ids[:top_genes]
    meta["n_enrichment_genes"] = len(enrichment_ids)
    meta["n_network_genes"] = len(network_ids)

    if enrichment_ids:
        background_ids = (
            _unique(mapping["string_id"]) if background == "tested" else None
        )
        terms = client.enrichment(enrichment_ids, background_ids)
        if "fdr" in terms.columns:
            terms = terms[terms["fdr"] < enrichment_fdr]
        terms.to_csv(paths["enrichment"], index=False)
        meta["n_terms"] = len(terms)
        with open(paths["svg"], "w") as fh:
            fh.write(client.network_svg(network_ids))
    else:
        logging.warning("None of the selected genes are known to STRING-db")
        pd.DataFrame(columns=ENRICHMENT_COLUMNS).to_csv(
            paths["enrichment"], index=False
        )
        open(paths["svg"], "w").close()

    with open(paths["meta"], "w") as fh:
        json.dump(meta, fh, indent=2)
    logging.info(f"{meta['n_terms']} enriched terms written to {paths['enrichment']}")
    return meta
