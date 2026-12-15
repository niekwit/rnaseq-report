import json
import os

import pandas as pd
import pytest

from rnaseq_report import string_db
from rnaseq_report.io import load_results


class FakeClient:
    """Stands in for StringClient: maps every gene except those starting
    with "GENE3" and records what was sent."""

    def __init__(self):
        self.calls = {}

    def version(self):
        return "12.0"

    def map_ids(self, identifiers):
        self.calls["map_ids"] = list(identifiers)
        known = [g for g in identifiers if not g.startswith("GENE3")]
        return pd.DataFrame(
            {
                "query_gene": known,
                "string_id": [f"9606.ENSP_{g}" for g in known],
                "preferred_name": known,
            }
        )

    def enrichment(self, string_ids, background_ids=None):
        self.calls["enrichment"] = (list(string_ids), background_ids)
        return pd.DataFrame(
            {
                "category": ["Process", "KEGG"],
                "term": ["GO:0006915", "hsa04115"],
                "description": ["apoptotic process", "p53 signaling pathway"],
                "inputGenes": [string_ids[0], string_ids[1]],
                "preferredNames": ["TP53", "GENE24"],
                "fdr": [0.001, 0.2],
            }
        )

    def network_svg(self, string_ids):
        self.calls["network_svg"] = list(string_ids)
        return "<svg></svg>"


def test_select_genes(star_csvs):
    table = load_results(star_csvs[0]).table
    up = string_db.select_genes(table, "up", 0.05, 0.5)
    down = string_db.select_genes(table, "down", 0.05, 0.5)
    assert len(up) == 25 and len(down) == 20
    assert up["label"].iloc[0] == "TP53"
    assert up["padj"].is_monotonic_increasing
    assert (down["log2FoldChange"] < -0.5).all()
    with pytest.raises(ValueError):
        string_db.select_genes(table, "sideways", 0.05, 0.5)


def test_run_tested_background(star_csvs, tmp_path):
    client = FakeClient()
    meta = string_db.run(
        star_csvs[0],
        "up",
        "hg38",
        0.05,
        0.5,
        str(tmp_path),
        top_genes=3,
        client=client,
    )
    assert meta["comparison"] == "KO_vs_WT"
    assert meta["taxon_id"] == 9606
    assert meta["n_genes"] == 25
    assert meta["n_network_genes"] == 3
    assert meta["n_terms"] == 1  # the term with fdr 0.2 is dropped
    assert meta["string_version"] == "12.0"

    # background: every tested gene, not only the selected ones
    assert len(client.calls["map_ids"]) > meta["n_genes"]
    sent, background = client.calls["enrichment"]
    assert background is not None and len(background) > len(sent)
    assert sent[0] == "9606.ENSP_TP53"
    assert len(client.calls["network_svg"]) == 3

    for name in ("enrichment.csv", "network.svg", "id_mapping.csv", "meta.json"):
        assert os.path.getsize(tmp_path / name) > 0
    assert (tmp_path / "string_version.txt").read_text() == "12.0\n"
    assert json.loads((tmp_path / "meta.json").read_text()) == meta
    terms = pd.read_csv(tmp_path / "enrichment.csv")
    assert list(terms["description"]) == ["apoptotic process"]


def test_run_genome_background(star_csvs, tmp_path):
    client = FakeClient()
    meta = string_db.run(
        star_csvs[0],
        "down",
        "mouse",
        0.05,
        0.5,
        str(tmp_path),
        background="genome",
        client=client,
    )
    assert meta["taxon_id"] == 10090
    assert len(client.calls["map_ids"]) == meta["n_genes"] == 20
    assert client.calls["enrichment"][1] is None


def test_run_no_significant_genes(star_csvs, tmp_path):
    class NoCalls:
        def __getattr__(self, name):
            raise AssertionError(f"STRING-db must not be queried ({name})")

    meta = string_db.run(
        star_csvs[0], "up", "hg38", 1e-300, 50, str(tmp_path), client=NoCalls()
    )
    assert meta["n_genes"] == 0
    assert os.path.getsize(tmp_path / "network.svg") == 0
    assert pd.read_csv(tmp_path / "enrichment.csv").empty
    assert json.loads((tmp_path / "meta.json").read_text())["n_genes"] == 0


def test_run_unknown_species(star_csvs, tmp_path):
    with pytest.raises(ValueError, match="Unknown species"):
        string_db.run(star_csvs[0], "up", "zebrafish", 0.05, 0.5, str(tmp_path))


def test_run_with_filter(viral_csvs, tmp_path):
    client = FakeClient()
    meta = string_db.run(
        viral_csvs[0],
        "up",
        "hg38",
        0.05,
        0.5,
        str(tmp_path),
        filters=[("class", "hg38")],
        client=client,
    )
    assert meta["filter"] == {"class": "hg38"}
    assert meta["n_genes"] == 25  # the six significant viral genes are left out
    # neither the query nor the background holds viral genes
    assert not any(g.startswith("HHV5") for g in client.calls["map_ids"])
    unfiltered = string_db.run(
        viral_csvs[0], "up", "hg38", 0.05, 0.5, str(tmp_path / "all"),
        client=FakeClient(),
    )  # fmt: skip
    assert unfiltered["n_genes"] == 31 and unfiltered["filter"] == {}
