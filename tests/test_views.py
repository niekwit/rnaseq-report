import os
import base64
import gzip
import json
import math

import numpy as np
import pandas as pd

from rnaseq_report.io import load_results, load_vst, read_samples
from rnaseq_report.views import deseq2, samples, string_panel


def test_round_significant():
    out = deseq2.round_significant(
        [123456.789, 0.000123456, -1.23456, 0, np.nan, 1e-305]
    )
    assert out[:4] == [123500.0, 0.0001235, -1.235, 0.0]
    assert out[4] is None
    assert out[5] == 1e-305  # too small to scale, left as is


def test_payload_roundtrip(star_csvs, samples_csv):
    sheet = read_samples(samples_csv)
    comp = load_results(star_csvs[0], sheet)
    payload = deseq2.comparison_payload(comp, sheet)
    decoded = json.loads(gzip.decompress(base64.b64decode(deseq2.encode(payload))))
    assert decoded["stats"] == comp.stats
    assert decoded["columns"]["label"][0] == "TP53"
    assert decoded["columns"]["padj"][-1] is None
    assert decoded["counts"]["conditions"] == ["WT"] * 3 + ["KO"] * 3
    assert len(decoded["counts"]["values"][0]) == len(comp.table)
    assert decoded["columns"]["lfc_shrinkage"][0] == "True"


def test_string_view(star_csvs, samples_csv, string_meta):
    comp = load_results(star_csvs[0], read_samples(samples_csv))
    meta = string_panel.load_meta(string_meta)
    view = deseq2.string_view(comp, meta, 0.05, 0.5)
    assert [t["label"] for t in view["terms"]] == [
        "apoptotic process (FDR=0.001)",
        "p53 signaling pathway (FDR=0.01)",
    ]
    assert view["terms"][0]["direction"] == "up"
    assert view["row_by_name"]["TP53"] == 0
    assert "log2FC" in view["hover_by_name"]["MYC"]
    svg = view["svg"]
    # bubble overlays are stripped by string-db, not here; resizing and
    # connectivity marks are added here
    assert 'data-connected="false"' in svg["svg"]  # MDM2 has no edges
    assert svg["has_isolated_nodes"]
    assert [label for _, label in svg["edge_legend"]] == ["Databases", "Experiments"]


def test_resize_nodes_by_rank():
    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg">'
        '<g class="nwnodecontainer" id="node.0" data-safe_div_label="A">'
        '<circle cx="0" cy="0" r="20"/><text x="25" y="0">A</text></g>'
        '<g class="nwnodecontainer" id="node.1" data-safe_div_label="B">'
        '<circle cx="100" cy="0" r="20"/><text x="125" y="0">B</text></g></svg>'
    )
    out = string_panel.resize_nodes_by_rank(svg, {"A": 1, "B": 2})
    assert 'r="32.00"' in out and 'r="12.00"' in out
    assert 'x="40.00"' in out  # label moved with the bigger circle


def test_pca_matches_prcomp_definition(vst_path, samples_csv):
    vst = load_vst(vst_path)
    view = samples.samples_view(vst, read_samples(samples_csv))
    pca = view["pca"]
    assert pca["ntop"] == 400  # fewer rows than DESeq2's ntop of 500
    assert len(pca["coords"]) == 4
    # percentVar as plotPCA: variance of each PC over the total
    x = vst.loc[vst.var(axis=1).sort_values(ascending=False).index[:500]].T.to_numpy()
    x = x - x.mean(axis=0)
    sv = np.linalg.svd(x, compute_uv=False)
    expected = 100 * sv**2 / (sv**2).sum()
    assert np.allclose(pca["percent_var"], np.round(expected[:4], 2))
    # the KO and OE effects separate along PC1
    pc1 = dict(zip(view["samples"], pca["coords"][0]))
    assert np.sign(pc1["KO_1"]) != np.sign(pc1["OE_1"])


def test_distances(vst_path, samples_csv):
    view = samples.samples_view(load_vst(vst_path), read_samples(samples_csv))
    d = np.array(view["distances"]["matrix"])
    assert d.shape == (9, 9)
    assert np.allclose(np.diag(d), 0)
    assert sorted(view["distances"]["order"]) == list(range(9))
    # replicates cluster together
    order = [view["samples"][k][:2] for k in view["distances"]["order"]]
    groups = [order[i : i + 3] for i in (0, 3, 6)]
    assert all(len(set(g)) == 1 for g in groups)


def test_samples_view_ignores_samples_not_in_sheet(tmp_path, vst_path, samples_csv):
    vst = load_vst(vst_path)
    vst["extra"] = 1.0
    view = samples.samples_view(vst, read_samples(samples_csv))
    assert "extra" not in view["samples"]
    assert not math.isnan(view["pca"]["percent_var"][0])


def test_load_terms_maps_preferred_names(tmp_path):
    enrichment = tmp_path / "enrichment.csv"
    pd.DataFrame(
        {
            "category": ["Process"],
            "description": ["x"],
            "fdr": [0.01],
            "preferredNames": ["PSME3IP1,TP53"],
        }
    ).to_csv(enrichment, index=False)
    terms = string_panel.load_terms(str(enrichment), {"PSME3IP1": ["FAM192A"]})
    assert terms[0]["genes"] == ["FAM192A", "TP53"]


def test_load_meta_warns_about_missing_files(tmp_path, string_meta, caplog):
    import shutil

    src = os.path.dirname(string_meta)
    dst = tmp_path / "up"
    shutil.copytree(src, dst)
    with caplog.at_level("WARNING"):
        string_panel.load_meta(str(dst / "meta.json"))
    assert caplog.records == []  # complete output: no warning

    (dst / "network.svg").unlink()
    (dst / "enrichment.csv").write_text("")
    with caplog.at_level("WARNING"):
        string_panel.load_meta(str(dst / "meta.json"))
    messages = " ".join(r.getMessage() for r in caplog.records)
    assert "network.svg is missing or empty" in messages
    assert "enrichment.csv is missing or empty" in messages
    assert "id_mapping.csv" not in messages


def test_load_meta_quiet_without_genes(tmp_path, star_csvs):
    # an empty query writes empty files on purpose: no warning
    from rnaseq_report import string_db

    string_db.run(star_csvs[0], "up", "hg38", 1e-300, 50, str(tmp_path))
    import logging

    records = []
    handler = logging.Handler()
    handler.emit = records.append
    logging.getLogger().addHandler(handler)
    try:
        string_panel.load_meta(str(tmp_path / "meta.json"))
    finally:
        logging.getLogger().removeHandler(handler)
    assert [r for r in records if r.levelno >= logging.WARNING] == []
