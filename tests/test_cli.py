import base64
import gzip
import json
import re

import pytest

from rnaseq_report import __version__
from rnaseq_report.cli import main
from test_render import report_data


def payload(page, key):
    match = re.search(rf'id="payload-{re.escape(key)}">(.*?)</script>', page, re.S)
    return json.loads(gzip.decompress(base64.b64decode(match.group(1))))


@pytest.fixture
def built_report(
    tmp_path, samples_csv, star_csvs, salmon_csvs, te_csvs, vst_path, string_meta
):
    out = tmp_path / "sub" / "report.html"
    main(
        ["build", "--samples", samples_csv, "--species", "hg38",
         "--fdr", "0.05", "--lfc", "0.5", "--title", "Test report",
         "--results", "genes", "Genes", *star_csvs,
         "--results", "transcripts", "Transcripts", *salmon_csvs,
         "--results", "te", "Transposable elements", *te_csvs,
         "--vst", "genes", "Genes", vst_path,
         "--string", string_meta,
         "--output", str(out)]
    )  # fmt: skip
    return out.read_text(encoding="utf-8")


def test_build(built_report):
    data = report_data(built_report)
    assert data["title"] == "Test report"
    assert [s["id"] for s in data["sets"]] == ["genes", "transcripts", "te"]
    genes, transcripts, te = data["sets"]
    assert [c["name"] for c in genes["comparisons"]] == ["KO_vs_WT", "OE_vs_WT"]
    assert genes["gene_links"] and genes["taxon_id"] == 9606
    assert not te["gene_links"] and te["taxon_id"] is None

    ko = genes["comparisons"][0]
    assert (ko["n_up"], ko["n_down"]) == (25, 20)
    assert set(ko["string"]) == {"up"}
    assert genes["comparisons"][1]["string"] == {}
    assert transcripts["comparisons"][0]["string"] == {}

    assert len(data["samples"]) == 1
    for s in data["sets"]:
        for c in s["comparisons"]:
            p = payload(built_report, c["key"])
            assert len(p["columns"]["label"]) > 0


def test_build_rejects_set_without_csv(tmp_path, samples_csv):
    with pytest.raises(SystemExit):
        main(
            ["build", "--samples", samples_csv, "--results", "genes", "Genes",
             "--output", str(tmp_path / "r.html")]
        )  # fmt: skip


def test_string_db_empty(tmp_path, star_csvs):
    # thresholds nothing passes: no network access, empty outputs
    main(
        ["string-db", "--results", star_csvs[0], "--direction", "up",
         "--species", "hg38", "--fdr", "1e-300", "--lfc", "50",
         "--outdir", str(tmp_path), "--log", str(tmp_path / "log.txt")]
    )  # fmt: skip
    meta = json.loads((tmp_path / "meta.json").read_text())
    assert meta["n_genes"] == 0 and meta["comparison"] == "KO_vs_WT"
    assert "No significant genes" in (tmp_path / "log.txt").read_text()


def test_version(capsys):
    with pytest.raises(SystemExit):
        main(["--version"])
    assert capsys.readouterr().out.strip() == __version__


def _meta_with_filter(tmp_path, string_meta, flt):
    meta = json.loads(open(string_meta).read())
    meta["filter"] = flt
    path = tmp_path / f"meta_{len(flt)}.json"
    path.write_text(json.dumps(meta))
    return str(path)


def test_build_split_viral(tmp_path, samples_csv, viral_csvs, viral_vst, string_meta):
    out = tmp_path / "report.html"
    host_meta = _meta_with_filter(tmp_path, string_meta, {"class": "hg38"})
    main(
        ["build", "--samples", samples_csv, "--species", "hg38", "--lfc", "0.5",
         "--results", "genes", "Genes", *viral_csvs,
         "--split", "genes", "class",
         "--vst", "all", "All features", viral_vst,
         "--vst", "host", "Host genes", viral_vst,
         "--vst-filter", "host", "^ENS",
         "--string", host_meta,
         "--output", str(out)]
    )  # fmt: skip
    page = out.read_text(encoding="utf-8")
    data = report_data(page)
    host, viral = data["sets"]
    assert (host["id"], host["label"]) == ("genes-hg38", "Genes: hg38")
    assert viral["label"] == "Genes: Human betaherpesvirus 5"
    assert host["gene_links"] and not viral["gene_links"]
    assert (host["comparisons"][0]["n_up"], host["comparisons"][0]["n_down"]) == (
        25,
        20,
    )
    assert viral["comparisons"][0]["n_up"] == 6
    assert viral["comparisons"][0]["n_tested"] == 8
    # STRING-db run on host genes only shows in the host tab only
    assert set(host["comparisons"][0]["string"]) == {"up"}
    assert viral["comparisons"][0]["string"] == {}
    p = payload(page, viral["comparisons"][0]["key"])
    assert p["columns"]["id"][0] == "HHV5wtgp001"
    assert len(p["counts"]["values"][0]) == 8

    assert [(s["label"], s["n_rows"]) for s in data["samples"]] == [
        ("All features", 408),
        ("Host genes", 400),
    ]


def test_split_with_one_value_keeps_one_tab(
    tmp_path, samples_csv, star_csvs, string_meta
):
    # rna-seq-star-deseq2 without a viral genome: every row is class hg38
    out = tmp_path / "report.html"
    host_meta = _meta_with_filter(tmp_path, string_meta, {"class": "hg38"})
    main(
        ["build", "--samples", samples_csv, "--lfc", "0.5",
         "--results", "genes", "Genes", *star_csvs, "--split", "genes", "class",
         "--string", host_meta, "--output", str(out)]
    )  # fmt: skip
    (genes,) = report_data(out.read_text(encoding="utf-8"))["sets"]
    assert (genes["id"], genes["label"]) == ("genes", "Genes")
    assert set(genes["comparisons"][0]["string"]) == {"up"}


def test_unfiltered_string_meta_not_shown_in_split_tab(
    tmp_path, samples_csv, viral_csvs, string_meta
):
    out = tmp_path / "report.html"
    main(
        ["build", "--samples", samples_csv,
         "--results", "genes", "Genes", *viral_csvs, "--split", "genes", "class",
         "--string", string_meta, "--output", str(out)]
    )  # fmt: skip
    sets = report_data(out.read_text(encoding="utf-8"))["sets"]
    assert all(c["string"] == {} for s in sets for c in s["comparisons"])


def test_split_and_vst_filter_need_known_ids(
    tmp_path, samples_csv, star_csvs, vst_path
):
    base = ["build", "--samples", samples_csv, "--results", "genes", "Genes",
            *star_csvs, "--output", str(tmp_path / "r.html")]  # fmt: skip
    with pytest.raises(SystemExit):
        main(base + ["--split", "nope", "class"])
    with pytest.raises(SystemExit):
        main(base + ["--vst", "a", "A", vst_path, "--vst-filter", "b", "^ENS"])
    with pytest.raises(ValueError, match="No rows"):
        main(base + ["--vst", "a", "A", vst_path, "--vst-filter", "a", "^XYZ"])


def test_string_db_filter_option(tmp_path, viral_csvs):
    main(
        ["string-db", "--results", viral_csvs[0], "--direction", "up",
         "--species", "hg38", "--fdr", "1e-300", "--lfc", "50",
         "--filter", "class=hg38", "--outdir", str(tmp_path)]
    )  # fmt: skip
    assert json.loads((tmp_path / "meta.json").read_text())["filter"] == {
        "class": "hg38"
    }
    with pytest.raises(SystemExit):
        main(
            ["string-db", "--results", viral_csvs[0], "--direction", "up",
             "--species", "hg38", "--filter", "class", "--outdir", str(tmp_path)]
        )  # fmt: skip


def test_mapping_rates_without_vst(tmp_path, samples_csv, star_csvs, mapping_rates_csv):
    out = tmp_path / "report.html"
    main(
        ["build", "--samples", samples_csv, "--results", "genes", "Genes", *star_csvs,
         "--mapping-rates", mapping_rates_csv, "--output", str(out)]
    )  # fmt: skip
    data = report_data(out.read_text(encoding="utf-8"))
    assert data["samples"] == []
    assert len(data["mapping_rates"]["samples"]) == 9
