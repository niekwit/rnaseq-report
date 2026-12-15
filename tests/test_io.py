import pandas as pd
import pytest

from rnaseq_report.io import load_results, load_vst, read_samples
from rnaseq_report.species import taxon_id_for


def test_read_samples_drops_single_level_factor(samples_csv):
    sheet = read_samples(samples_csv)
    assert sheet.samples[:3] == ["WT_1", "WT_2", "WT_3"]
    # treatment has one level, so the condition is the genotype alone,
    # as the workflows' deseq2.R builds `comb`
    assert sheet.condition["KO_2"] == "KO"
    assert sheet.batch["WT_2"] == "2"
    assert sheet.conditions_in_order() == ["WT", "KO", "OE"]
    assert sheet.conditions_in_order(["OE_1", "WT_1"]) == ["WT", "OE"]


def test_read_samples_combines_two_factors(tmp_path):
    path = tmp_path / "samples.csv"
    path.write_text(
        "sample,genotype,treatment,reference\n"
        "a,WT,ctrl,yes\nb,WT,drug,no\nc,KO,ctrl,no\n"
    )
    assert read_samples(path).condition == {
        "a": "WT_ctrl",
        "b": "WT_drug",
        "c": "KO_ctrl",
    }


def test_read_samples_condition_column(tmp_path):
    path = tmp_path / "samples.csv"
    path.write_text("sample,condition,reference\na,WT,yes\nb,KO,no\n")
    assert read_samples(path).condition == {"a": "WT", "b": "KO"}


def test_star_deseq2_flavour(star_csvs, samples_csv):
    comp = load_results(star_csvs[0], read_samples(samples_csv))
    assert comp.name == "KO_vs_WT"
    assert comp.id_column == "ensembl_gene_id"
    # apeglm shrinkage: no `stat` column
    assert comp.stats == ["baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"]
    assert comp.extra_columns == ["class", "lfc_shrinkage"]
    assert list(comp.counts.columns) == ["WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3"]
    assert comp.table.loc[0, "label"] == "TP53"
    # missing or empty gene names fall back to the id
    assert comp.table.loc[10, "label"] == comp.table.loc[10, "id"]
    assert comp.table.loc[11, "label"] == comp.table.loc[11, "id"]
    assert comp.table["padj"].isna().sum() == 15


def test_salmon_transcript_flavour(salmon_csvs, samples_csv):
    comp = load_results(salmon_csvs[1], read_samples(samples_csv))
    assert comp.name == "OE_vs_WT"
    assert comp.id_column == "ensembl_transcript_id"
    assert comp.table["id"].iloc[0].startswith("ENST")
    assert "stat" in comp.stats
    # the gene id is kept as an extra column next to the transcript id
    assert comp.extra_columns == ["ensembl_gene_id"]
    assert list(comp.counts.columns) == ["WT_1", "WT_2", "WT_3", "OE_1", "OE_2", "OE_3"]


def test_te_flavour(te_csvs, samples_csv):
    comp = load_results(te_csvs[0], read_samples(samples_csv))
    assert comp.table["id"].iloc[0] == "L1Md_T_0:L1:LINE"
    assert (comp.table["label"] == comp.table["id"]).all()
    assert comp.table["padj"].isna().sum() == 15  # quoted "NA" read as missing
    assert len(comp.counts.columns) == 9


def test_without_samples_no_counts(star_csvs):
    comp = load_results(star_csvs[0])
    assert comp.counts.shape[1] == 0
    # count columns then pass through as extra columns
    assert "KO_1" in comp.extra_columns


def test_name_from_file_without_contrast_column(tmp_path, star_csvs):
    df = pd.read_csv(star_csvs[0]).drop(columns="contrast_name")
    path = tmp_path / "A_vs_B.csv"
    df.to_csv(path, index=False)
    assert load_results(str(path)).name == "A_vs_B"


def test_missing_required_columns(tmp_path):
    path = tmp_path / "bad.csv"
    path.write_text("ensembl_gene_id,baseMean\nENSG1,3\n")
    with pytest.raises(ValueError, match="log2FoldChange"):
        load_results(str(path))


def test_load_vst(vst_path):
    vst = load_vst(vst_path)
    assert vst.shape == (400, 9)
    assert vst.index[0] == "ENSG00000000001"


@pytest.mark.parametrize(
    "name,taxon",
    [
        ("hg38", 9606),
        ("GRCh38", 9606),
        ("human", 9606),
        ("mm39", 10090),
        ("mm38", 10090),
        ("x", None),
    ],
)
def test_taxon_ids(name, taxon):
    assert taxon_id_for(name) == taxon


def test_parse_filter():
    from rnaseq_report.io import parse_filter

    assert parse_filter("class=hg38") == ("class", "hg38")
    assert parse_filter("class=Human betaherpesvirus 5")[1] == (
        "Human betaherpesvirus 5"
    )
    with pytest.raises(ValueError):
        parse_filter("class")


def test_filter_rows(viral_csvs, samples_csv):
    from rnaseq_report.io import filter_rows

    comp = load_results(viral_csvs[0], read_samples(samples_csv))
    assert len(comp.table) == 408
    host = filter_rows(comp, [("class", "hg38")])
    assert len(host.table) == len(host.counts) == 400
    assert host.table["id"].str.startswith("ENSG").all()
    viral = filter_rows(comp, [("class", "Human betaherpesvirus 5")])
    assert list(viral.table["label"][:2]) == ["HHV5wtgp001", "HHV5wtgp002"]
    assert viral.counts.index.tolist() == list(range(8))
    with pytest.raises(ValueError, match="no column"):
        filter_rows(comp, [("nope", "x")])


def test_load_mapping_rates(mapping_rates_csv, samples_csv):
    from rnaseq_report.io import load_mapping_rates

    rates = load_mapping_rates(mapping_rates_csv, read_samples(samples_csv))
    assert rates["samples"][:3] == ["WT_1", "WT_2", "WT_3"]
    assert "Undetermined" not in rates["samples"]  # not in the sheet
    assert rates["conditions"][3] == "KO" and rates["rates"][-1] == 61.5
    assert rates["batches"][:2] == ["1", "2"]


def test_load_mapping_rates_needs_columns(tmp_path, samples_csv):
    from rnaseq_report.io import load_mapping_rates

    bad = tmp_path / "rates.csv"
    bad.write_text("sample,rate\nWT_1,90\n")
    with pytest.raises(ValueError, match="mapping_rate"):
        load_mapping_rates(str(bad), read_samples(samples_csv))
