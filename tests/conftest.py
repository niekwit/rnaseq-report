import os

import pytest

FIXTURES = os.path.join(os.path.dirname(__file__), "fixtures")


def fixture(*parts):
    return os.path.join(FIXTURES, *parts)


@pytest.fixture
def samples_csv():
    return fixture("samples.csv")


@pytest.fixture
def star_csvs():
    return [fixture("star_deseq2", f"{t}_vs_WT.csv") for t in ("KO", "OE")]


@pytest.fixture
def salmon_csvs():
    return [fixture("salmon_transcript", f"{t}_vs_WT.csv") for t in ("KO", "OE")]


@pytest.fixture
def te_csvs():
    return [fixture("te", f"{t}_vs_WT_te.csv") for t in ("KO", "OE")]


@pytest.fixture
def vst_path():
    return fixture("vst.csv.gz")


@pytest.fixture
def string_meta():
    return fixture("stringdb", "genes", "KO_vs_WT", "up", "meta.json")


@pytest.fixture
def mapping_rates_csv():
    return fixture("mapping_rates.csv")


@pytest.fixture
def viral_csvs():
    return [fixture("star_deseq2_viral", f"{t}_vs_WT.csv") for t in ("KO", "OE")]


@pytest.fixture
def viral_vst():
    return fixture("star_deseq2_viral", "vst.csv.gz")
