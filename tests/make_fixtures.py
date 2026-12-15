"""Write the small synthetic test fixtures in tests/fixtures.

Each results CSV copies the column layout of one workflow's deseq2.R:

- star-deseq2: ensembl_gene_id, external_gene_name, class, DESeq2 stats
  without `stat` (apeglm shrinkage), lfc_shrinkage, counts, contrast_name
- salmon-deseq2 (transcript level): contrast_name first, transcript id,
  gene id, gene name, stats with `stat`, counts
- star-tetranscripts (TE table): written like R's write.csv, quoted, with
  TE ids and no gene names

Run from the repo root: python tests/make_fixtures.py
"""

import gzip
import json
import os

import numpy as np
import pandas as pd

OUT = os.path.join(os.path.dirname(__file__), "fixtures")
RNG = np.random.default_rng(1)
N = 400
SAMPLES = {
    "WT": ["WT_1", "WT_2", "WT_3"],
    "KO": ["KO_1", "KO_2", "KO_3"],
    "OE": ["OE_1", "OE_2", "OE_3"],
}
KNOWN = ["TP53", "MYC", "CDKN1A", "MDM2", "BAX", "GADD45A", "FAS", "BBC3", "PMAIP1"]


def stats(n, n_up=25, n_down=20):
    lfc = RNG.normal(0, 0.4, n)
    lfc[:n_up] = RNG.uniform(1, 4, n_up)
    lfc[n_up : n_up + n_down] = RNG.uniform(-4, -1, n_down)
    pvalue = RNG.uniform(0, 1, n)
    pvalue[: n_up + n_down] = 10 ** -RNG.uniform(4, 30, n_up + n_down)
    pvalue[0] = 0.0  # DESeq2 can report p-values of exactly zero
    padj = np.minimum(1, pvalue * n / (np.arange(n) + 1))
    padj[-15:] = np.nan  # independent filtering
    base = 10 ** RNG.uniform(0.5, 4, n)
    base[-3:] = 0.0
    return pd.DataFrame(
        {
            "baseMean": base,
            "log2FoldChange": lfc,
            "lfcSE": RNG.uniform(0.05, 0.6, n),
            "stat": lfc / 0.3,
            "pvalue": pvalue,
            "padj": padj,
        }
    )


def counts(base, lfc, samples, test):
    out = {}
    for s in samples:
        factor = 2 ** lfc if s.startswith(test) else 1.0
        out[s] = np.round(base * factor * RNG.uniform(0.8, 1.2, len(base)), 3)
    return pd.DataFrame(out)


def gene_ids(n, prefix="ENSG"):
    return [f"{prefix}{i:011d}" for i in range(1, n + 1)]


def gene_names(n):
    names = KNOWN + [f"GENE{i}" for i in range(len(KNOWN), n)]
    names = names[:n]
    names[10] = None  # missing annotation
    names[11] = ""
    return names


def star_deseq2(test):
    st = stats(N).drop(columns="stat")
    df = pd.DataFrame(
        {"ensembl_gene_id": gene_ids(N), "external_gene_name": gene_names(N)}
    )
    df["class"] = "hg38"
    df = pd.concat([df, st], axis=1)
    df["lfc_shrinkage"] = True
    samples = SAMPLES["WT"] + SAMPLES[test]
    df = pd.concat(
        [df, counts(st["baseMean"], st["log2FoldChange"], samples, test)], axis=1
    )
    df["contrast_name"] = f"{test}_vs_WT"
    df.to_csv(os.path.join(OUT, "star_deseq2", f"{test}_vs_WT.csv"), index=False)


def salmon_transcripts(test):
    n = N * 2
    st = stats(n)
    genes = gene_ids(N)
    names = gene_names(N)
    df = pd.DataFrame(
        {
            "contrast_name": f"{test}_vs_WT",
            "ensembl_transcript_id": [f"ENST{i:011d}" for i in range(1, n + 1)],
            "ensembl_gene_id": [genes[i // 2] for i in range(n)],
            "external_gene_name": [names[i // 2] for i in range(n)],
        }
    )
    df = pd.concat([df, st], axis=1)
    samples = SAMPLES["WT"] + SAMPLES[test]
    df = pd.concat(
        [df, counts(st["baseMean"], st["log2FoldChange"], samples, test)], axis=1
    )
    df = df[df["baseMean"] != 0]
    df.to_csv(os.path.join(OUT, "salmon_transcript", f"{test}_vs_WT.csv"), index=False)


def te_table(test):
    n = 120
    st = stats(n, 8, 6)
    families = [
        "L1Md_T:L1:LINE",
        "IAPEz-int:ERVK:LTR",
        "B2_Mm2:B2:SINE",
        "MERVL-int:ERVL:LTR",
    ]
    ids = [
        f"{families[i % 4].split(':')[0]}_{i}:{':'.join(families[i % 4].split(':')[1:])}"
        for i in range(n)
    ]
    df = pd.DataFrame({"contrast_name": f"{test}_vs_WT", "ensembl_gene_id": ids})
    df = pd.concat([df, st], axis=1)
    samples = (
        SAMPLES["WT"] + SAMPLES["KO"] + SAMPLES["OE"]
    )  # TE tables keep all samples
    df = pd.concat(
        [df, counts(st["baseMean"], st["log2FoldChange"], samples, test)], axis=1
    )
    df.to_csv(
        os.path.join(OUT, "te", f"{test}_vs_WT_te.csv"),
        index=False,
        quoting=2,
        na_rep="NA",
    )


def write_gz(df, path):
    """gzip with a fixed timestamp, so regenerating gives identical bytes."""
    with gzip.GzipFile(path, "wb", mtime=0) as fh:
        fh.write(df.to_csv(index=False).encode())


def vst():
    samples = [s for group in SAMPLES.values() for s in group]
    m = RNG.normal(8, 2, (N, 1)) + RNG.normal(0, 0.3, (N, len(samples)))
    m[:30, 3:6] += 2  # KO effect
    m[:30, 6:9] -= 1.5  # OE effect
    df = pd.DataFrame(m.round(4), columns=samples)
    df.insert(0, "ensembl_gene_id", gene_ids(N))
    write_gz(df, os.path.join(OUT, "vst.csv.gz"))


def sample_sheet():
    rows = []
    for genotype, samples in SAMPLES.items():
        for k, s in enumerate(samples):
            rows.append(
                {
                    "sample": s,
                    "genotype": genotype,
                    "treatment": "None",
                    "reference": "yes" if genotype == "WT" else "no",
                    "batch": k % 2 + 1,
                }
            )
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "samples.csv"), index=False)


NETWORK_SVG = """<svg xmlns="http://www.w3.org/2000/svg" width="420" height="300">
<g class="nwlinkwrapper" id="edge.0.1"><path d="M100,100 L300,100" stroke="rgb(31,120,180)"/></g>
<g class="nwlinkwrapper" id="edge.1.2"><path d="M300,100 L200,220" stroke="rgb(227,26,28)"/></g>
<g class="nwnodecontainer" id="node.0" data-safe_div_label="TP53"><circle cx="100" cy="100" r="20" fill="#ff0000"/><circle cx="100" cy="100" r="20" fill='url(#bubble_gradient_0)'/><text x="125" y="100">TP53</text></g>
<g class="nwnodecontainer" id="node.1" data-safe_div_label="MYC"><circle cx="300" cy="100" r="20" fill="#00ff00"/><text x="325" y="100">MYC</text></g>
<g class="nwnodecontainer" id="node.2" data-safe_div_label="CDKN1A"><circle cx="200" cy="220" r="20" fill="#0000ff"/><text x="225" y="220">CDKN1A</text></g>
<g class="nwnodecontainer" id="node.3" data-safe_div_label="MDM2"><circle cx="380" cy="260" r="20" fill="#ffff00"/><text x="405" y="260">MDM2</text></g>
</svg>
"""


def string_outputs():
    """Canned `rnaseq-report string-db` outputs for star_deseq2/KO_vs_WT up."""
    d = os.path.join(OUT, "stringdb", "genes", "KO_vs_WT", "up")
    os.makedirs(d, exist_ok=True)
    pd.DataFrame(
        {
            "category": ["Process", "KEGG"],
            "term": ["GO:0006915", "hsa04115"],
            "number_of_genes": [3, 4],
            "number_of_genes_in_background": [300, 70],
            "ncbiTaxonId": [9606, 9606],
            "inputGenes": ["a,b,c", "a,b,c,d"],
            "preferredNames": ["TP53,BAX,CDKN1A", "TP53,MDM2,CDKN1A,GADD45A"],
            "p_value": [1e-5, 1e-4],
            "fdr": [0.001, 0.01],
            "description": ["apoptotic process", "p53 signaling pathway"],
        }
    ).to_csv(os.path.join(d, "enrichment.csv"), index=False)
    pd.DataFrame(
        {
            "query_gene": KNOWN[:5],
            "string_id": [f"9606.ENSP{i:011d}" for i in range(5)],
            "preferred_name": KNOWN[:5],
        }
    ).to_csv(os.path.join(d, "id_mapping.csv"), index=False)
    with open(os.path.join(d, "network.svg"), "w") as fh:
        fh.write(NETWORK_SVG)
    with open(os.path.join(d, "string_version.txt"), "w") as fh:
        fh.write("12.0\n")
    meta = {
        "set": "genes",
        "comparison": "KO_vs_WT",
        "direction": "up",
        "background": "tested",
        "n_genes": 25,
        "n_network_genes": 4,
        "string_version": "12.0",
    }
    with open(os.path.join(d, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=2)


def mapping_rates():
    """mapping_rates.csv as the workflows' mapping_rates.R writes it, with
    one sample that is not in the sample sheet."""
    samples = [s for group in SAMPLES.values() for s in group]
    rates = [91.2, 90.4, 92.8, 88.1, 89.7, 87.3, 93.5, 92.1, 61.5]
    pd.DataFrame(
        {"sample": samples + ["Undetermined"], "mapping_rate": rates + [12.0]}
    ).to_csv(os.path.join(OUT, "mapping_rates.csv"), index=False)


VIRUS = "Human betaherpesvirus 5"
VIRAL_GENES = ["RL1", "UL54", "UL83", "UL122", "UL123", "US28", "UL97", "UL44"]


def viral_rows(rng, test):
    """Viral genes as rna-seq-star-deseq2 writes them with a viral genome:
    NCBI gene ids, class set to the virus name, mostly up in infected cells."""
    n = len(VIRAL_GENES)
    base = 10 ** rng.uniform(2, 5, n)
    lfc = rng.uniform(4, 9, n)
    lfc[-2:] = rng.normal(0, 0.3, 2)
    pvalue = 10 ** -rng.uniform(10, 60, n)
    pvalue[-2:] = rng.uniform(0.2, 0.9, 2)
    df = pd.DataFrame(
        {
            "ensembl_gene_id": [f"HHV5wtgp{i:03d}" for i in range(1, n + 1)],
            "external_gene_name": [None] * n,
            "class": VIRUS,
            "baseMean": base,
            "log2FoldChange": lfc,
            "lfcSE": rng.uniform(0.2, 1, n),
            "pvalue": pvalue,
            "padj": np.minimum(1, pvalue * 10),
            "lfc_shrinkage": True,
        }
    )
    for s in SAMPLES["WT"] + SAMPLES[test]:
        factor = 2 ** lfc if s.startswith(test) else 1.0
        df[s] = np.round(base * factor * rng.uniform(0.8, 1.2, n) / 2**lfc, 3)
    df["contrast_name"] = f"{test}_vs_WT"
    return df


def star_deseq2_viral():
    """rna-seq-star-deseq2 with a viral genome: the host table plus viral
    rows in one CSV, and a VST matrix with the viral rows too."""
    rng = np.random.default_rng(2)  # own generator: other fixtures unchanged
    os.makedirs(os.path.join(OUT, "star_deseq2_viral"), exist_ok=True)
    for test in ("KO", "OE"):
        host = pd.read_csv(os.path.join(OUT, "star_deseq2", f"{test}_vs_WT.csv"))
        df = pd.concat([host, viral_rows(rng, test)], ignore_index=True)
        df.to_csv(
            os.path.join(OUT, "star_deseq2_viral", f"{test}_vs_WT.csv"), index=False
        )
    vst = pd.read_csv(os.path.join(OUT, "vst.csv.gz"))
    samples = list(vst.columns[1:])
    m = rng.normal(6, 0.3, (len(VIRAL_GENES), len(samples)))
    m[:, :3] = rng.normal(1, 0.3, (len(VIRAL_GENES), 3))  # WT: uninfected
    viral = pd.DataFrame(m.round(4), columns=samples)
    viral.insert(0, "ensembl_gene_id", [f"HHV5wtgp{i:03d}" for i in range(1, 9)])
    write_gz(
        pd.concat([vst, viral], ignore_index=True),
        os.path.join(OUT, "star_deseq2_viral", "vst.csv.gz"),
    )


if __name__ == "__main__":
    for sub in ("star_deseq2", "salmon_transcript", "te"):
        os.makedirs(os.path.join(OUT, sub), exist_ok=True)
    sample_sheet()
    for test in ("KO", "OE"):
        star_deseq2(test)
        salmon_transcripts(test)
        te_table(test)
    vst()
    string_outputs()
    star_deseq2_viral()
    mapping_rates()
