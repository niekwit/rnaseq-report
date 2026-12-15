"""Map the genome/species names the RNA-seq workflows use to NCBI taxon ids,
which STRING-db needs."""

TAXON_IDS = {
    "human": 9606,
    "homo_sapiens": 9606,
    "hg19": 9606,
    "hg38": 9606,
    "grch37": 9606,
    "grch38": 9606,
    "mouse": 10090,
    "mus_musculus": 10090,
    "mm10": 10090,
    "mm38": 10090,  # rna-seq-star-deseq2's name for GRCm38
    "mm39": 10090,
    "grcm38": 10090,
    "grcm39": 10090,
}


def taxon_id_for(species):
    """NCBI taxon id for a species or genome build name, or None if unknown.

    Matching ignores case, so "hg38", "HG38" and "GRCh38" all give 9606.
    """
    if species is None:
        return None
    return TAXON_IDS.get(str(species).strip().lower())
