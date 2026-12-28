"""ChEMBL target -> UniProt -> Ensembl gene, from two small EBI flat files.

Going through the ChEMBL target endpoint instead would need one slow call per
target; these two files answer the same question in two downloads.
"""
import collections, gzip, json, os, urllib.request

CHEMBL_UNIPROT = ("https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/"
                  "chembl_uniprot_mapping.txt")
UNIPROT_IDMAP = ("https://ftp.ebi.ac.uk/pub/databases/uniprot/current_release/"
                 "knowledgebase/idmapping/by_organism/HUMAN_9606_idmapping_selected.tab.gz")


def _download(url, path):
    if not os.path.exists(path):
        urllib.request.urlretrieve(url, path)
    return path


def target_to_uniprot(cache_dir):
    p = _download(CHEMBL_UNIPROT, os.path.join(cache_dir, "chembl_uniprot_mapping.txt"))
    out = collections.defaultdict(list)
    for line in open(p):
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            out[parts[1]].append(parts[0])
    return dict(out)


def uniprot_to_ensembl(cache_dir, wanted=None):
    """Ensembl gene id per UniProt accession. Ids come versioned (ENSG...​.14) and
    the atlas only knows the unversioned form, so the version is stripped here."""
    p = _download(UNIPROT_IDMAP,
                  os.path.join(cache_dir, "HUMAN_9606_idmapping_selected.tab.gz"))
    out = {}
    with gzip.open(p, "rt") as f:
        for line in f:
            parts = line.split("\t")
            if wanted is not None and parts[0] not in wanted:
                continue
            if len(parts) > 18 and parts[18].strip():
                out[parts[0]] = parts[18].split(";")[0].strip().split(".")[0]
    return out


def symbol_to_ensembl(cache_dir):
    """Gene symbol -> Ensembl id, taken from the atlas itself, so that every id
    used downstream is one the atlas can actually answer for."""
    p = os.path.join(cache_dir, "primary_filter_dimensions.json")
    if not os.path.exists(p):
        urllib.request.urlretrieve(
            "https://api.cellxgene.cziscience.com/wmg/v2/primary_filter_dimensions", p)
    d = json.load(open(p))
    out = {}
    for item in d["gene_terms"]["NCBITaxon:9606"]:
        for ensg, symbol in item.items():
            out[symbol.upper()] = ensg
    return out


def atlas_gene_ids(cache_dir):
    return set(symbol_to_ensembl(cache_dir).values())
