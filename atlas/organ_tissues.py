"""Phase 2: which tissue belongs to which organ system, in each source.

Every source names its tissues differently, so the mapping is written out
source by source rather than matched by string similarity. A tissue belongs to
exactly one organ class: counting the pancreas as both digestive and endocrine
would let one measurement raise two organs at once, the same fault the event
mapping had.

`vascular` is new in Phase 2 — v2 scored eleven organs and reported the twelfth
without a score.
"""

# Human Protein Atlas, consensus tissue names (rna_tissue_consensus.tsv)
HPA_TISSUES = {
    "cardiac": ["heart muscle"],
    "vascular": ["blood vessel", "smooth muscle"],
    "renal": ["kidney", "urinary bladder"],
    "hepatic": ["liver", "gallbladder"],
    "respiratory": ["lung"],
    "gastro": ["colon", "duodenum", "esophagus", "rectum", "small intestine",
               "stomach", "appendix", "salivary gland", "tongue"],
    "neuro": ["amygdala", "basal ganglia", "cerebellum", "cerebral cortex",
              "hippocampal formation", "hypothalamus", "midbrain",
              "spinal cord", "choroid plexus"],
    "skin": ["skin"],
    "ocular": ["retina"],
    "muscular": ["skeletal muscle"],
    "haematologic": ["bone marrow", "spleen", "lymph node", "thymus", "tonsil"],
    # the pancreas sits here and not in `gastro`: its reported adverse events
    # are overwhelmingly endocrine, and a tissue may belong to one class only
    "endocrine": ["adrenal gland", "thyroid gland", "parathyroid gland",
                  "pituitary gland", "pancreas"],
}

# Human Protein Atlas single-cell types (rna_single_cell_type.tsv), restricted
# to the cell types whose organ is unambiguous from the name itself.
HPA_CELL_TYPES = {
    "cardiac": ["cardiomyocytes"],
    "vascular": ["endothelial cells", "smooth muscle cells"],
    "renal": ["proximal tubular cells", "distal tubular cells",
              "collecting duct cells", "podocytes", "urothelial cells"],
    "hepatic": ["hepatocytes", "cholangiocytes", "kupffer cells"],
    "respiratory": ["alveolar cells type 1", "alveolar cells type 2",
                    "club cells", "ionocytes", "respiratory ciliated cells"],
    "gastro": ["enterocytes", "paneth cells", "gastric mucus-secreting cells",
               "intestinal goblet cells", "exocrine glandular cells"],
    "neuro": ["excitatory neurons", "inhibitory neurons", "astrocytes",
              "oligodendrocytes", "microglial cells", "oligodendrocyte precursor cells"],
    "skin": ["basal keratinocytes", "suprabasal keratinocytes", "melanocytes",
             "langerhans cells"],
    "ocular": ["rod photoreceptor cells", "cone photoreceptor cells",
               "bipolar cells", "horizontal cells", "muller glia cells"],
    "muscular": ["skeletal myocytes"],
    "haematologic": ["erythroid cells", "granulocytes", "monocytes",
                     "nk-cells", "t-cells", "b-cells", "plasma cells",
                     "dendritic cells", "hofbauer cells"],
    "endocrine": ["alpha cells", "beta cells", "delta cells", "ductal cells",
                  "thyroid glandular cells", "adrenal glandular cells"],
}

# CELLxGENE / UBERON, as used by v2's expression layer, with the vascular class
# added. These are the ids the expression cache is keyed by.
CELLXGENE_TISSUES = {
    "cardiac":      ["UBERON:0000948"],
    "vascular":     ["UBERON:0002049", "UBERON:0001637", "UBERON:0001638"],
    "renal":        ["UBERON:0002113", "UBERON:0000056", "UBERON:0001255",
                     "UBERON:0018707"],
    "hepatic":      ["UBERON:0002107", "UBERON:0002110"],
    "respiratory":  ["UBERON:0002048", "UBERON:0000004", "UBERON:0000977"],
    "gastro":       ["UBERON:0002108", "UBERON:0000059", "UBERON:0001155",
                     "UBERON:0000945", "UBERON:0000160", "UBERON:0001043"],
    "neuro":        ["UBERON:0000955", "UBERON:0002240", "UBERON:0001016",
                     "UBERON:0000010", "UBERON:0001851"],
    "skin":         ["UBERON:0002097", "UBERON:0000403"],
    "ocular":       ["UBERON:0000970", "UBERON:0001032"],
    "muscular":     ["UBERON:0001015", "UBERON:8480009"],
    "haematologic": ["UBERON:0000178", "UBERON:0002371", "UBERON:0002106"],
    "endocrine":    ["UBERON:0002368", "UBERON:0002369", "UBERON:0001264"],
}

# Open Targets drug_warning.toxicityClass, mapped to the same organ classes.
# Classes that name no organ in this atlas (teratogenicity, carcinogenicity,
# misuse) are kept out rather than forced into one.
OT_TOXICITY_CLASS = {
    "hepatotoxicity": "hepatic",
    "cardiotoxicity": "cardiac",
    "nephrotoxicity": "renal",
    "neurotoxicity": "neuro",
    "hematological toxicity": "haematologic",
    "dermatological toxicity": "skin",
    "respiratory toxicity": "respiratory",
    "vascular toxicity": "vascular",
    "gastrotoxicity": "gastro",
    "ototoxicity": None,
    "ocular toxicity": "ocular",
    "musculoskeletal toxicity": "muscular",
    "metabolism toxicity": "endocrine",
    "endocrine toxicity": "endocrine",
}

ORGANS = list(CELLXGENE_TISSUES)
