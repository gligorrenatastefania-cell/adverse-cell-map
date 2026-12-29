"""Phase 1, step 5: map reported event terms to organ systems, honestly.

Version 1 of this project had one keyword list per organ and treated everything
else as a silent miss. Measured against real FAERS terms, that left 71 % of
reported events unmapped, which made the "unmapped" bucket meaningless: it held
both events in organs we had no words for and events that are not organ effects
at all.

So terms land in one of three states, and the three are reported separately:

* **an organ system** — the event names a body system the biology can be scored
  against;
* **a non-organ category** — the event is real information but not an organ
  effect: a medication error, a lack of efficacy, a general symptom, a laboratory
  value. These are excluded from the organ analysis BY DESIGN, not by failure;
* **unmapped** — we do not know. Never counted as an absence of anything.

This mapping is not MedDRA's own hierarchy, which is licensed and cannot be
shipped here. It is a keyword mapping written to be read and corrected by a
pharmacist; `validate_mapping.py` prints the most frequent terms with their
assignment so that it can be checked rather than trusted.
"""

ORGAN_TISSUES = {
    "cardiac":      ["UBERON:0000948"],
    "vascular":     ["UBERON:0002049"],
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

# Matched as substrings of the reported term, upper case. A term matching more
# than one organ is counted in neither: see classify().
ORGAN_TERMS = {
    "cardiac": ["BUNDLE BRANCH", "QT PROLONG", "CARDIOMYOPATHY", "MITRAL", "AORTIC VALVE",
                "ATRIOVENTRICULAR BLOCK", "CARDIOVERSION",
                "CARDIAC", "TACHYCARDIA", "BRADYCARDIA", "ATRIAL FIBRILLATION",
                "ATRIAL FLUTTER", "MYOCARDI", "ANGINA", "ELECTROCARDIOGRAM",
                "PALPITATIONS", "ARRHYTHMIA", "HEART RATE", "VENTRICULAR",
                "EJECTION FRACTION", "PERICARD", "ENDOCARDITIS", "HEART FAILURE",
                "TROPONIN"],
    "vascular": ["HOT FLUSH", "HAEMORRHAGE", "HEMORRHAGE", "BLEEDING", "CIRCULATORY",
                 "SHOCK", "ARTERIAL", "VENOUS", "CAPILLARY", "LYMPHOEDEMA",
                 "RAYNAUD", "BLOOD LOSS",
                "HYPERTENSION", "HYPOTENSION", "BLOOD PRESSURE", "THROMBOSIS",
                 "EMBOLISM", "VASCULITIS", "PHLEBITIS", "VASODILAT",
                 "VASOCONSTRICT", "ANEURYSM", "ISCHAEMIA", "ISCHEMIA",
                 "PERIPHERAL COLDNESS", "FLUSHING", "HAEMATOMA", "VARICOSE"],
    "renal": ["URINE", "URINARY", "BLADDER", "URETER", "URAEMIA", "UREMIA",
              "INCONTINENCE", "ALBUMINURIA",
                "RENAL", "NEPHR", "KIDNEY", "CREATININE", "OLIGURIA", "ANURIA",
              "PROTEINURIA", "HAEMATURIA", "HEMATURIA", "URINARY RETENTION",
              "GLOMERUL", "DIALYSIS", "POLLAKIURIA", "DYSURIA", "MICTURITION"],
    "hepatic": ["BILIARY", "PORTAL", "STEATOSIS", "HEPATORENAL",
                "HEPAT", "LIVER", "JAUNDICE", "TRANSAMINASE", "ALANINE AMINOTRANSFERASE",
                "ASPARTATE AMINOTRANSFERASE", "BILIRUBIN", "CHOLESTASIS",
                "CHOLELITH", "ASCITES", "GAMMA-GLUTAMYLTRANSFERASE"],
    "respiratory": ["RHINORRHOEA", "RHINORRHEA", "THROAT", "LARYN", "TRACHEO", "SNEEZING",
                    "ASPIRATION", "HYPERVENTILATION", "ORTHOPNOEA", "SPUTUM", "LUNG",
                "DYSPNOEA", "DYSPNEA", "COUGH", "PNEUMON", "BRONCH",
                    "RESPIRATORY", "PULMONARY", "ASTHMA", "HYPOXIA", "WHEEZING",
                    "PLEURAL", "NASAL", "RHINITIS", "SINUSITIS", "EPISTAXIS",
                    "OROPHARYNGEAL", "APNOEA", "APNEA", "HAEMOPTYSIS"],
    "gastro": ["CROHN", "HAEMATOCHEZIA", "HEMATOCHEZIA", "MELAENA", "MELENA",
               "FAECES", "FECES", "DEFAECATION", "BOWEL", "ENTERO", "APHTHOUS",
               "GINGIV", "TOOTH", "DENTAL", "GLOSSITIS", "SALIVA", "ERUCTATION",
               "RETCHING", "ANAL", "PROCTITIS", "COELIAC",
                "NAUSEA", "VOMITING", "DIARRHOEA", "DIARRHEA", "CONSTIPATION",
               "ABDOMINAL", "DYSPEPSIA", "GASTR", "COLITIS", "PANCREATITIS",
               "ILEUS", "FLATULENCE", "DYSPHAGIA", "OESOPHAG", "ESOPHAG",
               "STOMATITIS", "MOUTH", "DUODEN", "RECTAL", "HAEMORRHOID",
               "INTESTINAL", "COLON", "LIPASE INCREASED", "AMYLASE INCREASED"],
    "neuro": ["CEREBROVASCULAR", "CEREBRAL", "LOSS OF CONSCIOUSNESS", "PARESIS",
              "PARALYSIS", "NEUROTOXICITY", "MENINGITIS", "MYELITIS", "APHASIA",
              "DISTURBANCE IN ATTENTION", "HYPERAESTHESIA", "FORMICATION",
              "RESTLESS LEGS", "NERVE", "SPEECH DISORDER", "COORDINATION ABNORMAL",
                "HEADACHE", "DIZZINESS", "SOMNOLENCE", "SEIZURE", "CONVULSION",
              "TREMOR", "PARAESTHESIA", "PARESTHESIA", "NEUROPATHY", "CONFUSIONAL",
              "AMNESIA", "DYSKINESIA", "SYNCOPE", "MIGRAINE", "ATAXIA",
              "HYPOAESTHESIA", "DYSGEUSIA", "ENCEPHALO", "NEURALGIA",
              "COGNITIVE", "MEMORY IMPAIRMENT", "BALANCE DISORDER", "SEDATION",
              "LETHARGY", "DYSARTHRIA", "VERTIGO"],
    "skin": ["PURPURA", "PETECHIAE", "EXFOLIAT", "PIGMENTATION", "PEMPHIG",
             "HAIR", "DECUBITUS", "SKIN LESION", "ANGIOEDEMA", "CUTANEOUS",
             "PRURIGO", "ROSACEA", "SEBORRH", "HIDRADENITIS",
                "RASH", "PRURITUS", "URTICARIA", "DERMATITIS", "ERYTHEMA", "ALOPECIA",
             "SKIN", "STEVENS-JOHNSON", "PHOTOSENSITIVITY", "ECZEMA", "ACNE",
             "HYPERHIDROSIS", "NAIL", "PSORIAS", "BLISTER", "DRY SKIN",
             "TOXIC EPIDERMAL", "SWELLING FACE", "NIGHT SWEATS"],
    "ocular": ["BLEPHAR", "CORNEA", "MACULAR", "UVEITIS", "SCLERA", "PAPILLOEDEMA",
               "INTRAOCULAR PRESSURE",
                "VISION", "VISUAL", "OCULAR", "EYE", "RETIN", "CATARACT", "GLAUCOMA",
               "BLINDNESS", "CONJUNCTIV", "LACRIMATION", "PHOTOPHOBIA", "DIPLOPIA"],
    "muscular": ["MYALGIA", "MUSCULAR WEAKNESS", "MYOPATHY", "RHABDOMYOLYSIS",
                 "MUSCLE SPASMS", "CREATINE PHOSPHOKINASE", "MUSCLE"],
    "haematologic": ["MYELOSUPPRESSION", "BONE MARROW FAILURE", "FEBRILE NEUTROPENIA",
                     "BLOOD COUNT", "RED BLOOD CELL", "LYMPHOCYTE COUNT", "BLOOD IRON",
                     "FERRITIN", "PROTHROMBIN", "SPLENOMEGALY", "BLOOD TRANSFUSION",
                     "ANAEMIA", "ANEMIA", "NEUTROPENIA", "THROMBOCYTOPENIA",
                     "LEUKOPENIA", "LEUCOPENIA", "PANCYTOPENIA", "AGRANULOCYTOSIS",
                     "HAEMOGLOBIN", "HEMOGLOBIN", "LYMPHOPENIA", "EOSINOPHILIA",
                     "PLATELET COUNT", "WHITE BLOOD CELL COUNT", "NEUTROPHIL COUNT",
                     "HAEMOLY", "COAGULOPATHY", "INTERNATIONAL NORMALISED RATIO"],
    "endocrine": ["MENSTRUA", "AMENORRHOEA", "GYNAECOMASTIA", "PITUITARY", "PARATHYROID",
                  "CORTISOL", "INSULIN", "HYPOKALAEMIA", "HYPERKALAEMIA",
                  "HYPOCALCAEMIA", "HYPERCALCAEMIA", "HYPOMAGNESAEMIA",
                "HYPOGLYCAEMIA", "HYPOGLYCEMIA", "HYPERGLYCAEMIA", "HYPERGLYCEMIA",
                  "THYROID", "DIABETES", "ADRENAL", "CUSHING", "HYPONATRAEMIA",
                  "HYPOTHYROID", "HYPERTHYROID", "GLYCOSYLATED HAEMOGLOBIN",
                  "BLOOD GLUCOSE", "PROLACTIN", "TESTOSTERONE"],
}

# Real information, but not an organ effect. Excluded from the organ analysis on
# purpose, and reported as such. Checked BEFORE the organ lists, because a term
# such as "INJECTION SITE PAIN" names a procedure, not a body system.
NON_ORGAN_TERMS = {
    "product_or_use_issue": [
        "OFF LABEL USE", "PRODUCT", "DOSE", "ADMINISTRATION", "DEVICE",
        "WRONG TECHNIQUE", "THERAPY INTERRUPTED", "THERAPY CESSATION",
        "ACCIDENTAL EXPOSURE", "OVERDOSE", "UNDERDOSE", "MEDICATION ERROR",
        "EXPIRED", "STORAGE", "INJECTION SITE", "INFUSION SITE", "APPLICATION SITE",
        "DRUG INTERACTION", "TREATMENT NONCOMPLIANCE", "PRESCRIBED",
        "INTENTIONAL", "SELF-MEDICATION", "WITHDRAWAL SYNDROME", "DEPENDENCE",
        "EXPOSURE DURING PREGNANCY", "MATERNAL EXPOSURE", "PATERNAL EXPOSURE",
        "OCCUPATIONAL EXPOSURE", "CIRCUMSTANCE OR INFORMATION CAPABLE"],
    "lack_of_effect": [
        "DRUG INEFFECTIVE", "CONDITION AGGRAVATED", "DISEASE PROGRESSION",
        "NEOPLASM PROGRESSION", "TREATMENT FAILURE", "NO ADVERSE EVENT",
        "THERAPEUTIC RESPONSE", "RELAPSE", "LACK OF EFFICACY"],
    "general_symptom": [
        "FATIGUE", "MALAISE", "ASTHENIA", "PYREXIA", "PAIN IN EXTREMITY",
        "CHEST PAIN", "BACK PAIN", "FEELING ABNORMAL", "ILLNESS", "CHILLS",
        "GENERAL PHYSICAL HEALTH", "WEIGHT", "DECREASED APPETITE", "APPETITE",
        "FALL", "HOSPITALISATION", "HOSPITALIZATION", "DEATH", "SUDDEN DEATH",
        "GAIT DISTURBANCE", "PERIPHERAL SWELLING", "OEDEMA", "EDEMA",
        "DEHYDRATION", "DISCOMFORT", "SWELLING", "INFLAMMATION", "ASTHENIA",
        "TOXICITY TO VARIOUS AGENTS", "PAIN", "IMMOBILE"],
    "psychiatric": [
        "ANXIETY", "DEPRESSION", "INSOMNIA", "SUICIDAL", "HALLUCINATION",
        "AGITATION", "IRRITABILITY", "PSYCHOTIC", "PANIC", "NERVOUSNESS",
        "MOOD", "ABNORMAL DREAMS", "SLEEP DISORDER", "RESTLESSNESS",
        "AGGRESSION", "DELIRIUM", "APATHY", "LIBIDO"],
    "infection": [
        "INFECTION", "NASOPHARYNGITIS", "INFLUENZA", "COVID-19", "SEPSIS",
        "ABSCESS", "CELLULITIS", "HERPES", "CANDIDA", "TUBERCULOSIS", "VIRAL",
        "BACTERIAL", "FUNGAL", "PYELONEPHRITIS"],
    "immune": [
        "HYPERSENSITIVITY", "ANAPHYLACTIC", "ANAPHYLAXIS", "ALLERGIC",
        "ALLERGY", "ANTIBODY", "AUTOIMMUNE", "CYTOKINE RELEASE"],
    "musculoskeletal": [
        "ARTHRALGIA", "ARTHRITIS", "JOINT", "BONE", "FRACTURE", "OSTEO",
        "SPINAL", "NECK PAIN", "MUSCULOSKELETAL", "TENDON", "LIMB"],
}


def classify(term):
    """Returns (bucket, kind) where kind is 'organ', 'non_organ' or 'unmapped'.

    A non-organ category wins over an organ keyword, because those terms name
    the circumstance rather than the body system: INJECTION SITE PAIN is about
    the injection, not about skin. A term matching two organ systems is counted
    in neither, since counting it twice would make both rise on one report.
    """
    for bucket, keywords in NON_ORGAN_TERMS.items():
        if any(k in term for k in keywords):
            return bucket, "non_organ"
    hits = [organ for organ, kws in ORGAN_TERMS.items() if any(k in term for k in kws)]
    if len(hits) == 1:
        return hits[0], "organ"
    if len(hits) > 1:
        return None, "ambiguous"
    return None, "unmapped"


def organ_of(term):
    """Just the organ, or None. The convenience used by the signal tables."""
    bucket, kind = classify(term)
    return bucket if kind == "organ" else None
