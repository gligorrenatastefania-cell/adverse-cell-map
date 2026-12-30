import csv
import os
import re

"""Phase 1, step 5: map reported event terms to organ systems, honestly.

Three states, reported separately:

* **an organ system** — the event names a body system the biology can be scored
  against. A term may name two of them (`HEPATORENAL SYNDROME`);
* **a non-organ category** — real information, but not an organ effect: a
  medication error, a lack of efficacy, a general symptom, a laboratory value.
  Excluded from the organ analysis BY DESIGN, not by failure;
* **unmapped** — we do not know. Never counted as an absence of anything.

Two rules make the matching behave, both added in v2.2 after an audit found
seven wrong assignments in real data:

1. **Keywords match at a word boundary, as whole words or word prefixes.**
   Matching bare substrings put `DYSKINESIA` in the skin (it contains `SKIN`)
   and `ADRENAL INSUFFICIENCY` in the kidney (it contains `RENAL`).
2. **Anatomy beats a generic symptom.** Only the two *circumstance* categories
   — a product or usage issue, and a lack of effect — outrank an organ, because
   `INJECTION SITE PAIN` is about the injection. Everything else is checked
   after the organ lists, so `PULMONARY OEDEMA` is respiratory rather than
   "general symptom", and `AUTOIMMUNE HEPATITIS` is hepatic rather than
   "immune".

Explicit rules in `TERM_RULES` settle the terms neither rule can: they are
written out term by term and are the part a pharmacist should read first.

This is not MedDRA's own hierarchy, which is licensed and cannot be shipped
here. `validate_mapping.py` writes the most reported terms with their
assignment so the mapping can be checked rather than trusted.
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
        "OCCUPATIONAL EXPOSURE", "CIRCUMSTANCE OR INFORMATION CAPABLE",
        "EXPOSURE VIA", "EXPOSURE TO"],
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



# Checked before anything else, and the only place a term is assigned by hand.
# A tuple of two organs means the term genuinely names both.
TERM_RULES = {
    "CARDIAC ASTHMA": ("cardiac",),               # old heart failure wording
    "CARDIAC FAILURE CONGESTIVE": ("cardiac",),
    "HEPATORENAL SYNDROME": ("hepatic", "renal"),
    "HEPATOPULMONARY SYNDROME": ("hepatic", "respiratory"),
    "CARDIORENAL SYNDROME": ("cardiac", "renal"),
    "HEPATIC ENCEPHALOPATHY": ("hepatic", "neuro"),
    "PULMONARY HYPERTENSION": ("respiratory", "vascular"),
    "DIABETIC RETINOPATHY": ("ocular", "endocrine"),
    "DIABETIC NEUROPATHY": ("neuro", "endocrine"),
    "DIABETIC FOOT": ("endocrine",),
    "CARDIAC ARREST": ("cardiac",),
    "RESPIRATORY ARREST": ("respiratory",),
    "CARDIO-RESPIRATORY ARREST": ("cardiac", "respiratory"),
    "BONE MARROW FAILURE": ("haematologic",),
    "BONE MARROW DISORDER": ("haematologic",),
    "DRUG-INDUCED LIVER INJURY": ("hepatic",),
    "RENAL AND URINARY DISORDERS": ("renal",),
    "ADRENAL INSUFFICIENCY": ("endocrine",),
    "ADRENAL DISORDER": ("endocrine",),
    "ADRENAL SUPPRESSION": ("endocrine",),
    "GASTROINTESTINAL HAEMORRHAGE": ("gastro",),
    "GASTROINTESTINAL HEMORRHAGE": ("gastro",),
    "CEREBRAL HAEMORRHAGE": ("neuro",),
    "PULMONARY HAEMORRHAGE": ("respiratory",),
    "RETINAL HAEMORRHAGE": ("ocular",),
    "VAGINAL HAEMORRHAGE": (),                    # a system this atlas has none of
    "CEREBROVASCULAR ACCIDENT": ("neuro", "vascular"),
    "ISCHAEMIC STROKE": ("neuro", "vascular"),
    "HAEMORRHAGIC STROKE": ("neuro", "vascular"),
    "MYOCARDIAL INFARCTION": ("cardiac",),
    "PULMONARY EMBOLISM": ("respiratory", "vascular"),
    "DEEP VEIN THROMBOSIS": ("vascular",),
    "ERYTHEMA MULTIFORME": ("skin",),
    "TOXIC EPIDERMAL NECROLYSIS": ("skin",),
    "DRESS SYNDROME": ("skin",),
}

# These two categories name the circumstance of use, not a body system, so they
# outrank the anatomy: INJECTION SITE PAIN is about the injection.
CIRCUMSTANCE = ("product_or_use_issue", "lack_of_effect")


def _pattern(keyword):
    """A keyword matches as a whole word or a word prefix, never mid-word.

    HEPAT matches HEPATITIS and HEPATIC; SKIN does not match DYSKINESIA;
    RENAL does not match ADRENAL.
    """
    return re.compile(r"(?<![A-Z])" + re.escape(keyword))


_ORGAN_PATTERNS = {organ: [_pattern(k) for k in kws]
                   for organ, kws in ORGAN_TERMS.items()}
_NON_ORGAN_PATTERNS = {cat: [_pattern(k) for k in kws]
                       for cat, kws in NON_ORGAN_TERMS.items()}


def _hits(term, patterns):
    return [name for name, pats in patterns.items()
            if any(p.search(term) for p in pats)]


def _load_medical_review(path=None):
    """Terms a pharmacist has ruled on. A human decision outranks the keywords.

    The file is `foundation/medical_review.csv`, columns: event_term, organs
    (pipe-separated, empty meaning "not an organ effect"), kind, reviewer, date,
    note. It is deliberately a separate file from the keyword lists, so that
    automatic classification and medical validation never get mixed up: the
    keywords are code, the review is evidence someone looked.
    """
    path = path or os.environ.get(
        "EVENT_REVIEW", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                     "medical_review.csv"))
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            term = (row.get("event_term") or "").upper().strip()
            if not term:
                continue
            organs = tuple(o.strip().lower()
                           for o in (row.get("organs") or "").split("|") if o.strip())
            kind = (row.get("kind") or "").strip() or ("organ" if organs else "unmapped")
            out[term] = (organs, kind)
    return out


MEDICAL_REVIEW = _load_medical_review()


def provenance(term):
    """Where a term's assignment came from: a human, a rule, keywords, nothing."""
    term = (term or "").upper().strip()
    if term in MEDICAL_REVIEW:
        return "medical_review"
    if term in TERM_RULES:
        return "explicit_rule"
    return "keyword" if classify(term)[1] != "unmapped" else "none"


def classify(term):
    """Returns (organs, kind).

    kind is 'organ' (organs holds one or two), 'non_organ' (organs is the
    category name in a one-tuple), 'ambiguous' (three or more systems matched,
    and no rule says which) or 'unmapped'.
    """
    term = (term or "").upper().strip()
    if term in MEDICAL_REVIEW:
        return MEDICAL_REVIEW[term]
    if term in TERM_RULES:
        organs = TERM_RULES[term]
        return (organs, "organ") if organs else ((), "unmapped")

    circumstance = [c for c in _hits(term, _NON_ORGAN_PATTERNS) if c in CIRCUMSTANCE]
    if circumstance:
        return (circumstance[0],), "non_organ"

    organs = _hits(term, _ORGAN_PATTERNS)
    if len(organs) == 1:
        return tuple(organs), "organ"
    if len(organs) == 2:
        # two systems named at once is real (HEPATORENAL); more than two is
        # almost always a keyword collision, and is not guessed at
        return tuple(organs), "organ"
    if len(organs) > 2:
        return tuple(organs), "ambiguous"

    other = _hits(term, _NON_ORGAN_PATTERNS)
    if other:
        return (other[0],), "non_organ"
    return (), "unmapped"


def organs_of(term):
    """Every organ system the term names, possibly two, possibly none."""
    organs, kind = classify(term)
    return tuple(organs) if kind == "organ" else ()


def organ_of(term):
    """The single organ, or None where the term names two or none.

    The primary analysis uses this: a term naming two systems would otherwise
    raise both on one report. `organs_of` is there for the sensitivity analysis.
    """
    organs = organs_of(term)
    return organs[0] if len(organs) == 1 else None

# ---------------------------------------------------------------------------
# The second axis, added in v2.3: WHERE the event is (above) is a different
# question from WHETHER it is an adverse reaction at all. A gastroscopy names
# the gut; a normal liver function test names the liver; neither is an adverse
# effect of a drug. Counting them as organ events inflates exactly the organs
# that get investigated most.
NATURE_TERMS = {
    "procedure": [
        "SCOPY", "BIOPSY", "SURGERY", "SURGICAL", "OPERATION", "TRANSPLANT",
        "DIALYSIS", "CATHETER", "STENT", "INTUBATION", "VENTILATION",
        "RESUSCITATION", "TRANSFUSION", "IMPLANT", "RESECTION", "AMPUTATION",
        "EXCISION", "ANAESTHESIA", "ANESTHESIA", "CHEMOTHERAPY", "RADIOTHERAPY",
        "SCAN", "RADIOGRAPH", "ULTRASOUND", "MAGNETIC RESONANCE", "TOMOGRAPHY",
        "ANGIOGRAM", "ANGIOGRAPHY", "ENDOSCOPY", "COLONOSCOPY", "GASTROSCOPY",
        "INJECTION", "INFUSION", "VACCINATION", "IMMUNISATION", "IMMUNIZATION",
        "CARDIOVERSION", "PACEMAKER", "HOSPITALISATION", "HOSPITALIZATION"],
    "normal_finding": [
        "NORMAL", "WITHIN NORMAL", "NEGATIVE", "UNREMARKABLE", "NO ADVERSE EVENT",
        "NOT APPLICABLE", "NO SIGNIFICANT"],
    "investigation": [
        "TEST", "INVESTIGATION", "MEASUREMENT", "SCREENING", "MONITORING",
        "LABORATORY", "ASSAY", "COUNT", "LEVEL", "SAMPLE"],
}
_NORMAL_RE = re.compile(r"(?<![A-Z])(NORMAL|NEGATIVE|UNREMARKABLE)\b")
_ABNORMAL = ("INCREASED", "DECREASED", "ABNORMAL", "RAISED", "REDUCED", "ELEVATED",
             "PROLONGED", "LOW", "HIGH", "POSITIVE")
_NATURE_PATTERNS = {nature: [_pattern(k) for k in kws]
                    for nature, kws in NATURE_TERMS.items()}


def event_nature(term):
    """Is this an adverse reaction at all?

    Returns 'adverse_event', 'procedure', 'normal_finding', 'investigation' or
    'not_an_event'. Independent of the organ: a term can name the liver and
    still not be an adverse effect. Only 'adverse_event' belongs in the primary
    analysis; the rest are reported separately.
    """
    term = (term or "").upper().strip()
    _organs, kind = classify(term)
    if kind == "non_organ":
        return "not_an_event"
    if _NORMAL_RE.search(term) and not any(a in term for a in _ABNORMAL):
        return "normal_finding"
    for nature, pats in _NATURE_PATTERNS.items():
        if nature == "normal_finding":
            continue
        if any(p.search(term) for p in pats):
            # a measurement WITH a direction is a finding, not a bare test
            if nature == "investigation" and any(a in term for a in _ABNORMAL):
                continue
            return nature
    return "adverse_event"


def is_adverse_organ_event(term):
    """One organ, and an adverse reaction: what the primary analysis counts."""
    return organ_of(term) is not None and event_nature(term) == "adverse_event"
