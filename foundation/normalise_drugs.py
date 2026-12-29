"""Phase 1, step 3: match the substances FAERS names to ChEMBL identifiers.

FAERS names are free text written by reporters: brand names, salt forms, spelling
variants, dosage words. ChEMBL is the identifier system the rest of this project
is built on, so the substances have to be matched to it before anything can be
counted per drug.

The matching is deliberately conservative. Only exact matches to a ChEMBL name or
synonym count, before and after stripping a salt or ester suffix. Everything that
does not match is **kept and reported**, never silently dropped: an unmatched
substance is an unknown, not an absence.
"""
import json
import os
import sys
import re

# salt and ester forms that do not change the active moiety
SALT_WORDS = (
    "HYDROCHLORIDE HCL SODIUM POTASSIUM CALCIUM MAGNESIUM SULFATE SULPHATE "
    "PHOSPHATE MALEATE TARTRATE CITRATE ACETATE MESYLATE MESILATE BESYLATE "
    "BESILATE TOSYLATE FUMARATE SUCCINATE OXALATE NITRATE BROMIDE CHLORIDE "
    "IODIDE LACTATE GLUCONATE BITARTRATE DIHYDRATE MONOHYDRATE HYDRATE "
    "ANHYDROUS TRIHYDRATE PAMOATE PALMITATE STEARATE VALERATE PROPIONATE "
    "DIPROPIONATE FUROATE DISODIUM HEMIHYDRATE BENZOATE DECANOATE ENANTATE "
    "ENANTHATE UNDECYLENATE CAPROATE CYPIONATE "
    # prodrug esters: FAERS usually reports the active moiety (CANDESARTAN)
    # while ChEMBL lists the marketed ester (CANDESARTAN CILEXETIL), so these
    # have to come off for the two to meet. Added in v2.2 after the audit.
    "CILEXETIL MEDOXOMIL AXETIL PROXETIL ETEXILATE DISOPROXIL ALAFENAMIDE "
    "FOSAMIL PIVOXIL HEXETIL ERBUMINE TROMETAMOL TROMETHAMINE MOFETIL "
    "ARGININE LYSINE MEGLUMINE OLAMINE DIOLAMINE EMBONATE XINAFOATE "
    "ACEPONATE BUTYRATE PIVALATE HEMIFUMARATE DIMALEATE DIHYDROCHLORIDE "
    "SULFATE_HYDRATE NAPADISILATE ISETIONATE ESTOLATE"
).split()
SALT_RE = re.compile(r"\b(" + "|".join(SALT_WORDS) + r")\b")
NOISE_RE = re.compile(r"\b(UNKNOWN|NOS|UNSPECIFIED|PRODUCT|TABLET|CAPSULE|INJECTION|"
                      r"SOLUTION|ORAL|TOPICAL|CREAM|OINTMENT)\b")
PUNCT_RE = re.compile(r"[^A-Z0-9 ]+")
SPACE_RE = re.compile(r"\s+")


def normalise(name):
    """Upper case, punctuation and dosage-form words removed, spacing collapsed."""
    s = PUNCT_RE.sub(" ", (name or "").upper())
    s = NOISE_RE.sub(" ", s)
    return SPACE_RE.sub(" ", s).strip()


def strip_salt(name):
    return SPACE_RE.sub(" ", SALT_RE.sub(" ", name)).strip()


def build_lookup(synonyms, parents=None, preferred_names=None):
    """{normalised name: chembl_id}. A name claimed by two drugs is dropped.

    Salt forms are collapsed onto the parent molecule first, using ChEMBL's own
    hierarchy. Without that step a name like METHOTREXATE is claimed by both the
    acid and its sodium salt and would be thrown out as ambiguous, losing one of
    the most reported drugs in the database. What stays ambiguous after the
    collapse is genuinely two different substances, and guessing between them
    would quietly attribute one drug's reports to another.
    """
    parents = parents or {}
    # the parent whose own preferred name IS this string, where there is one
    owns = {}
    for chembl_id, name in (preferred_names or {}).items():
        if name:
            owns.setdefault(normalise(name), set()).add(parents.get(chembl_id, chembl_id))
    claims = {}
    for chembl_id, names in synonyms.items():
        parent = parents.get(chembl_id, chembl_id)
        for raw in names:
            for key in {normalise(raw), strip_salt(normalise(raw))}:
                if len(key) < 4:
                    continue
                claims.setdefault(key, set()).add(parent)
    lookup, ambiguous = {}, {}
    for key, ids in claims.items():
        if len(ids) == 1:
            lookup[key] = next(iter(ids))
            continue
        # a salt and its acid both answer to the plain name; the molecule whose
        # own preferred name is exactly that string is the one meant
        owner = owns.get(key, set()) & ids
        if len(owner) == 1:
            lookup[key] = next(iter(owner))
        else:
            ambiguous[key] = sorted(ids)
    return lookup, ambiguous


def load_preferred_names(path):
    """ChEMBL's own preferred name per molecule, from either cache shape.

    fetch_chembl.py writes {id: name}; the older hand-made cache wrote
    {id: {"name": ..., "type": ...}}. Both are accepted so an old cache keeps
    working.
    """
    if not os.path.exists(path):
        return {}
    raw = json.load(open(path))
    return {k: (v.get("name") if isinstance(v, dict) else v) for k, v in raw.items()}


def match(ingredient, lookup, ambiguous=None):
    """Returns (chembl_id, how) or (None, 'unmatched').

    Stripping the salt is refused when the full name is one ChEMBL knows and
    cannot resolve: a string two molecules claim must not be handed to a third
    one just because removing a salt word happens to hit a single match.
    """
    ambiguous = ambiguous or {}
    key = normalise(ingredient)
    if key in lookup:
        return lookup[key], "exact"
    if key in ambiguous:
        return None, "ambiguous"
    stripped = strip_salt(key)
    if stripped != key and stripped in ambiguous:
        return None, "ambiguous"
    if stripped != key and stripped in lookup:
        return lookup[stripped], "salt_stripped"
    return None, "unmatched"


def map_table(con, synonyms, parents=None, preferred_names=None,
              table="drug_ingredients", out_dir=None):
    """Adds a chembl_id column to the ingredient table, in DuckDB."""
    lookup, ambiguous = build_lookup(synonyms, parents, preferred_names)
    rows = con.execute(f"SELECT DISTINCT ingredient FROM {table}").fetchall()
    mapped = [(ing, *match(ing, lookup, ambiguous)) for (ing,) in rows]
    con.execute("CREATE OR REPLACE TEMP TABLE ingredient_map "
                "(ingredient VARCHAR, chembl_id VARCHAR, match_type VARCHAR)")
    con.executemany("INSERT INTO ingredient_map VALUES (?, ?, ?)", mapped)
    sql = f"""SELECT d.*, m.chembl_id, m.match_type
              FROM {table} d LEFT JOIN ingredient_map m USING (ingredient)"""
    if out_dir:
        # 67 million rows do not belong in memory
        path = os.path.join(out_dir, "drug_ingredients_mapped.parquet")
        con.execute(f"COPY ({sql}) TO '{path}' (FORMAT parquet)")
        con.execute(f"""CREATE OR REPLACE VIEW drug_ingredients_mapped AS
                        SELECT * FROM read_parquet('{path}')""")
    else:
        con.execute(f"CREATE OR REPLACE TEMP TABLE drug_ingredients_mapped AS {sql}")
    stats = {
        "distinct_ingredients": len(mapped),
        "matched_ingredients": sum(1 for _i, c, _h in mapped if c),
        "ambiguous_names_rejected": len(ambiguous),
        "ingredients_refused_as_ambiguous": sum(
            1 for _i, _c, how in mapped if how == "ambiguous"),
        "ingredients_matched_after_stripping_a_salt": sum(
            1 for _i, _c, how in mapped if how == "salt_stripped"),
        "rows_total": con.execute(
            f"SELECT count(*) FROM {table}").fetchone()[0],
        "rows_matched": con.execute(
            "SELECT count(*) FROM drug_ingredients_mapped WHERE chembl_id IS NOT NULL"
        ).fetchone()[0],
    }
    return stats


if __name__ == "__main__":
    import duckdb
    out = os.environ.get("FAERS_OUT", "data/faers_parquet")
    syn_path = os.environ.get("CHEMBL_SYNONYMS", "data/chembl_synonyms.json")
    par_path = os.environ.get("CHEMBL_PARENTS", "data/chembl_parents.json")
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from build_quarter import configure
    con = configure(duckdb.connect(), out)
    con.execute(f"""CREATE OR REPLACE VIEW drug_ingredients AS
                    SELECT * FROM read_parquet('{out}/drug_ingredients.parquet')""")
    parents = json.load(open(par_path)) if os.path.exists(par_path) else {}
    nm_path = os.environ.get("CHEMBL_NAMES", "data/drug_names.json")
    preferred = load_preferred_names(nm_path)
    stats = map_table(con, json.load(open(syn_path)), parents, preferred,
                      out_dir=out)
    width = max(len(k) for k in stats)
    for k, v in stats.items():
        print(f"{k:<{width}}  {v:>12,}")
    print(f"\nshare of drug mentions matched to ChEMBL: "
          f"{stats['rows_matched'] / stats['rows_total']:.1%}")
    top = con.execute("""
        SELECT ingredient, count(*) AS n FROM drug_ingredients_mapped
        WHERE chembl_id IS NULL GROUP BY 1 ORDER BY n DESC LIMIT 15""").fetchall()
    print("\nmost frequent unmatched substances (kept, not dropped):")
    for ing, n in top:
        print(f"  {n:>8,}  {ing[:70]}")
