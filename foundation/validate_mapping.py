"""Phase 1, step 5b: measure and expose the event-to-organ mapping.

Prints coverage by reported volume, and the most frequent terms with their
assignment, so that a pharmacist can check the mapping instead of trusting it.
Writes results/event_mapping_review.csv for that review.
"""
import collections
import csv
import os
import sys

import duckdb

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from event_mapping import classify, provenance          # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "results")


def main(parquet_dir, top_n=400):
    os.makedirs(OUT, exist_ok=True)
    con = duckdb.connect()
    rows = con.execute(f"""
        SELECT event_term, count(*) AS mentions
        FROM read_parquet('{parquet_dir}/reactions.parquet')
        GROUP BY 1 ORDER BY mentions DESC""").fetchall()

    by_kind = collections.Counter()
    mentions_by_kind = collections.Counter()
    organ_mentions = collections.Counter()
    for term, n in rows:
        organs, kind = classify(term)
        by_kind[kind] += 1
        mentions_by_kind[kind] += n
        if kind == "organ":
            if len(organs) > 1:
                by_kind["two_organs"] += 1
                mentions_by_kind["two_organs"] += n
            for organ in organs:
                organ_mentions[organ] += n

    total_terms = sum(v for k, v in by_kind.items() if k != "two_organs")
    total_mentions = sum(v for k, v in mentions_by_kind.items() if k != "two_organs")
    print(f"{total_terms:,} distinct terms, {total_mentions:,} reported events\n")
    print(f"{'state':<12} {'terms':>8} {'events':>12} {'share of events':>16}")
    for kind in ("organ", "two_organs", "non_organ", "ambiguous", "unmapped"):
        print(f"{kind:<12} {by_kind[kind]:>8,} {mentions_by_kind[kind]:>12,} "
              f"{mentions_by_kind[kind] / total_mentions:>15.1%}")

    print(f"\n{'organ':<14} {'events':>12}")
    for organ, n in organ_mentions.most_common():
        print(f"{organ:<14} {n:>12,}")

    full = os.path.join(OUT, "event_mapping_full.csv")
    with open(full, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["event_term", "mentions", "assigned_to", "kind", "source"])
        for term, n in rows:
            organs, kind = classify(term)
            w.writerow([term, n, "|".join(organs), kind, provenance(term)])
    print(f"\nall {len(rows):,} terms written to {full}")
    by_source = collections.Counter(provenance(t) for t, _ in rows)
    for src, k in by_source.most_common():
        print(f"  {src:<16} {k:>7,} terms")

    path = os.path.join(OUT, "event_mapping_review.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["event_term", "mentions", "assigned_to", "kind"])
        for term, n in rows[:top_n]:
            organs, kind = classify(term)
            w.writerow([term, n, "|".join(organs), kind])
    print(f"\ntop {top_n} terms written for review to {path}")

    print("\n(a term naming two systems is counted in each organ's row above, and\n"
          " is excluded from the primary analysis; see organ_of)")
    print("\nmost reported terms still unmapped (kept, never counted as absence):")
    shown = 0
    for term, n in rows:
        if classify(term)[1] == "unmapped":
            print(f"  {n:>8,}  {term[:70]}")
            shown += 1
            if shown == 15:
                break


if __name__ == "__main__":
    main(os.environ.get("FAERS_OUT", "data/faers_parquet"))
