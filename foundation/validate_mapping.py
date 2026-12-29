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
from event_mapping import classify                      # noqa: E402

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
        bucket, kind = classify(term)
        by_kind[kind] += 1
        mentions_by_kind[kind] += n
        if kind == "organ":
            organ_mentions[bucket] += n

    total_terms = sum(by_kind.values())
    total_mentions = sum(mentions_by_kind.values())
    print(f"{total_terms:,} distinct terms, {total_mentions:,} reported events\n")
    print(f"{'state':<12} {'terms':>8} {'events':>12} {'share of events':>16}")
    for kind in ("organ", "non_organ", "ambiguous", "unmapped"):
        print(f"{kind:<12} {by_kind[kind]:>8,} {mentions_by_kind[kind]:>12,} "
              f"{mentions_by_kind[kind] / total_mentions:>15.1%}")

    print(f"\n{'organ':<14} {'events':>12}")
    for organ, n in organ_mentions.most_common():
        print(f"{organ:<14} {n:>12,}")

    path = os.path.join(OUT, "event_mapping_review.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["event_term", "mentions", "assigned_to", "kind"])
        for term, n in rows[:top_n]:
            bucket, kind = classify(term)
            w.writerow([term, n, bucket or "", kind])
    print(f"\ntop {top_n} terms written for review to {path}")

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
