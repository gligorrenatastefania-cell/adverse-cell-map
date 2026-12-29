"""Step 3: reported adverse events per drug (openFDA allows 1000 calls a day)."""
import json, os, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from advcell import faers

CACHE = os.environ.get("ADVCELL_CACHE", "data")
FA = os.path.join(CACHE, "faers")
os.makedirs(FA, exist_ok=True)
# every drug by default: a budget here once stopped the fetch at 900 drugs,
# and because the order was fewest-targets-first it silently filled the
# benchmark with single-target drugs
BUDGET = int(sys.argv[1]) if len(sys.argv) > 1 else None

drugs = json.load(open(os.path.join(CACHE, "drug_table.json")))
# alphabetical, so that stopping early cannot correlate with the number of
# targets a drug has, the way the old fewest-targets-first order did
order = sorted(drugs.items(), key=lambda kv: kv[1]["name"])
todo = [(cid, v) for cid, v in order
        if not os.path.exists(os.path.join(FA, v["name"].lower().replace("/", "_") + ".json"))]
if BUDGET:
    todo = todo[:BUDGET]
print(f"fetching {len(todo)} drugs")


def work(kv):
    try:
        faers.reaction_counts(kv[1]["name"], FA)
    except Exception:
        pass


with ThreadPoolExecutor(max_workers=4) as ex:
    list(ex.map(work, todo))
print("done")
