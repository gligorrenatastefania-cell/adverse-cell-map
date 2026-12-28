"""Step 3: reported adverse events per drug (openFDA allows 1000 calls a day)."""
import json, os, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from advcell import faers

CACHE = os.environ.get("ADVCELL_CACHE", "data")
FA = os.path.join(CACHE, "faers")
os.makedirs(FA, exist_ok=True)
BUDGET = int(sys.argv[1]) if len(sys.argv) > 1 else 900

drugs = json.load(open(os.path.join(CACHE, "drug_table.json")))
# fewest targets first: those drugs test the hypothesis most cleanly
order = sorted(drugs.items(), key=lambda kv: len({t["gene"] for t in kv[1]["targets"]}))
todo = [(cid, v) for cid, v in order
        if not os.path.exists(os.path.join(FA, v["name"].lower().replace("/", "_") + ".json"))][:BUDGET]
print(f"fetching {len(todo)} drugs")


def work(kv):
    try:
        faers.reaction_counts(kv[1]["name"], FA)
    except Exception:
        pass


with ThreadPoolExecutor(max_workers=4) as ex:
    list(ex.map(work, todo))
print("done")
