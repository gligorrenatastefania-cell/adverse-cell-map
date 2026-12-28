"""Step 3b: official label text per drug (openFDA), for the second ground truth."""
import json, os, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from advcell import labels

CACHE = os.environ.get("ADVCELL_CACHE", "data")
LA = os.path.join(CACHE, "labels")
os.makedirs(LA, exist_ok=True)
BUDGET = int(sys.argv[1]) if len(sys.argv) > 1 else 600

drugs = json.load(open(os.path.join(CACHE, "drug_table.json")))
todo = [(cid, v) for cid, v in drugs.items()
        if not os.path.exists(os.path.join(LA, cid + ".json"))][:BUDGET]
print(f"fetching {len(todo)} labels")


def work(kv):
    try:
        labels.label_text(kv[1]["name"], kv[0], LA)
    except Exception:
        pass


with ThreadPoolExecutor(max_workers=4) as ex:
    list(ex.map(work, todo))
print("done")
