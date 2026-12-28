"""Step 2: per-cell-type expression for every target gene (cached, resumable)."""
import json, os, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from advcell import atlas

CACHE = os.environ.get("ADVCELL_CACHE", "data")
EXPR = os.path.join(CACHE, "expression")
os.makedirs(EXPR, exist_ok=True)
atlas.CACHE = EXPR

genes = json.load(open(os.path.join(CACHE, "target_gene_list.json")))
todo = [g for g in genes if not os.path.exists(os.path.join(EXPR, g + ".json"))]
print(f"{len(genes)} genes, {len(todo)} still to fetch")
state = {"ok": 0, "failed": 0}


def work(g):
    try:
        atlas.fetch_gene(g)
        state["ok"] += 1
    except Exception:
        state["failed"] += 1


with ThreadPoolExecutor(max_workers=8) as ex:
    list(ex.map(work, todo))
print(state)
