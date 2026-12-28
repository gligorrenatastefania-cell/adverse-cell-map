"""The two statistics the benchmark reports, written out rather than imported."""
import math, random, statistics


def _ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):                      # ties share their mean rank
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            out[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return out


def spearman(xs, ys):
    rx, ry = _ranks(xs), _ranks(ys)
    mx, my = statistics.mean(rx), statistics.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return num / den if den else 0.0


def spearman_p(rho, n):
    """Two-sided p value, normal approximation; n here is always in the hundreds."""
    if n < 4 or abs(rho) >= 1:
        return 0.0
    t = rho * math.sqrt((n - 2) / (1 - rho * rho))
    return math.erfc(abs(t) / math.sqrt(2))


def top1_accuracy(rows, score_key="score", truth_key="frac"):
    """How often the top-scoring organ is the one with the most reports."""
    hits = 0
    total = 0
    for r in rows:
        sc = {o: v for o, v in r[score_key].items() if v is not None}
        tr = {o: r[truth_key][o] for o in sc}
        if not sc or max(tr.values()) == 0:
            continue
        total += 1
        hits += max(tr, key=lambda o: tr[o]) == max(sc, key=lambda o: sc[o])
    return hits / total, total


def random_baseline(rows, seed=0, truth_key="frac", score_key="score"):
    """Pick one organ at random per drug, over the organs the model could score."""
    rng = random.Random(seed)
    hits = 0
    total = 0
    for r in rows:
        sc = [o for o, v in r[score_key].items() if v is not None]
        tr = {o: r[truth_key][o] for o in sc}
        if not sc or max(tr.values()) == 0:
            continue
        total += 1
        hits += max(tr, key=lambda o: tr[o]) == rng.choice(sc)
    return hits / total, total


def commonest_organ_baseline(rows, truth_key="frac", score_key="score"):
    """Always answer whichever organ is most often the top one. The trivial rival."""
    counts = {}
    rowsk = []
    for r in rows:
        sc = [o for o, v in r[score_key].items() if v is not None]
        tr = {o: r[truth_key][o] for o in sc}
        if not sc or max(tr.values()) == 0:
            continue
        top = max(tr, key=lambda o: tr[o])
        counts[top] = counts.get(top, 0) + 1
        rowsk.append(top)
    if not rowsk:
        return 0.0, 0, None
    guess = max(counts, key=lambda o: counts[o])
    return sum(t == guess for t in rowsk) / len(rowsk), len(rowsk), guess
