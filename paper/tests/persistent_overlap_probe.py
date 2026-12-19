"""Exploratory archive-retaining differencing; no guarantee is claimed.

Retain old witnesses while adding compatible differences. This tests whether
discarding all parents caused the earlier pool collapse. Every retained item
is an exact nonzero ternary vector on the original inputs.
"""

from __future__ import annotations

import heapq
import json
from math import log2
import random
from statistics import median
from time import perf_counter

from overlap_probe import Item, classical_kk, verify


def differences(pool, width):
    ordered = sorted(pool, key=lambda x: (x.value, x.positive, x.negative))
    seen = {(x.positive, x.negative) for x in pool}
    heap = [(ordered[i + 1].value - ordered[i].value, i, i + 1)
            for i in range(len(ordered) - 1)]
    heapq.heapify(heap)
    result = []
    counts = {"examined": 0, "incompatible": 0, "zero_vector": 0,
              "duplicate": 0}
    while heap and len(result) < width:
        value, i, j = heapq.heappop(heap)
        if j + 1 < len(ordered):
            heapq.heappush(heap, (ordered[j + 1].value - ordered[i].value,
                                  i, j + 1))
        counts["examined"] += 1
        left, right = ordered[j], ordered[i]
        if left.positive & right.negative or left.negative & right.positive:
            counts["incompatible"] += 1
            continue
        positive = ((left.positive & ~right.positive)
                    | (right.negative & ~left.negative))
        negative = ((left.negative & ~right.negative)
                    | (right.positive & ~left.positive))
        if not (positive or negative):
            counts["zero_vector"] += 1
            continue
        key = positive, negative
        if key in seen:
            counts["duplicate"] += 1
            continue
        seen.add(key)
        result.append(Item(value, positive, negative))
    return result, counts


def run(n, seed, precision=2048, width_factor=1):
    rng = random.Random(seed)
    values = [rng.randrange(1, 1 << precision) for _ in range(n)]
    pool = [Item(x, 1 << i, 0) for i, x in enumerate(values)]
    width = width_factor * n
    history = []
    start = perf_counter()
    status = "step limit"
    for step in range(1, int(2 * log2(n) ** 2) + 1):
        old_keys = {(x.positive, x.negative) for x in pool}
        new, counts = differences(pool, width)
        pool = sorted(pool + new,
                      key=lambda x: (x.value, x.positive, x.negative))[:width]
        for x in pool:
            verify(x, values)
        best = pool[0]
        history.append({"step": step, "pool_size": len(pool),
                        "new_candidates": len(new),
                        "best_bits": precision - log2(best.value)
                        if best.value else None,
                        "median_support": median(x.support for x in pool),
                        **counts})
        if not best.value:
            status = "exact nonzero equality"
            break
        if {(x.positive, x.negative) for x in pool} == old_keys:
            status = "pool fixed point"
            break
    kk = classical_kk(values)
    return {"n": n, "seed": seed, "width_factor": width_factor,
            "precision": precision, "seconds": perf_counter() - start,
            "best_bits": history[-1]["best_bits"],
            "best_support": pool[0].support,
            "classical_kk_bits": precision - log2(kk) if kk else None,
            "stop_reason": status, "history": history,
            "claim": "experiment only; no approximation theorem"}


if __name__ == "__main__":
    results = []
    for n in (128, 256, 512):
        for factor in (1, 2):
            r = run(n, 20261014, width_factor=factor)
            results.append(r)
    print(json.dumps(results, indent=2))
