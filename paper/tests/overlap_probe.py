"""Experimental overlapping differencing; no approximation theorem is claimed.

Every pool item is an exact original-input ternary vector. Differences are
accepted only when coefficients stay in {-1,0,1}; zero original vectors are
rejected. This tests a mechanism outside disjoint-support merge trees.
"""

from __future__ import annotations

from dataclasses import dataclass
import heapq
import json
from math import log2
import random
from statistics import median
from time import perf_counter


@dataclass(frozen=True, slots=True)
class Item:
    value: int
    positive: int
    negative: int

    @property
    def support(self):
        return (self.positive | self.negative).bit_count()


def evaluate(mask, values):
    result = 0
    while mask:
        bit = mask & -mask
        result += values[bit.bit_length() - 1]
        mask ^= bit
    return result


def verify(item, values):
    assert item.positive or item.negative
    assert not item.positive & item.negative
    assert item.value == evaluate(item.positive, values) - evaluate(item.negative, values)


def next_pool(pool, width):
    pool = sorted(pool, key=lambda item: (item.value, item.positive, item.negative))
    heap = [(pool[i + 1].value - pool[i].value, i, i + 1) for i in range(len(pool) - 1)]
    heapq.heapify(heap)
    result, seen = [], set()
    counts = {"examined": 0, "incompatible": 0, "zero_vector": 0, "duplicate": 0}
    while heap and len(result) < width:
        value, i, j = heapq.heappop(heap)
        if j + 1 < len(pool):
            heapq.heappush(heap, (pool[j + 1].value - pool[i].value, i, j + 1))
        counts["examined"] += 1
        left, right = pool[j], pool[i]
        if left.positive & right.negative or left.negative & right.positive:
            counts["incompatible"] += 1
            continue
        positive = (left.positive & ~right.positive) | (right.negative & ~left.negative)
        negative = (left.negative & ~right.negative) | (right.positive & ~left.positive)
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


def classical_kk(values):
    heap = [-value for value in values]
    heapq.heapify(heap)
    while len(heap) > 1:
        largest, second = -heapq.heappop(heap), -heapq.heappop(heap)
        heapq.heappush(heap, -(largest - second))
    return -heap[0]


def run(n, seed, precision=2048, steps=None):
    rng = random.Random(seed)
    values = [rng.randrange(1, 1 << precision) for _ in range(n)]
    pool = [Item(value, 1 << i, 0) for i, value in enumerate(values)]
    best = min(pool, key=lambda item: item.value)
    steps = steps if steps is not None else int(2 * log2(n) ** 2)
    history = []
    start = perf_counter()
    for step in range(1, steps + 1):
        pool, counts = next_pool(pool, n)
        if not pool:
            break
        for item in pool:
            verify(item, values)
        current = min(pool, key=lambda item: item.value)
        if current.value < best.value:
            best = current
        history.append({
            "step": step,
            "pool_size": len(pool),
            "best_bits": precision - log2(best.value) if best.value else None,
            "median_support": median(item.support for item in pool),
            "max_support": max(item.support for item in pool),
            **counts,
        })
        if not best.value:
            break
        if len(history) >= 6:
            # Equal discrepancy over six rounds is a recorded stagnation,
            # not a quality guarantee or a proof of universal failure.
            recent = [row["best_bits"] for row in history[-6:]]
            if min(recent) == max(recent):
                break
    verify(best, values)
    kk = classical_kk(values)
    return {
        "n": n,
        "seed": seed,
        "precision": precision,
        "seconds": perf_counter() - start,
        "best_bits": precision - log2(best.value) if best.value else None,
        "classical_kk_bits": precision - log2(kk) if kk else None,
        "best_support": best.support,
        "history": history,
        "status": "experiment only; no theorem",
    }


if __name__ == "__main__":
    results = []
    for n in (32, 64, 128, 256, 512):
        for trial in range(3):
            result = run(n, 20261014 + trial)
            results.append(result)
    print(json.dumps(results, indent=2))
