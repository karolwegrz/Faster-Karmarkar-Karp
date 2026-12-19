"""Differential checks and reproducible counting benchmarks for linear_filter."""

from fractions import Fraction
from itertools import combinations_with_replacement
import json
import random
from statistics import median
from time import perf_counter

from linear_filter import (
    Collision, Item, ResidueList, Stats, Witness, balance_rationals, capacity,
    cyclic_pair_counts, equal_subset_sum, merge_selected_residue,
)


def naive_convolution(first, second):
    result = [0] * len(first)
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            result[(i + j) % len(first)] += a * b
    return result


def compositions(total, parts):
    if parts == 1:
        yield (total,)
    else:
        for first in range(total + 1):
            for rest in compositions(total - first, parts - 1):
                yield (first,) + rest


def run_checks():
    rng = random.Random(20261014)
    convolution_cases = 0
    for width in (1, 2, 4):
        histograms = list(compositions(width, width))
        for first in histograms:
            for second in histograms:
                assert cyclic_pair_counts(first, second) == naive_convolution(first, second)
                convolution_cases += 1
    for width in (8, 16, 32, 64, 128):
        for _ in range(30):
            first, second = [0] * width, [0] * width
            for _ in range(width):
                first[rng.randrange(width)] += 1
                second[rng.randrange(width)] += 1
            assert cyclic_pair_counts(first, second) == naive_convolution(first, second)
            convolution_cases += 1
        first, second = [width] + [0] * (width - 1), [0] * (width - 1) + [width]
        assert cyclic_pair_counts(first, second) == naive_convolution(first, second)
        convolution_cases += 1
    assert cyclic_pair_counts([0, 0], [1, 2]) == [0, 0]
    convolution_cases += 1

    merge_cases = 0
    # Negative quotients and nonzero representative residues test the carry convention.
    for width in (2, 4, 8, 16):
        for _ in range(50):
            modulus = rng.randrange(1, 80)
            p, q = rng.randrange(modulus), rng.randrange(modulus)
            left_values = [p + modulus * x for x in rng.sample(range(-300, 301), width)]
            right_values = [q + modulus * x for x in rng.sample(range(-300, 301), width)]
            first = ResidueList([Item(x, Witness(mask=1 << i)) for i, x in enumerate(left_values)], modulus, p)
            second = ResidueList([Item(x, Witness(start=width, mask=1 << i)) for i, x in enumerate(right_values)], modulus, q)
            stats = Stats()
            result = merge_selected_residue(first, second, width, stats=stats)
            exhaustive = {}
            for i, x in enumerate(left_values):
                for j, y in enumerate(right_values):
                    exhaustive.setdefault(x + y, []).append((i, j))
            if isinstance(result, Collision):
                positive = sum((left_values + right_values)[i] for i in result.positive)
                negative = sum((left_values + right_values)[i] for i in result.negative)
                assert positive == negative and set(result.positive).isdisjoint(result.negative)
            else:
                assert len(result.items) == width
                assert len({item.value for item in result.items}) == width
                assert all(item.value in exhaustive and item.value % result.modulus == result.residue for item in result.items)
            assert stats.constructed_pairs <= width
            assert stats.counted_pairs == width * width
            merge_cases += 1

    solver_cases = 0
    stages = {}
    for values in combinations_with_replacement(range(1, 9), 6):
        result = equal_subset_sum(values, k=2, t=3)
        assert result.verify(values)
        stages[result.stage] = stages.get(result.stage, 0) + 1
        solver_cases += 1
    for n, k, t, upper in ((24, 8, 3, 250), (32, 8, 4, 2000), (80, 16, 5, 800000)):
        for _ in range(100):
            while True:
                values = rng.sample(range(1, upper + 1), n)
                if sum(values) < capacity(k, t):
                    break
            stats = Stats()
            result = equal_subset_sum(values, k=k, t=t, stats=stats)
            assert result.verify(values)
            assert stats.constructed_pairs <= len(stats.merges) * (1 << t)
            stages[result.stage] = stages.get(result.stage, 0) + 1
            solver_cases += 1
    # Exercise the strict terminal bound at capacity-1, and reject equality.
    result = equal_subset_sum([1, 2, 3], k=1, t=3)
    assert result.verify([1, 2, 3])
    result = equal_subset_sum([1, 2, 3, 5], k=2, t=2)
    assert result.verify([1, 2, 3, 5])
    try:
        equal_subset_sum([1, 2, 4], k=1, t=3)
    except ValueError:
        pass
    else:
        raise AssertionError("The strict terminal bound should reject equality.")
    # General PESS fallback: the input need not admit any multi-block choice.
    result = equal_subset_sum([1, 2, 4, 7])
    assert result.verify([1, 2, 4, 7])
    solver_cases += 3
    # This fixture reaches the fourth and final merge level. Its total sum
    # exceeds W**h, so it also exercises the stronger terminal condition.
    deep_values = [39, 34, 10, 27, 20, 41, 7, 31, 39, 12, 43, 23, 40, 31, 12, 1,
                   29, 10, 11, 13, 37, 36, 25, 8, 29, 27, 1, 35, 19, 12, 23, 32]
    stats = Stats()
    result = equal_subset_sum(deep_values, k=16, t=2, stats=stats)
    assert 4**4 < sum(deep_values) < capacity(16, 2)
    assert result.stage == "merge-4" and result.verify(deep_values)
    assert len(stats.merges) == 15 and stats.constructed_pairs == 60
    stages[result.stage] = stages.get(result.stage, 0) + 1
    solver_cases += 1

    rational_cases = 0
    for _ in range(100):
        values = [Fraction(rng.randrange(1 << 40), (1 << 40) - 1) for _ in range(64)]
        collision, discrepancy, denominator = balance_rationals(values, k=16, t=4)
        assert collision.positive and collision.negative
        assert discrepancy <= Fraction(64, denominator)
        rational_cases += 1
    return {
        "seed": 20261014,
        "convolution_cases": convolution_cases,
        "merge_cases": merge_cases,
        "solver_cases": solver_cases,
        "rational_cases": rational_cases,
        "collision_stages": stages,
    }


def run_benchmarks():
    results = []
    for width in (64, 128, 256, 512, 1024, 2048):
        histogram = [1] * width
        exact_times, exhaustive_times = [], []
        for _ in range(3):
            start = perf_counter()
            exact = cyclic_pair_counts(histogram, histogram)
            exact_times.append(perf_counter() - start)
            start = perf_counter()
            exhaustive = naive_convolution(histogram, histogram)
            exhaustive_times.append(perf_counter() - start)
            assert exact == exhaustive == [width] * width
        results.append({
            "W": width,
            "packed_convolution_seconds": median(exact_times),
            "exhaustive_counting_seconds": median(exhaustive_times),
            "speedup": median(exhaustive_times) / median(exact_times),
        })
    return results


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled")
    report = {"checks": run_checks(), "counting_benchmarks": run_benchmarks()}
    print(json.dumps(report, indent=2))
