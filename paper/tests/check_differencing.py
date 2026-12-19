"""Exhaustive finite checks of both bounds and independent witness checks."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import lcm
from random import Random
import json

from differencing import binary_partitions, largest, prefix


def optimum(values):
    # Bit i is set iff i is an attainable subset sum.
    mask = 1
    for x in values:
        mask |= mask << x
    total = sum(values)
    best = (mask & ((1 << (total // 2 + 1)) - 1)).bit_length() - 1
    return total - 2 * best


def check(values, solver, **kwargs):
    gap, z = solver(values, **kwargs)
    if kwargs.get("nonempty"):
        assert any(z) and sum(z) == 0
    assert len(z) == len(values) and any(z)
    assert set(z) <= ({-1, 1} if solver is largest else {-1, 0, 1})
    assert sum(x * c for x, c in zip(values, z, strict=True)) == gap >= 0
    return gap


def all_outcomes(values, *, force=False):
    """Explore every prefix length, with stopping allowed at each round."""
    if not force:
        yield from values
    gaps = sorted(y - x for x, y in zip(values[::2], values[1::2]))
    for j in range(1, len(gaps) + 1):
        yield from all_outcomes(gaps[:j])


def check_grids(b, counts):
    # Use the full grid suggested by each hard input. Evaluate the best
    # possible prefix decision by complete search, independent of prefix().
    for n in range(1, 10):
        for forced in (False, True):
            if n == 1 and forced:
                continue
            denominator = b[n] - int(forced)
            worst = 0
            for row in combinations_with_replacement(range(denominator + 1), n):
                best = min(all_outcomes(row, force=forced))
                assert best <= 1
                worst = max(worst, best)
                counts["grid_cases"] += 1
            assert worst == 1


def check_rationals(b, counts):
    # Enumerate full signs after clearing denominators. The first sign can
    # be fixed by global symmetry. Exercise unsorted inputs and ties.
    rng = Random(1257)
    for n in range(1, 12):
        r = 2 * ((n - 1) // 4)
        for _ in range(100):
            denominators = [rng.randint(1, 37) for _ in range(n)]
            row = [Fraction(rng.randint(0, d), d) for d in denominators]
            scale = lcm(*denominators)
            a = [int(scale * x) for x in row]
            best = min(abs(a[0] + sum(c * v for c, v in zip(z, a[1:], strict=True)))
                       for z in product((-1, 1), repeat=n - 1))
            opt = Fraction(best, scale)
            gap = check(row, largest)
            assert opt <= gap and (r + 1) * gap <= r * max(row) + opt
            assert b[n] * check(row, prefix) <= max(row)
            if n > 1:
                assert (b[n] - 1) * check(row, prefix, nonempty=True) <= max(row)
            counts["rational_lists"] += 1


def main():
    counts = Counter()
    b = binary_partitions(1024)
    ways = [1] + [0] * 1024
    part = 1
    while part <= 1024:
        for i in range(part, len(ways)):
            ways[i] += ways[i - part]
        part *= 2
    assert ways == b
    counts["partition_numbers"] = len(b)
    check_grids(b, counts)
    check_rationals(b, counts)
    for n in range(1, 13):
        r = 2 * ((n - 1) // 4)
        for row in combinations_with_replacement(range(8), n):
            gap = check(row, largest)
            opt = optimum(row)
            assert opt <= gap and (r + 1) * gap <= r * row[-1] + opt
            assert b[n] * check(row, prefix) <= row[-1]
            if n >= 2:
                assert (b[n] - 1) * check(row, prefix, nonempty=True) <= row[-1]
                counts["nonempty_multisets"] += 1
            counts["integer_multisets"] += 1
            counts["perfect_inputs"] += int(opt == 0)
    for n in range(1, 1025):
        values = [Fraction(x, b[n]) for x in b[1:n + 1]]
        assert b[n] * check(values, prefix) == 1
        counts["prefix_extremizers"] += 1
        if n <= 48:
            assert min(all_outcomes(values)) == values[0]
            counts["exhaustive_prefix_trees"] += 1
        if n >= 2:
            shifted = [Fraction(x - 1, b[n] - 1) for x in b[1:n + 1]]
            assert (b[n] - 1) * check(shifted, prefix, nonempty=True) == 1
            counts["nonempty_extremizers"] += 1
            if n <= 48:
                assert min(all_outcomes(shifted, force=True)) == Fraction(1, b[n] - 1)
                counts["exhaustive_forced_trees"] += 1
    for n in range(5, 161):
        r = 2 * ((n - 1) // 4)
        for delta in range(8):
            # Multiply by 7(r+1) so the independent subset-sum check is integral.
            row = [7 * (r + 1)] * r + [7 * r + delta] * (r + 1) + [0] * (n - 2 * r - 1)
            assert check(row, largest) == 7 * r + delta
            assert optimum(row) == delta * (r + 1)
            counts["largest_extremizers"] += 1
    print(json.dumps(dict(counts), indent=2, sort_keys=True))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled")
    main()
