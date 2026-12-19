"""Exact reference routines for the two differencing theorems.

All inputs must be nonnegative ints or Fractions in a nonempty list.
Return a discrepancy and the corresponding signs in the original order.
"""
from fractions import Fraction
from heapq import heapify, heappop, heappush


def binary_partitions(n):
    """b[i] counts partitions of i into powers of two, for 0 <= i <= n."""
    b = [1]
    for i in range(1, n + 1):
        b.append(b[-1] + (b[i // 2] if i % 2 == 0 else 0))
    return b


def _init(values):
    if not values or any(not isinstance(x, (int, Fraction)) or x < 0 for x in values):
        raise ValueError("Expected nonnegative integers or fractions.")
    return [(x, 1 << i, 0) for i, x in enumerate(values)]


def _subtract(x, y):
    a, p, m = x
    b, q, r = y
    assert a >= b and not (p | m) & (q | r)
    return a - b, p | r, m | q


def _unpack(item, n):
    value, pos, neg = item
    assert (pos | neg) and not pos & neg
    return value, tuple(((pos >> i) & 1) - ((neg >> i) & 1) for i in range(n))


def largest(values):
    """Karmarkar–Karp largest differencing with full signs."""
    heap = [(-a, p, m) for a, p, m in _init(values)]
    heapify(heap)

    def pop():
        a, p, m = heappop(heap)
        return -a, p, m

    while len(heap) > 1:
        x, y = pop(), pop()
        a, p, m = _subtract(x, y)
        heappush(heap, (-a, p, m))
    return _unpack(pop(), len(values))


def prefix(values, *, nonempty=False):
    """Minimax prefix rule. The comparison avoids floating-point arithmetic."""
    row = sorted(_init(values))
    n = len(row)
    if nonempty and n < 2:
        raise ValueError("Two nonempty subsets need at least two inputs.")
    b = binary_partitions(n)
    force_round = nonempty
    while True:
        m = len(row)
        maximum = row[-1][0]
        if not force_round and row[0][0] * b[m] <= maximum:
            return _unpack(row[0], n)
        gaps = sorted(_subtract(row[i], row[i - 1]) for i in range(1, m, 2))
        denominator = b[m] - int(force_round)
        j = next(i for i, (x, _, _) in enumerate(gaps, 1) if x * denominator <= b[i] * maximum)
        force_round = False
        row = gaps[:j]
