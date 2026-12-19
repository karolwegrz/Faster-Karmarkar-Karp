"""Small exact checks for the scans and three-choice progression proof. Run with python3.

A residue table replaces the representation test. The complete trees use
local bounds verified at each node, so they fit in memory. All matrices
are lists of columns. A None index stands for an auxiliary zero residue.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import ceil, factorial, floor, gcd
from random import Random
import json

SEED = 20261217
rng = Random(SEED)
counts = Counter()


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def mv(cols, v):
    return tuple(dot(row, v) for row in zip(*cols, strict=True))


def unit(d, i, scale=1):
    return tuple(scale * (i == j) for j in range(d))


def norm(v):
    return max(map(abs, v))


def scan(a, q, order):
    """Greedily append failures. Store every attainable bounded witness."""
    b = (q - 1).bit_length()
    coeffs = list(range(b + 1)) + list(range(-1, -b - 1, -1))
    row, table = [], {0: ()}
    for i in order:
        if a[i] not in table:
            row.append(i)
            old, table = table, {}
            for c in coeffs:
                for r, witness in old.items():
                    table.setdefault((r + c * a[i]) % q, witness + (c,))
    assert 1 <= len(row) <= b
    sums = {sum(a[i] * c for i, c in zip(row, x)) % q
            for x in product((0, 1), repeat=len(row))}
    assert len(sums) == 2 ** len(row)
    assert all(norm(x) <= b and dot([a[i] for i in row], x) % q == r
               for r, x in table.items())
    counts["greedy_scans"] += 1
    return row, table


def rows(a, q, m):
    b = (q - 1).bit_length()
    s = (b + 1) * m
    assert len(a) >= b * s and all(0 < x < q for x in a)
    pool, forward = list(range(len(a))), []
    for _ in range(s):
        row, table = scan(a, q, pool)
        used = set(row)
        pool = [i for i in pool if i not in used]
        assert all(a[i] in table for i in pool)
        forward.append((row, table))
    order = [i for row, _ in reversed(forward) for i in row]
    selected, back = scan(a, q, order)
    for start in range(0, s, m):
        block = forward[start:start + m]
        indices = [i for row, _ in block for i in row]
        if set(indices).isdisjoint(selected):
            break
    else:
        raise AssertionError("all blocks touched")
    first = min(order.index(i) for i in indices)
    A = [i for i in selected if order.index(i) < first]
    assert A and len(set(A + indices)) == len(A + indices)
    counts["reverse_prefix_truncated"] += int(len(A) < len(selected))
    counts["first_block_touched"] += int(start > 0)
    d = len(A)
    ref = [a[i] for i in A]
    leaves = []
    for row, table in block:
        C = [a[i] for i in row]
        M = [table[y] for y in ref]
        N = [back[y][:d] for y in C]
        assert all(not any(back[y][d:]) for y in C)
        assert max(map(norm, M + N)) <= b
        assert [dot(C, x) % q for x in M] == ref
        assert [dot(ref, x) % q for x in N] == C
        W = N + [tuple(u - v for u, v in zip(unit(d, i), mv(N, x)))
                 for i, x in enumerate(M)]
        V = [x + unit(d, i) for i, x in enumerate(M)]
        assert max(map(norm, W)) <= 1 + b**3
        assert [dot(ref, x) % q for x in W] == C + [0] * d
        assert all(mv(W, x) == unit(d, i) for i, x in enumerate(V))
        counts["nonzero_padding_matrices"] += int(any(map(norm, W[len(C):])))
        counts["verified_row_pairs"] += 1
        leaves.append((W, V, row + [None] * d))
    counts["row_instances"] += 1
    return A, leaves


def dependence(cols):
    """Integer elimination in d rows with d+1 columns."""
    k = len(cols)
    basis = {}
    for j, v in enumerate(cols):
        w = unit(k, j)
        for i in range(k - 1):
            if not v[i]:
                continue
            if i not in basis:
                basis[i] = v, w
                break
            u, z = basis[i]
            p, r = u[i], v[i]
            v = tuple(p * a - r * b for a, b in zip(v, u))
            w = tuple(p * a - r * b for a, b in zip(w, z))
        else:
            assert any(w) and not any(mv(cols, w))
            g = gcd(*w)
            return tuple(x // g for x in w)
    raise AssertionError("no dependence")


def rounded(W, x, up=False):
    """Round x/2 while keeping its exact image until the final d entries."""
    d = len(W[0])
    lo = [c // 2 for c in x]
    v = [Fraction(c, 2) for c in x]
    active = [i for i, c in enumerate(x) if c % 2]
    while len(active) > d:
        ids = active[-d - 1:]
        del active[-d - 1:]
        fragment = [W[i] for i in ids]
        w = dependence(fragment)
        assert norm(w) <= factorial(d) * max(1, max(map(norm, fragment))) ** d
        step = min((lo[i] + int(z > 0) - v[i]) / z
                   for i, z in zip(ids, w) if z)
        assert step > 0
        remaining = []
        for i, z in zip(ids, w):
            v[i] += step * z
            assert lo[i] <= v[i] <= lo[i] + 1
            if v[i].denominator != 1:
                remaining.append(i)
        assert len(remaining) <= d
        active.extend(remaining)
        counts["dependence_steps"] += 1
    image = mv(W, x)
    assert tuple(2 * a for a in mv(W, v)) == image
    assert len(active) == sum(c.denominator > 1 for c in v) <= d
    counts["roundings_with_final_fraction"] += bool(active)
    counts["roundings_of_nonzero_images"] += any(image)
    y = [ceil(c) if up else floor(c) for c in v]
    assert all(abs(2 * a - b) <= 1 for a, b in zip(y, x, strict=True))
    assert norm(sub(scale(2, mv(W, y)), image)) <= 2 * d * max(map(norm, W))
    return y


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def scale(k, x):
    return tuple(k * a for a in x)


def expansion(value, p):
    """Split value into three balanced ternary expansions of p digits."""
    cap = (3 ** p - 1) // 2
    assert abs(value) <= 3 * cap
    remaining = value
    digits = []
    for _ in range(3):
        part = max(-cap, min(cap, remaining))
        remaining -= part
        row = []
        for j in range(p):
            digit = (part + 1) % 3 - 1
            row.append(digit)
            part = (part - digit) // 3
        assert part == 0
        digits.append(row)
    assert remaining == 0
    assert sum(c * 3 ** j for row in digits for j, c in enumerate(row)) == value
    return digits


def progression(g, R, B, child, up):
    """The second target depends on the first rounding. Use fresh children."""
    d = len(g)
    assert norm(scale(2, g)) <= R
    U, u, ids_u = child(scale(2, g))
    counts["child_requests"] += 1
    assert len(U) == len(u) == len(ids_u)
    assert mv(U, u) == scale(2, g) and norm(u) <= 2 * B
    a = rounded(U, u, up)
    delta = sub(mv(U, a), g)
    assert norm(delta) <= d * max(map(norm, U)) and norm(delta) <= R
    V, v, ids_v = child(delta)
    counts["child_requests"] += 1
    assert len(V) == len(v) == len(ids_v)
    assert mv(V, v) == delta and norm(v) <= 2 * B
    b = rounded(V, v, up)
    c = sub(delta, mv(V, b))
    W = U + V
    assert 2 * norm(c) <= 3 * d * max(map(norm, W))
    choices = (sub(a, u) + scale(-1, b), (0,) * len(u) + sub(v, b),
               tuple(a) + scale(-1, b))
    for sign, y in zip((-1, 0, 1), choices, strict=True):
        assert norm(y) <= B
        assert mv(W, y) == sub(c, scale(-sign, g))
    counts["progressions"] += 1
    counts["nonzero_second_requests"] += any(delta)
    counts["nonzero_centers"] += any(c)
    counts["multidimensional_nonzero_centers"] += d > 1 and any(c)
    return W, choices, ids_u + ids_v, c


def combine(t, p, B, child):
    d, R = len(t), 3 ** p
    assert p >= 1 and norm(t) <= R
    W, ids, parts = [], [], []
    drift = (0,) * d
    for i, j, copy in product(range(d), range(p), range(3)):
        g = unit(d, i, 3 ** j)
        cols, choices, indices, c = progression(g, R, B, child, copy == 1)
        W.extend(cols)
        ids.extend(indices)
        parts.append((i, j, copy, choices))
        drift = sub(drift, scale(-1, c))
    assert len(parts) == 3 * d * p
    cap = 3 * (R - 1) // 2
    # Test the actual accumulated drift against the available digit range.
    assert R + norm(drift) <= cap, (t, p, B, drift)
    goal = sub(t, drift)
    assert norm(goal) <= cap
    digits = [expansion(c, p) for c in goal]
    y = [z for i, j, copy, choices in parts
         for z in choices[digits[i][copy][j] + 1]]
    assert norm(y) <= B and mv(W, y) == t
    counts["halving_nodes"] += 1
    counts["final_halving_nodes"] += int(B == 1)
    counts["nodes_with_nonzero_total_drift"] += any(drift)
    return W, y, ids


def check_rows():
    for q in range(2, 42):
        b = (q - 1).bit_length()
        for m in (1, 2, 5):
            n = b * (b + 1) * m
            scale = next((p for p in range(2, q) if q % p == 0), 1)
            for factor in (1, scale):
                a = [factor * rng.randrange(1, q // factor) for _ in range(n)]
                rows(a, q, m)
            # A rare first residue can touch a block before the free one.
            if scale > 1:
                rows([1] + [scale] * (n - 1), q, m)


def check_mixed_nodes():
    # Irregular columns make the intermediate rational dependencies nontrivial.
    for d, B in product(range(1, 5), (1, 2, 4)):
        p = 5
        R = 3 ** p

        def child(g):
            # The fixed identity columns can absorb any request in the box,
            # even after the initial random coefficients have been applied.
            W, x = next(stream)
            for i, c in enumerate(mv(W, x)):
                delta = g[i] - c
                for _ in range((R + 2 * B - 1) // (2 * B) + 3 * (d + 1)):
                    a = max(-2 * B, min(2 * B, delta))
                    W.append(unit(d, i))
                    x.append(a)
                    delta -= a
                assert delta == 0
            return W, x, [None] * len(W)

        for _ in range(4):
            t = tuple(rng.choice((-R, R, rng.randint(-R, R))) for _ in range(d))
            stream = iter([([tuple(rng.randint(-3, 3) for _ in range(d))
                             for _ in range(d + 1)],
                            [rng.randint(-2 * B, 2 * B) for _ in range(d + 1)])
                           for _ in range(6 * d * p)])
            combine(t, p, B, child)
            assert next(stream, None) is None
            counts["mixed_nodes"] += 1


def check_trees():
    # Distinct indices, even where the values coincide.
    for q, d, p, h, pattern in [(2, 1, 1, 2, (1,)), (3, 1, 2, 3, (2,)),
                                (6, 2, 1, 2, (2, 3)), (8, 1, 1, 2, (2,))]:
        R, m = 3 ** p, (6 * d * p) ** h
        b = (q - 1).bit_length()
        n = b * (b + 1) * m
        a = list(pattern) * (n // d)
        if q == 3:
            # The reference is 1. Every 24th leaf has residue 2, so both
            # maps use coefficient 2 and its padding column equals -3.
            a = [2 if i < m and i % 24 == 0 else 1 for i in range(n)]
        A, leaves = rows(a, q, m)
        assert len(A) == d

        def visit(t, level):
            if not level:
                W, V, ids = next(stream)
                x = mv(V, t)
                assert mv(W, x) == t and norm(x) <= 2 ** h
                return W, x, ids
            return combine(t, p, 2 ** (h - level), lambda g: visit(g, level - 1))

        targets = product(range(-R, R + 1), repeat=d)
        for t in targets:
            stream = iter(leaves)
            before = counts["nonzero_centers"]
            W, y, ids = visit(t, h)
            assert next(stream, None) is None and mv(W, y) == t
            counts["complete_tree_requests_with_shifts"] += counts["nonzero_centers"] > before
            z = [0] * n
            for i, c in zip(ids, y, strict=True):
                if i is None:
                    counts["nonzero_auxiliary_coefficients_dropped"] += int(c != 0)
                else:
                    z[i] = c
            assert norm(z) <= 1
            assert (dot(a, z) - dot([a[i] for i in A], t)) % q == 0
            counts["complete_tree_requests"] += 1
            if t == unit(d, 0):
                assert A[0] not in ids
                z[A[0]] = -1
                assert any(z) and norm(z) == 1 and dot(a, z) % q == 0
                counts["nonzero_ternary_relations"] += 1
        counts["tree_instances"] += 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled")
    for p in range(1, 7):
        cap = 3 * (3 ** p - 1) // 2
        for value in range(-cap, cap + 1):
            expansion(value, p)
            counts["ternary_expansions"] += 1
    check_rows()
    check_mixed_nodes()
    check_trees()
    assert all(counts[k] > 0 for k in ("nonzero_auxiliary_coefficients_dropped",
               "reverse_prefix_truncated", "first_block_touched", "dependence_steps",
               "nonzero_second_requests", "multidimensional_nonzero_centers",
               "nodes_with_nonzero_total_drift", "complete_tree_requests_with_shifts"))
    assert counts["progressions"] * 2 == counts["child_requests"]
    print(json.dumps({"result": "pass", "seed": SEED, "counts": counts,
                      "scope": "Exact three-choice checks with bounded residue tables "
                               "and verified local tree bounds. No lattice calls."},
                     sort_keys=True, indent=2))
