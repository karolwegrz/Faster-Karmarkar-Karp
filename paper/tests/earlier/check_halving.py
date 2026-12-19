"""Exact local checks of the halving proof. No asymptotic lattice calls."""
from fractions import Fraction as F
from collections import Counter
import json
from itertools import product
from random import Random

rng = Random(20261217)
counts = Counter()


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def apply(columns, x):
    return [dot(row, x) for row in zip(*columns)]


def solve(columns, t):
    """Solve a column system over Q, returning None when inconsistent."""
    n = len(columns)
    a = [list(map(F, [*(v[i] for v in columns), ti])) for i, ti in enumerate(t)]
    i = 0
    pivots = []
    for j in range(n):
        k = next((k for k in range(i, len(t)) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        a[i] = [v / a[i][j] for v in a[i]]
        for k in range(len(t)):
            if i != k and a[k][j]:
                a[k] = [u - a[k][j] * v for u, v in zip(a[k], a[i])]
        pivots.append(j)
        i += 1
    if any(row[-1] for row in a[i:]):
        return None
    x = [F(0)] * n
    for j, row in zip(pivots, a):
        x[j] = row[-1]
    return x


def round_jointly(N, x):
    """Move along rational dependencies until <=d fractions remain."""
    v = [F(-a, 2) for a in x]
    lo = [a.__floor__() for a in v]
    fr = {i for i, a in enumerate(v) if a.denominator > 1}
    while len(fr) > len(N[0]):
        ids = sorted(fr)[:len(N[0]) + 1]
        for j in range(len(ids)):
            direction = solve([N[i] for i in ids[:j]], N[ids[j]])
            if direction is not None:
                break
        assert direction is not None
        delta = [(i, u) for i, u in zip(ids, direction + [-1]) if u]
        step = min((lo[i] + int(u > 0) - v[i]) / F(u) for i, u in delta)
        for i, u in delta:
            v[i] += step * u
            if v[i].denominator == 1:
                fr.remove(i)
    assert all(2*a + b == 0 for a,b in zip(apply(N,v), apply(N,x)))
    return [a.__floor__() if rng.randrange(2) else a.__ceil__() for a in v]


def node(Q, A, R, B, t, children):
    """Children have a target, augmented columns, witness and residues."""
    d = len(A)
    p = R.bit_length() - 1
    N = [n for _, ns, _, _ in children for n in ns]
    x = [u for _, _, xx, _ in children for u in xx]
    residues = [a for _, _, _, aa in children for a in aa]
    D = max(abs(u) for n in N for u in n)
    assert d * D < R and max(map(abs, t)) <= R
    assert max(map(abs, x)) <= 2 * B
    assert all(apply(ns, xx) == g for g, ns, xx, _ in children)
    assert all(dot(A, col) % Q == (a or 0) % Q
               for col, a in zip(N, residues, strict=True))
    v = round_jointly(N, x)
    c = 2 * R - 1
    assert apply(N, x) == [2*c] * d
    nv = apply(N, v)
    assert all(abs(a + c) <= d * D for a in nv)
    goal = [a - u for a, u in zip(t, nv)]
    assert all(0 <= a <= 2*c for a in goal)
    y = []
    for j, (g, cols, xx, aa) in enumerate(children):
        coord, bit = divmod(j // 2, p+1)
        value = min(goal[coord], c) if j % 2 == 0 else max(goal[coord]-c, 0)
        use = (value >> bit) & 1
        off = len(y)
        y.extend(v[off+i] + use * a for i, a in enumerate(xx))
    assert max(map(abs, y)) <= B
    assert apply(N, y) == t
    assert sum(a*u for a, u in zip(residues, y) if a is not None) % Q == dot(A, t) % Q
    counts["halving_steps"] += 1
    counts["final_halvings"] += int(B == 1)
    return N, y, residues


def targets(d,R):
    return [[(1 << bit) * int(j == i) for j in range(d)]
            for i in range(d) for bit in range(R.bit_length()) for _ in range(2)]


def check_nodes():
    # Build small signed representations with the exact reference coordinates.
    for A, Q in [([6, 9], 30), ([7], 35), ([4, 6, 9], 36)]:
        d = len(A)
        for rep in range(38):
            R, B = 64, rng.choice([1, 1, 2, 4, 8])
            children = []
            for g in targets(d,R):
                N, x = [], []
                for i, val in enumerate(g):
                    while val:
                        step = rng.randint(1, min(2*B, val))
                        sign = rng.choice([-1, 1])
                        N.append([int(i == j)*sign for j in range(d)])
                        x.append(sign * step)
                        val -= step
                children.append((g, N, x, [dot(A, col) % Q for col in N]))
            t = [rng.choice([-R, R, rng.randrange(-R,R+1)]) for _ in A]
            node(Q,A,R,B,t,children)


def check_full_trees():
    # Tighter local R and height than the asymptotic sufficient conditions.
    # Columns of N and M are listed individually. None denotes a dummy.
    for Q, A, N, M, R, height in [
        (77, [7], [[1]], [[1]], 2, 1),
        (12, [4], [[1]], [[-2]], 4, 3),
        (5, [1], [[2]], [[-2]], 8, 4),
        (18, [6, 6], [[1, 0], [0, 1]], [[0, 1], [1, 0]], 4, 2)
    ]:
        d = len(A)
        C = [dot(A, col) % Q for col in N]
        assert [dot(C, col) % Q for col in M] == A
        aux = [[int(i == j)-x for j, x in enumerate(apply(N, col))]
               for i, col in enumerate(M)]
        def visit(t, i):
            if not i:
                return N + aux, apply(M,t) + t, C + [None]*d
            return node(Q, A, R, 2**(height-i), t,
                        [(g, *visit(g,i-1)) for g in targets(d,R)])
        requests = product(range(-R, R+1), repeat=d) if height < 4 else [(1,)]
        for t in requests:
            _, y, residues = visit(list(t), height)
            assert all(-1 <= u <= 1 for u in y)
            counts["root_targets"] += 1
            if list(t) == [1]+[0]*(d-1):
                pairs = [(a, u) for a, u in zip(residues,y) if a is not None]
                z = [-1] + [u for a, u in pairs]
                assert any(z) and dot([A[0]]+[a for a, u in pairs], z) % Q == 0
                counts["pivot_relations"] += 1
                counts["nonzero_auxiliary_entries_dropped"] += sum(
                    a is None and u != 0 for a, u in zip(residues, y))


def check_rows():
    # Exhaustive representation oracle on small moduli, with ternary
    # representations at the first scan. Include proper subgroups.
    for Q in range(3,40):
        b = (Q-1).bit_length()
        for scale in [1, next((i for i in range(2,Q) if Q%i==0),1)]:
            pool = [scale*rng.randint(1,Q//scale-1) for _ in range(4*b*(b+1))]
            groups = []
            for _ in range(b+1):
                group = []
                for _ in range(4):
                    subset = {0:[]}
                    row = []
                    left = []
                    for y in pool:
                        if y in subset:
                            left.append(y)
                        else:
                            row.append(y)
                            extended = {u:w+[0] for u,w in subset.items()}
                            for u,w in subset.items():
                                for a in [-1,1]:
                                    extended[(u+a*y)%Q] = w+[a]
                            subset = extended
                    assert 0 < len(row)<=b
                    assert len({dot(row,x)%Q for x in product((0,1), repeat=len(row))}) == 2**len(row)
                    assert all(dot(row,subset[y])%Q==y for y in left)
                    group.append((row,subset))
                    pool = left
                groups.append(group)
            def can_span(row,y):
                # Full residue subgroup with explicit coefficient cap b^2.
                from math import gcd
                return y%gcd(Q,*row)==0
            assert Q<=2*b*b+1
            assert any(all(can_span(C,y) for C,_ in group[1:] for y in group[0][0]) for group in groups)
            counts["row_instances"] += 1


if __name__ == "__main__":
    check_nodes()
    check_full_trees()
    check_rows()
    print(json.dumps(counts,indent=2,sort_keys=True))
