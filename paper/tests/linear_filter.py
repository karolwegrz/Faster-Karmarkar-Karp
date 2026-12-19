"""Exact, deterministic filtering for Pigeonhole Equal Subset Sum.

This implements the selected-residue merge proved in the accompanying paper.
The convolution uses Kronecker substitution and Python integer arithmetic;
it never uses floating-point FFT. Python's multiplier is an implementation
choice: the theorem's nearly linear bit bound uses fast integer multiplication.
Witnesses are persistent trees, so merges do not copy n-bit subset masks.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
from typing import Sequence


@dataclass(frozen=True, slots=True)
class Witness:
    start: int = 0
    mask: int = 0
    left: Witness | None = None
    right: Witness | None = None


@dataclass(frozen=True, slots=True)
class Item:
    value: int
    witness: Witness


@dataclass(slots=True)
class ResidueList:
    items: list[Item]
    modulus: int = 1
    residue: int = 0


@dataclass(frozen=True, slots=True)
class Collision:
    positive: tuple[int, ...]
    negative: tuple[int, ...]
    stage: str

    def verify(self, values: Sequence[int]) -> bool:
        positive, negative = set(self.positive), set(self.negative)
        return (
            bool(positive)
            and bool(negative)
            and len(positive) == len(self.positive)
            and len(negative) == len(self.negative)
            and not (positive & negative)
            and all(0 <= i < len(values) for i in positive | negative)
            and sum(values[i] for i in positive) == sum(values[i] for i in negative)
        )


@dataclass(slots=True)
class Stats:
    initial_items: int = 0
    constructed_pairs: int = 0
    counted_pairs: int = 0
    merges: list[dict[str, int]] = field(default_factory=list)


def witness_indices(witness: Witness) -> set[int]:
    result: set[int] = set()
    stack = [witness]
    while stack:
        node = stack.pop()
        if node.left is not None:
            assert node.right is not None
            stack.extend((node.left, node.right))
        else:
            mask = node.mask
            while mask:
                bit = mask & -mask
                result.add(node.start + bit.bit_length() - 1)
                mask ^= bit
    return result


def _collision(first: Witness, second: Witness, stage: str) -> Collision:
    first_set, second_set = witness_indices(first), witness_indices(second)
    if first_set == second_set:
        raise AssertionError("The same subset was generated twice.")
    return Collision(
        tuple(sorted(first_set - second_set)),
        tuple(sorted(second_set - first_set)),
        stage,
    )


def cyclic_pair_counts(first: Sequence[int], second: Sequence[int]) -> list[int]:
    """Return exact cyclic convolution of two nonnegative histograms.

    Coefficients are packed in byte-aligned base 2**(8*stride), with enough
    space for the total number of pairs. Byte extraction avoids repeatedly
    shifting a large product (which would add a quadratic extraction cost).
    """
    width = len(first)
    if width == 0 or len(second) != width:
        raise ValueError("Histograms must have the same positive length.")
    if any(x < 0 for x in first) or any(x < 0 for x in second):
        raise ValueError("Histogram entries must be nonnegative.")
    total_pairs = sum(first) * sum(second)
    if total_pairs == 0:
        return [0] * width
    stride = max(1, (total_pairs.bit_length() + 7) // 8)

    def pack(histogram: Sequence[int]) -> int:
        data = bytearray(width * stride)
        for i, count in enumerate(histogram):
            data[i * stride : (i + 1) * stride] = count.to_bytes(stride, "little")
        return int.from_bytes(data, "little")

    product = pack(first) * pack(second)
    data = memoryview(product.to_bytes((2 * width - 1) * stride, "little"))
    result = [0] * width
    for i in range(2 * width - 1):
        coefficient = int.from_bytes(data[i * stride : (i + 1) * stride], "little")
        result[i % width] += coefficient
    assert sum(result) == total_pairs
    return result


def merge_selected_residue(
    first: ResidueList,
    second: ResidueList,
    width: int,
    *,
    stats: Stats | None = None,
    level: int = 1,
) -> ResidueList | Collision:
    """Count all pairs, but construct at most width pairs in one residue."""
    if width < 2 or len(first.items) != width or len(second.items) != width:
        raise ValueError("Each list must contain exactly width >= 2 items.")
    if first.modulus != second.modulus:
        raise ValueError("The lists must have the same modulus.")
    modulus = first.modulus
    first_buckets: list[list[Item]] = [[] for _ in range(width)]
    second_buckets: list[list[Item]] = [[] for _ in range(width)]
    for source, buckets in ((first, first_buckets), (second, second_buckets)):
        for item in source.items:
            quotient, remainder = divmod(item.value - source.residue, modulus)
            if remainder:
                raise ValueError("An item violates the residue invariant.")
            buckets[quotient % width].append(item)
    counts = cyclic_pair_counts(
        [len(bucket) for bucket in first_buckets],
        [len(bucket) for bucket in second_buckets],
    )
    selected = max(range(width), key=counts.__getitem__)
    assert counts[selected] >= width
    new_modulus = modulus * width
    new_residue = (first.residue + second.residue + modulus * selected) % new_modulus
    if stats is not None:
        stats.counted_pairs += width * width
        stats.merges.append({"level": level, "width": width, "selected_count": counts[selected]})
    items: list[Item] = []
    for residue, first_bucket in enumerate(first_buckets):
        second_bucket = second_buckets[(selected - residue) % width]
        if not first_bucket or not second_bucket:
            continue
        for left in first_bucket:
            for right in second_bucket:
                if stats is not None:
                    stats.constructed_pairs += 1
                item = Item(left.value + right.value, Witness(left=left.witness, right=right.witness))
                assert item.value % new_modulus == new_residue
                items.append(item)
                if len(items) == width:
                    items.sort(key=lambda entry: entry.value)
                    for previous, current in zip(items, items[1:]):
                        if previous.value == current.value:
                            return _collision(previous.witness, current.witness, f"merge-{level}")
                    return ResidueList(items, new_modulus, new_residue)
    raise AssertionError("The convolution counted fewer pairs than it should.")


def capacity(k: int, t: int) -> int:
    """A collision is guaranteed when the total sum is strictly below this."""
    if k < 1 or k & (k - 1) or t < 1:
        raise ValueError("k must be a power of two, and t must be positive.")
    width = 1 << t
    return (width - 1) * width ** (k.bit_length() - 1)


def choose_parameters(n: int, total: int) -> tuple[int, int]:
    """Choose the largest admissible power-of-two number of blocks."""
    result: tuple[int, int] | None = None
    k = 1
    while k <= n:
        t = n // k
        if total < capacity(k, t):
            result = k, t
        k *= 2
    if result is None:
        raise ValueError("The input does not satisfy the required pigeonhole promise.")
    return result


def equal_subset_sum(
    values: Sequence[int],
    *,
    k: int | None = None,
    t: int | None = None,
    stats: Stats | None = None,
) -> Collision:
    """Return disjoint, nonempty equal-sum subsets, as zero-based indices."""
    if not values or any(not isinstance(value, int) or value <= 0 for value in values):
        raise ValueError("The input must consist of positive integers.")
    total = sum(values)
    if k is None and t is None:
        k, t = choose_parameters(len(values), total)
    elif k is None or t is None:
        raise ValueError("Specify both k and t, or neither.")
    assert k is not None and t is not None
    bound = capacity(k, t)
    if k * t > len(values) or total >= bound:
        raise ValueError("The specified parameters do not guarantee a collision.")
    width = 1 << t
    lists: list[ResidueList] = []
    for block in range(k):
        start = block * t
        items: list[Item] = []
        previous_mask, current_value = 0, 0
        for index in range(width):
            mask = index ^ (index >> 1)
            if index:
                changed = mask ^ previous_mask
                value = values[start + changed.bit_length() - 1]
                current_value += value if mask & changed else -value
            previous_mask = mask
            item = Item(current_value, Witness(start=start, mask=mask))
            if stats is not None:
                stats.initial_items += 1
            items.append(item)
        items.sort(key=lambda entry: entry.value)
        for previous, current in zip(items, items[1:]):
            if previous.value == current.value:
                result = _collision(previous.witness, current.witness, "initial")
                assert result.verify(values)
                return result
        lists.append(ResidueList(items))
    level = 0
    while len(lists) > 1:
        level += 1
        next_lists = []
        for index in range(0, len(lists), 2):
            result = merge_selected_residue(lists[index], lists[index + 1], width, stats=stats, level=level)
            if isinstance(result, Collision):
                assert result.verify(values)
                return result
            next_lists.append(result)
        lists = next_lists
    raise AssertionError("The terminal capacity argument was violated.")


def balance_rationals(
    values: Sequence[Fraction], *, k: int, t: int, stats: Stats | None = None
) -> tuple[Collision, Fraction, int]:
    """Discretize [0,1] inputs and return a certified discrepancy <= n/D."""
    if not values or any(value < 0 or value > 1 for value in values):
        raise ValueError("The input must lie in [0,1].")
    denominator = (capacity(k, t) - 1) // len(values) - 1
    if denominator <= 0:
        raise ValueError("The chosen parameters give insufficient precision.")
    integers = [value.numerator * denominator // value.denominator + 1 for value in values]
    collision = equal_subset_sum(integers, k=k, t=t, stats=stats)
    discrepancy = abs(
        sum((values[i] for i in collision.positive), Fraction())
        - sum((values[i] for i in collision.negative), Fraction())
    )
    assert discrepancy <= Fraction(len(values), denominator)
    return collision, discrepancy, denominator
