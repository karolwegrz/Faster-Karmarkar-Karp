# Improving on Karmarkar–Karp for the Number Balancing Problem

$2^{-\Omega((\log n/\log\log n)^3)}$ discrepancy in polynomial time

**LLM Generated · Unverified research draft**

**Prompters** — Anubhav Dhar, Tim Randolph, Karol Węgrzycki

[Read the paper](main.pdf) · [LaTeX entry point](main.tex) · [Tests](tests/) · [Source notes](support/sources.md)

AI did all the work on this draft, including the research, proofs, software, tests, review and writing. The prompters currently do not understand the arguments and have not verified them. They plan to study the proofs and prepare a clear, human-written exposition. This draft has not received human peer review.

## Results

For rational numbers in $[0,1]$, the discrepancy is the absolute difference between the sums of two disjoint subsets. A full partition must use all inputs. Subset balancing permits unused inputs.

* **Subset balancing.** For all sufficiently large $n$, Theorem 1 gives a deterministic polynomial-time algorithm for two nonempty disjoint subsets of equal cardinality with discrepancy at most $2^{-\Omega((\log n/\log\log n)^3)}$. The time is polynomial in the total binary input length. For nonnegative integers of at most $c(\log n/\log\log n)^3$ bits, with a sufficiently small constant $c$, this yields exact equality. Corollary 9 gives $2^{-C\log^3 n}$ for any fixed $C>0$ in $n^{O_C((\log\log n)^3)}$ times a polynomial in the input length.
* **Adjacent pairs.** Sort the list, subtract consecutive disjoint pairs, sort the gaps, and retain any nonempty prefix. The rule may stop and output a current value, even a singleton with the other subset empty. Theorem 4 proves that the best attainable worst-case discrepancy in this family is exactly $1/b(n)$, where $b(n)$ counts partitions of $n$ into powers of two. Requiring two nonempty subsets changes this to $1/(b(n)-1)$ for $n\ge2$, attained with equal cardinalities via `prefix(values, nonempty=True)`. One input for each version defeats every adaptive choice of prefix length. The proof also gives a matching polynomial-time rule.
* **Largest differencing.** Theorem 5 proves that the original rule can return discrepancy $r/(r+1)$ even when a perfect full partition exists, where $r=2\lfloor(n-1)/4\rfloor$. This is the exact worst case under that promise. The paper also gives the sharp dependence on the optimal full discrepancy.
* **A directly implementable alternative.** For positive integer inputs, Theorem 10 shows how to find equal sums using $k=2^s$ blocks of $t$ items and lists of length $W=2^t$. The sufficient condition is $kt\le n$ and total input sum below $(W-1)W^s$. The algorithm counts pairs by exact convolution and constructs only $W$ pairs per merge.

The lower bounds apply to the two rules above. They do not rule out a faster or more accurate general algorithm. Theorem 1 changes the algorithm and allows unused indices. It does not provide the same guarantee for full partitioning.

## Reproduce

Run the following from this folder with Python 3.10 or later and a full TeX Live installation with `latexmk`. No Python packages, bibliography downloads or network access are needed.

```sh
python3 tests/run.py
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
```

The rebuild writes `build/main.pdf`. All diagrams are editable TikZ. The bibliography is in [references.tex](references.tex).

## What is implemented and tested

| Files under `tests/` | Scope |
| --- | --- |
| `differencing.py`, `check_differencing.py` | Both differencing rules with witnesses. Exhaustive tests on 125,969 multisets over 0 through 7 of lengths 1 through 12. Independent dynamic programs check the optimum and binary partition counts. All prefix continuations are explored in 213,272 grid cases through length 9. A further 1,100 rational lists are checked by enumerating full sign assignments up to global sign. |
| `check_simple.py` | Integer scans, exact right inverses, rounding, three-choice progressions, ternary digits and complete toy trees. The scan tests use bounded tables for the representation test. A separate two-level stress test enforces the full numerical hypotheses of the halving lemma. |
| `linear_filter.py`, `check_linear_filter.py` | Integer and rational list algorithms, direct convolution comparisons, collisions, boundary cases and a timing benchmark. Python's integer multiplier determines actual timings. |
| `earlier/` | Regression checks of earlier scan and halving variants, separate from the proof of Theorem 1. |
| `overlap_probe.py`, `persistent_overlap_probe.py` | Experimental heuristics that reuse indices. They check the witnesses they generate. They establish no approximation guarantee. |

The runner compares deterministic counts to the accompanying JSON files and runs 21 exploratory trials. Run an individual script to print its full report. Benchmark timings vary by machine. Run with assertions enabled.

**Implementation limit.** Theorem 1 is a theoretical algorithm. The code tests the combinatorial steps on small instances with the local inequalities checked directly. It does not implement the large-rank lattice subroutines or certify any asymptotic bound. The proofs state the published algorithmic primitives explicitly. See the [terminology ledger](support/terminology.tsv) for notation.
