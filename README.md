# Improving on Karmarkar–Karp for the Number Balancing Problem

**LLM Generated · Unverified research draft**

**Prompters** — Anubhav Dhar, Tim Randolph, Karol Węgrzycki

[Read the PDF](paper/main.pdf) · [Paper, results and reproduction guide](paper/) · [TeX source](paper/main.tex) · [All included tests](paper/tests/)

For sufficiently large $n$, the draft gives a deterministic polynomial-time algorithm that takes $n$ rationals in $[0,1]$ and finds two nonempty disjoint subsets of equal size whose sums differ by at most

$$
2^{-\Omega((\log n/\log\log n)^3)}.
$$

Unused inputs are allowed. The paper also gives **sharp lower bounds for two differencing rules**. For adjacent pairs with adaptive retention of the smallest differences, the exact worst-case guarantee with both subsets nonempty is $1/(b(n)-1)$ for $n\ge 2$, where $b(n)$ counts partitions into powers of two. For the original largest differencing method, even perfectly partitionable inputs can have output discrepancy tending to one. The general polynomial-time lower-bound question remains open here.

The folder includes reference implementations of the two differencing rules and a separate list algorithm for equal sums. The tests cover small exact instances of the main construction. They do not implement its full lattice subroutines.

AI carried out all the research, writing, programming, testing and review for this draft. The prompters currently do not understand the arguments and have not verified them. They intend to study them and prepare a clear, human-written exposition. This work has not received human peer review.
