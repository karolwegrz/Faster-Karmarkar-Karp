# Source notes

The manuscript gives the arguments for the two differencing bounds, the integer construction, halving and the list merge in full. Its external algorithmic primitives are published theorems. The clickable bibliography in references.tex identifies the publication for each citation. The items below indicate how they are used.

## Background and provenance

* The Karmarkar and Karp report is acknowledged for the origin of differencing. The published worst-case subset-balancing benchmark is HRRY17. The average-case partitioning and scheduling references measure different objectives or use different input distributions.
* Mahler and de Bruijn give the classical context for binary partitions. The elementary recurrence, estimates and optimality proof in Section 2 are derived in the manuscript.
* The FOCS 2026 [conference record](https://focs.computer.org/2026/accepted-papers/) lists Bhati, Dutta, Joux, Rajasree and Węgrzycki. Theorem 1.1 and Section 4 of their paper concern dense equal sums and the successive digit filter. Section 7 supplies a full proof of the implementation used here. Harvey and van der Hoeven [Annals 2021](https://doi.org/10.4007/annals.2021.193.2.4) provide deterministic fast multiplication for the bit bound.
* The literature discussion separates historical reports, recent manuscripts and earlier influences from the published results used in the proofs. No unpublished theorem is assumed. No precedence claim is intended.
* Affiliation records for [Dhar](https://anubhavdhar.github.io/), [Randolph](https://twrand.github.io/) and [Węgrzycki](https://www.mpi-inf.mpg.de/departments/algorithms-complexity/people/current-members/karol-wegrzycki) identify the prompters. These institutions have not endorsed the results.

## Published black boxes in Section 6

KB79. Kannan and Bachem, SIAM Journal on Computing 8 (1979), 499–507.
https://doi.org/10.1137/0208040
The square Hermite normal form algorithm returns transformation matrices
with polynomial bit complexity. The manuscript derives the rectangular
case by extending independent rows.

MV13. Micciancio and Voulgaris, SIAM Journal on Computing 42 (2013),
1364–1391. https://doi.org/10.1137/100811970
The exact shortest vector algorithm takes deterministic single exponential
time in the rank, with polynomial dependence on the input encoding.

GN08. Gama and Nguyen, STOC 2008, 207–216.
https://doi.org/10.1145/1374376.1374408
LW13. Li and Wei, Bulletin of the Australian Mathematical Society 88
(2013), 390–406. https://doi.org/10.1017/S0004972713000257
Use the original slide reduction with constant positive slack and block
size dividing the rank. The factor appears explicitly on page 394 of
LW13, Theorem 3.4. Claim 8 supplies the reduction to divisible rank.

DH11. Dubey and Holenstein, APPROX/RANDOM 2011, 184–193.
https://doi.org/10.1007/978-3-642-22935-0_16
The search reduction gives a closest vector factor of sqrt(j) times
the square of the shortest vector factor in rank j. A distance test can
use one extra dimension. The proof of Claim 8 reserves that dimension.

The representation test is used in both directions of the scans. Its failure rules out every ternary representation. Its success provides small coefficients for all later steps. There is no claim that the returned representation is itself ternary.

## Published black boxes in Section 7

VV25. Vafa and Vaikuntanathan, STOC 2025, 2191–2202.
https://doi.org/10.1145/3717823.3718263
Assumption 2 is used verbatim as one of the two alternative hypotheses, in
the rational-input bit formulation. Corollary 3 is the fixed-epsilon statement
that the threshold refines. The hidden index for ternary answers is their
device. Numbering follows arXiv:2501.16517v2.

BDJ+26. Bhati, Dutta, Joux, Rajasree and Węgrzycki, FOCS 2026.
Hypothesis 2 of their Section 3.2 is used only in the restricted range stated
in Section 7, with a fixed exponent below one half. Section 8 raises the
polynomial-time question answered conditionally by Corollary 14.

MR07. Micciancio and Regev, SIAM Journal on Computing 37 (2007), 267–302.
https://doi.org/10.1137/S0097539705447360
The incremental formulation of the lattice problems and the standard
reductions to SIVP, GDD and GapCRP. The manuscript records their overhead.

Lad75. Ladner, Journal of the ACM 22 (1975), 155–171.
https://doi.org/10.1145/321864.321877
Delayed diagonalization. The construction keeps a stage active until an
interval of hard sizes has been found, which turns a family of fixed positive
exponents into one vanishing exponent.

FS11. Fortnow and Santhanam. Robust sets of input sizes, used only to
describe the set on which the bound holds.

LLL82 and KB79 are used for the remarks on the unrestricted range of the
second hypothesis and for Hermite normal form arithmetic.

The hardness section proves no unconditional statement. Its tests are finite
exhaustive searches, with no implementation in the test suite.

## Local checks

Run `python3 tests/run.py` in the release directory. All numeric tests have finite scope. The tests use exact arithmetic on small instances, including a bounded table for the representation test. None implements the published lattice routines or verifies a time bound.
