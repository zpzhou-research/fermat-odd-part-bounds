# A height bound for (4,5,7)

For a non-trivial primitive solution with even x, the divisibility theorem gives
2046 | x. The proof in the paper excludes |y| ≤ 60,000,000,000 and
|z| ≤ 50,000,000 holding simultaneously. The even-z case follows directly
from its divisibility condition.

The [full run](full.log) reproduced every line of [records.txt](records.txt).
All 88 pairs that passed the nine congruence tests were checked over the
integers. None has a difference equal to a nonzero fourth power of either sign.

## Two ways to check the computation

Run these commands from the repository root, with Python 3.10 or later and
assertions enabled. Only the standard library is used.

~~~sh
python3 -B computations/box457/check.py
~~~

This command reads [records.txt](records.txt), the output preserved from
the original run of [reduce.cpp](reduce.cpp). It verifies the projected
number of positive values of u, independently enumerates every pair with
u ≤ 2046 by lifting roots one digit at a time, and compares the results
before and after sieving. It checks all 88 saved pairs, applies the conditions
at 3, and proves the numerical comparison with exp(124) by integer and rational
arithmetic. This check alone does not establish completeness beyond u = 2046.

To recompute the complete enumeration as well, use a C++17 compiler
available as `g++` and run

~~~sh
python3 -B computations/box457/check.py --full
~~~

This compiles the source in a temporary directory, runs the resulting
program, and requires every output line to agree with the archive.
The archive is left untouched. A successful run prints
`Every recomputed line matches records.txt.` and ends with
`Exact height comparison passed.` The full enumeration examines
21,994,125 combinations of u and a residue class for v, with no loop over x.

## Reading the output

The C++ variable names `z,y` stand for the paper's normalized pair
(u,v) = (|z|, sign(z)y). Thus D = u^7 − v^5 may have either sign.
For each of the nine primes q, the verifier checks primality, q ≡ 1 (mod 8)
and closure of the fourth powers under negation. A single membership test
then covers both signs. Zero must be included since q may divide x.
For example, u = v = 1 passes all congruence tests, but D = 0 forces x = 0.

| Record | Meaning | Expected count |
|---|---|---:|
| `sample u v` | In the rectangle and u ≤ 2046, before the nine fourth-power tests | 491 |
| `check u v` | In the entire rectangle and surviving all nine tests | 88 |
| `totals` | Classes for u, positive u, pairs in the rectangle, survivors | 12, 879765, 12199394, 88 |

The two lists overlap. The first is a sample of the inputs to the sieve.
The second is the complete output of the sieve. The test at 3 leaves nine
pairs, all with D = 0. An independent integer fourth-root check on the 88
pairs gives 14 zeros and 74 nonzero differences whose absolute values are
not fourth powers.

## Arithmetic in the enumeration

For m = 682 and M = m^4, the program enumerates the unit roots of v^5 = u^7
modulo each p^4 for p = 2, 11, 31. Each stored term is the root times a
Chinese remainder coefficient reduced modulo M. The coefficient is 1
modulo the chosen p^4 and 0 at the other two factors. A unit root therefore
never contributes zero, so zero marks a missing fibre. For each u the
program sums the three terms and takes the representative nearest zero.
Since M exceeds twice the bound for |v|, this accounts for both endpoints
and all possible signs.

All these operations fit signed 64-bit integers. Local modular powers use
products below 31^8. The coefficient is below M, the product with a local
root is below 31^4 M < 2 × 10^17, and the sum of three reduced terms is
below 3M. The large differences D over the integers are evaluated only in
Python, with arbitrary precision.
