# Lower bounds for the odd part of $z$

Computational supplement to Zhong-Peng Zhou, *Lower bounds for the odd part of $z$ in the generalized Fermat equation $x^r+y^s=z^p$*.

[Checks by result](#checks-by-result) · [Full octic enumeration](#reproducing-appendix-b) · [Local power tests](replay4511/README.md) · [Citation](CITATION.cff) · [License](LICENSE)

## Quick start

Run the following commands from the repository root with Python 3.10 or later and assertions enabled. Start with a short check using only the standard library.

~~~sh
python3 -B run.py seven
~~~

The argument `seven` selects the case $p=7$. The last line should begin with `PASS seven`. Compare the [expected output](computations/seven/output.txt). This checks the ten signed triples used in the proof of Theorem 1.1(i) and local identities from Appendix B.1, reconstructs all 491 input pairs with $1\le |z|\le 2046$, and verifies the 88 recorded survivors for $(4,5,7)$. The conditions at 3 leave nine pairs, each forcing $x=0$.

For all standard-library checks, allow a few minutes and run

~~~sh
python3 -B run.py all
~~~

Expect a successful exit and a final line beginning with `PASS records`. This includes `seven`, checks of the saved octic batches, a comparison of the signed grids and checks of the archived results. It does not repeat the full interval searches or field enumerations, run NumPy or PARI/GP, or verify the external results used in the proof of Theorem 1.1(i).

The [notebook](8.8_odd_parts.ipynb) illustrates Computation 8.8 with $(-1007,11,34)$ before checking the records for all odd parts through 4,999.

Use the [archive guide](computations/sections-2-6/README.md) to find the checks for Sections 3, 4, 6 and 7 by signature. For Section 8, the [table of signed triples](computations/grid/README.md#the-signed-triples) shows which records enter Computations 8.7 and 8.8. The [four rows of the bounds45 archive](computations/bounds45/README.md#what-the-rows-mean) include 16,236 triples from column 11, all counted in Computation 8.8.

## The calculation for $(4,5,7)$

For $(4,5,7)$, Theorem 1.1(i) gives $\max\{|y|^5,|z|^7\}>e^{124}$ for any non-trivial primitive integer solution. Proposition 2.1 proves that $y$ is odd. Exactly one of the following alternatives then holds.

* If $z$ is even, Theorem 2.2 gives $49\,637\,865\,486\mid z$, which suffices for the bound.
* If $x$ is even, Theorem 2.2 gives $2046\mid x$. Theorem 2.8 uses this to exclude the entire rectangle $|y|\le6\cdot10^{10}$, $|z|\le5\cdot10^7$. The calculation requires no upper bound on the heights of solutions.

The archived results cover three steps.

* **Parity (Appendix B).** We repeated the full enumeration for all four discriminants. In the largest case all 156 batches and 321,743 polynomials [matched the original output](computations/octic/even-audit/compare_batches.log). A [separate PARI/GP check](computations/octic/even-audit/audit_saved.log) found no irreducible candidate with the required field discriminant.
* **Divisibility (Theorem 2.2).** The [point counts and matrix calculations](computations/divisibility457/verification.log) verify the finite assertions for even $x$ and for even $z$.
* **Height (Theorem 2.8).** The [full rerun](computations/box457/full.log) reproduced all 88 pairs left by the sieve. The enumeration uses $682=2\cdot11\cdot31$. Since $2046=3\cdot682$ divides $x$, primitivity also gives $3\nmid yz$, and the equation gives $z^7\equiv y^5\pmod{81}$. These two tests leave nine pairs, each forcing $x=0$.

The first command below checks the saved pairs and the small range. The second compiles the C++17 program with `g++` and repeats the entire enumeration, including the range beyond 2,046. The [guide](computations/box457/README.md) explains all intermediate counts.

~~~sh
python3 -B run.py box457
python3 -B computations/box457/check.py --full
~~~

To verify Theorem 2.2, install NumPy 2.3.5 with Python 3.11 or later as described in the [divisibility guide](computations/divisibility457/README.md). Then run

~~~sh
python3 -B run.py divisibility457
~~~

The program constructs the matrices from scratch and ends with “Finite claims verified”. The separate [Appendix B instructions](#reproducing-appendix-b) explain how to regenerate the four field enumerations.

## Checks by result

For a prime $p\ge11$, write $|z|=2^a w$ with $w$ positive and odd. Theorem 1.1(ii) and Table 1 give the bounds for $(2,3,p)$, $(3,4,p)$, $(3,5,p)$, $(3,7,p)$ and $(4,5,p)$, including the ranges of $p$ and the exceptions.

Theorem 1.1 of [Hexagon 2612.10598](https://hexagonmath.org/2612.10598) gives the full classification for $(2,3,13)$. It also rules out non-trivial primitive solutions for $(3,4,13)$ by applying the classification to $(y^2,x,z)$. The lower bounds and the computations here are independent of that result.

The proof of Theorem 1.1(i) excludes $(3,5,7)$ for either sign of each base by [Różański, Proposition 3.1, v3](https://hexagonmath.org/pdf/2612.00637v3). The corresponding [supplement r10](https://github.com/develancer/beal-baker-supplement/tree/d4a7c16ac83e199bbfe6619bd6c5d2cc3a0ff0b6/septic) is external.

| Result in the paper | Check or guide | Scope |
|---|---|---|
| Theorem 1.1(i) and Appendix B.1 | [Local checks](computations/seven/README.md) | Signed triples, factor degrees, the cubic root pairs and their differential. |
| Proposition 2.1 and Appendix B | [Even $y$](computations/octic/even/README.md) and [additional checks](computations/octic/even-audit/README.md) | Four discriminants with 2-adic exponent six, including 156 archived batches for the largest case. |
| Theorem 2.2 | [Divisibility](computations/divisibility457/README.md) | Local traces and the two Hecke calculations. |
| Theorem 2.8 | [Height](computations/box457/README.md) | Chinese remaindering, nine fourth-power tests, the condition at 3 and the exact comparison with $e^{124}$. |
| Sections 3, 4, 6 and 7 | [Archive guide](computations/sections-2-6/README.md) | Find the source files, records and instructions for the searches and Hecke calculations by signature. |
| Lemma 3.8 | [descent23.py](computations/descent23.py) | Norms, two relations between the powers and all 21,283 coefficients by multiplication modulo the same cubic. |
| Theorem 4.4 | [scalar.py](computations/uniform35/scalar.py) | Traces at 7 and 17 and all thirteen final triples for exponent 11. |
| Computations 6.8 and 6.11 | [Local checks](computations/uniform35/README.md) | All 1,159 orbits through 149 for 6.8 and the final test at 751 for 6.11. The archived minimum through 271 is separate. |
| Lemma 7.2 and Appendix A | [Support and rank](computations/support/README.md) | Isogeny, modular function values, class number, local minor and logarithms. See the additional commands below. |
| Computation 7.7 | [Five split primes](computations/ray37.md) | One test of 2,103 character sums for every prime exponent at least 11 in the reducible case. |
| Section 8.1 and Proposition 8.4 | [extra45.py](computations/extra45.py) | Check 256 cases for even $y$ and 1,619,520 for the common congruences with odd $y$. |
| Computations 8.7 and 8.8 | [Disjoint grids](computations/grid/README.md) | Check the 50,928 and 110,000 triples separately and verify the overlap of the two archives. |
| Computation 8.8 | [8.8_odd_parts.ipynb](8.8_odd_parts.ipynb) | Follow $(-1007,11,34)$ and run the record checks for both signs through 4,999. |
| Computation 8.8 | [Local tests with GP 2.19.1](replay4511/README.md) | Recompute the explicit local tests for 2,500 odd parts, using the recorded quintic class number bounds. |
| Proposition 8.9 | [reduce311.gp](computations/grid/reduce311.gp) and [check311.py](computations/grid/check311.py) | Reduce 270 points to 27 linear systems using power series in Python. Check independently by divisor addition in GP. |

Theorems 8.10 and 8.11 apply the descent to these calculations after treating the perfect powers and the trivial class in the stated ranges.

## Reproducing Appendix B

For the largest discriminant, this command reconstructs the 156 prefixes and repeats the exact tests on all 321,743 saved rows. It reads the coefficients $a_4,\ldots,a_8$ from the archive. The three smaller cases have summary logs.

~~~sh
python3 -B run.py octic-saved
~~~

Run `python3 -B computations/octic/next/test_resume.py` to check that ordinary and `--sanitize` runs of the largest case use separate checkpoints. The test uses one saved batch and temporary files. It does not enumerate fields.

The first two commands regenerate all four cases and require a C++17 compiler with 128-bit integers, such as g++. The largest case took about 6.7 CPU hours in the recorded run. Use an empty work directory for a fresh run. To resume, use the same directory and release. See the [guide](computations/octic/even/README.md) for expected counts and instructions on resuming a run. The last command compares the new batches with the archived ones.

~~~sh
python3 -B computations/octic/even/run.py --first-three
python3 -B computations/octic/even/run.py --last-only --jobs 4 --work fresh-octic
python3 -B computations/octic/even-audit/compare_batches.py fresh-octic/ordinary/full
~~~

## Additional checks and full regeneration

For the additional checks use SymPy 1.14 and PARI/GP 2.19.1. Run from the repository root, with GP on the search path. Check each log for errors and the final `PASS`.

```sh
python3 -B computations/support/check.py
gp -fq -s 128M computations/support/minor.gp < /dev/null
gp -fq computations/grid/reduce311.gp < /dev/null
```

The standard-library command `run.py all` relies on archived records for the Hecke and interval calculations. The [guide to Computation 8.7](computations/bounds45/README.md) explains how to regenerate the 500 GP jobs. The [guide to Computation 8.8](computations/4511/README.md) covers column 11. For this column, use the replay commands below. For the other sections follow the [archive instructions](computations/sections-2-6/README.md). The external rational-point theorem is used as published. No code here recertifies that theorem.

## Local power tests in Computation 8.8

The 500 jobs in [bounds45](computations/bounds45/README.md) used GP 2.19.1. The 2,500 local calculations in [4511](computations/4511/README.md) used GP 2.19.0. Both sets of mathematical records are included. For a new computation use PARI/GP 2.19.1, which [corrects a problem with nonintegral inputs to nfislocalpower, item F4](https://pari.math.u-bordeaux.fr/archives/pari-announce-26/msg00007.html).

The [separate GP run](replay4511/all.txt) confirmed all 25,233 pair tests for 2,500 odd parts using PARI/GP 2.19.1. The [driver](replay4511/README.md) reads the 498 additional class number records from the archive and makes all certified orders available before executing any local job. This covers $(-1007,11,34)$ without changing drivers. If $d$ clears the integral-basis denominators of $h$, the element $h d^k$ is integral and represents the same class modulo $k$th powers. The [GP routine](replay4511/power.gp) checks integrality and $q\nmid d$ before calling the local test with that element.

After `python3 -B run.py all`, run the following from the repository root with GP on the search path.

```sh
python3 -B replay4511/replay.py sample
python3 -B replay4511/replay.py powers
python3 -B replay4511/replay.py all --workers 4
```

The first command uses $w=1007$. The second compares the two representatives within GP 2.19.1 for 128 fourth-power and 6,728 fifth-power tests. The third repeats the explicit local tests on both signs through $w=4999$, including all 25,233 pairs. Require `GP_REPLAY_PASS`. The earlier offline command checks the 12,796 short proofs separately. Both checks use the saved quintic class number data. The [guide](replay4511/README.md) explains checkpoints, expected totals and the limits of the comparison.

## Citation and license

Zhong-Peng Zhou. *fermat-odd-part-bounds*. GitHub repository. <https://github.com/zpzhou-research/fermat-odd-part-bounds>

The [MIT License](LICENSE) applies to the author's code, including the code cells in the notebook. Third-party material retains its original terms. The explanatory text and recorded outputs are excluded from this grant.

Copyright © 2026 Zhong-Peng Zhou.
