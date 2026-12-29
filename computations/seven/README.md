# Local checks for exponent seven

Use Python 3.10 or later with assertions enabled. From the repository root run

~~~sh
python3 -B run.py seven
~~~

Compare the result with [output.txt](output.txt). The first two programs use only small finite fields and integers.

| Location | Program | What is checked |
|---|---|---|
| Theorem 1.1(i) | [bridge.py](bridge.py) | All ten signed triples satisfy the equation. The five absolute values of the first coordinate are nonsquares modulo 16. |
| Appendix B.1 | [bridge.py](bridge.py) | Degrees of factors of the reduced polynomials at 3, including both signs for the scaled reductions. |
| Appendix B.1 | [tri_check.py](tri_check.py) | In the cubic field over the field of three elements, the first differential coefficient for one pair is a² + a. Summing its three conjugates gives 1. |
| Theorem 2.8 | [check.py](../box457/check.py) | Reconstruct the part with u ≤ 2046 and check the 88 saved pairs from the complete rectangle. |

The classification for $(2,3,7)$ and the exclusions for $(3,7,7)$ and $(3,5,7)$ rely on the references in the proof of Theorem 1.1(i). Checking the ten triples verifies the substitution and the square obstruction for $(3,4,7)$, but does not prove that the list is complete. The [box calculation](../box457/README.md) and [field enumeration](../octic/even/README.md) have separate commands for full regeneration. Neither runs in this check.

For the discriminant, the algebraic identities of the point attached to a pair and the differential in Appendix B.1, run the following with SymPy 1.14 and compare with [algebra.log](algebra.log).

~~~sh
python3 -B computations/seven/algebra.py
~~~

The [additional checks](../octic/even-audit/README.md) include an independent computation of the trace in characteristic zero using PARI/GP.
