# Divisibility in Theorem 2.2

The inputs are the two levels and the auxiliary primes in the proof of Theorem 2.2. This computation constructs the matrices and counts points from scratch. It reads no saved numerical input. It does not search for solutions up to a height.

NumPy 2.3.5 requires Python 3.11 or later. From the repository root run

~~~sh
python3 -m pip install numpy==2.3.5
python3 -B run.py divisibility457
~~~

Tested with Python 3.12.16 and NumPy 2.3.5 on 64-bit Linux. Run with assertions enabled. In this directory the equivalent entry point is `python3 -B verify.py`. Compare with [verification.log](verification.log) and check that the program exits successfully after printing `Finite claims verified`.

| File | Calculation | Check |
|---|---|---|
| [points.py](points.py) | All square values of a and all b with nonzero discriminant, plus the nodal trace values used in the proof of Theorem 2.2 | 17,728 smooth pairs at ten primes, including zeros of a or b |
| [algebra.py](algebra.py) | Norm enumeration, splitting matrices, projective lines, orbits, reversal and trace | 13 orbits at level 2 and 3,200 at level 32, each with the fixed factor at 5 |
| [modules.py](modules.py) | Exact ranks for even z, followed by simultaneous eigenspaces modulo 7 for even x | Three ranks equal to 5, then dimensions 1600, 900, 144, 24, 10, 6, 4 |
| [verify.py](verify.py) | Run all three calculations | Both sums and products vanish on the four remaining columns at 11 and 31 |

For example, at 3 the four smooth pairs give traces 0, 3, 2 and 3 modulo 7. Only the two pairs with a equal to zero give the required 3. The nodal trace is 4. Since a is the square of x, this forces 3 to divide x in the even-x case. At a split prime use the sum and product together.

The norm bounds use integer square roots. Point counts use signed 64-bit integers with q at most 151. The fifth powers are below 10^11 and even the terms before norm reduction are below 10^13. The rank calculation at level 2 uses rational elimination. In elimination modulo 7 the byte products are at most 42 and sums of reduced entries are at most 12. Basis changes have at most 3,200 summands bounded by 36. Each Hecke application sums at most 170 reduced entries and reduces again before the next application. All these matrix sums fit signed 32-bit integers. At each step the kernel computed using independent rows is tested against every row. If this fails, the program stops.
