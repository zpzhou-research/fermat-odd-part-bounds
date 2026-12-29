# Local checks for Sections 4 and 6

Run the following commands in this directory with Python 3.10 or later. They use only the standard library and perform all arithmetic with integers. Leave assertions enabled.

```sh
python3 -B verify.py --compare
python3 -B scalar.py
```

The expected outputs are in `verify.log` and `scalar.log`. Both scripts read the original archives in `../sections-2-6/` as data when comparing records. They leave these archives unchanged.

## The uniform divisor in Computation 6.8

Running `python3 -B verify.py` without `--compare` needs no input files. It constructs one representative of each orbit at each of the 15 split primes through 149, includes both coordinate axes and omits the singular fibres. It computes both traces by direct summation. For the quadratic extension it pairs conjugates and takes the quadratic character of the norm. It factors the gcd of the two differences for every orbit, including the auxiliary prime itself separately in the exceptional set. The output lists the sets, their union, every product in the finite comparison and the full product for other primes.

The minimum is 13,382,504,721,421 at 17. The older calculations in `proof-35.zip` went up to 271, so the minimum for that larger set of auxiliary primes differs. The optional comparison checks the 15 sets individually against `evidence/ray.json` and the multiplicities of the 1,159 triples against `evidence/points.txt`.

## The last test in Computation 6.11

The starting integer is 304,513,198,781, with exponent 11 and ratios 10 and 9 in either order. The program calculates its label 76 modulo 751, runs through all 757 representatives and evaluates the two character sums only for the 44 with this label. None yields the required pair modulo 11. With `--compare`, the script checks these 44 records and reads the ratios on the two relevant lines from `evidence/p11_N33.json`.

The Hecke calculation, the common eigenspaces and the interval search through 691 use the original method and archives. For full regeneration see the Section 6 instructions in [the archive guide](../sections-2-6/README.md). This short check covers the new divisor calculation and the last local test only. It does not establish completeness of the Hecke lines or of the preceding enumeration.

## The scalar test in Theorem 4.4

The additional script `scalar.py` recomputes the two small-prime tests at 7 and 17 directly. It reads the 13 signed triples remaining in `proof-34/log/full34.json` within `proof-34.zip`. For each triple it enumerates the exact fibre by listing all cube roots for each fourth power. It checks the trace set, the automorphism and discriminant conditions, and the strict Hasse bound used to deduce equality of the two traces. The computation includes the extra twist 6 for 27a1 used in the archived sieve.

To regenerate the 13 triples themselves use `proof-34/src/replay34.py` following the [archive guide](../sections-2-6/README.md). Keep the rows with no factor of 3 in the base. The longer computation uses C++17 and PARI/GP as well as Python.
