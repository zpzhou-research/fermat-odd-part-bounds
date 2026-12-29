# The support lemma and the genus-six appendix

Run the following commands from this directory. The recorded versions are Python 3.12.16 with SymPy 1.14.0 and PARI/GP 2.19.1.

```sh
python3 check.py
gp -fq -s 128M minor.gp
```

Compare standard output with [check.log](check.log) and [minor.log](minor.log). A successful run has no errors and ends with `PASS`.

## What the calculations check

- [check.py](check.py) verifies the degree-three map and the invariants of the two elliptic curves. It computes the two values of the modular function on the plane quartic in Table 2 of [Poonen, Schaefer and Stoll](https://math.mit.edu/~poonen/papers/pss.pdf) from the definitions in §7.1 and Lemma 7.7. This checks the entries in Table 3. The identification of the twist and the completeness of the list of rational points are published inputs from §7.5 and §12.3.9.
- The last part of `check.py` verifies the resultant, computes the logarithm columns modulo 32 by Newton sums and checks the two congruences for even parameters in the appendix.
- [minor.gp](minor.gp) certifies the class number of the degree-18 field and computes the precise ten columns in the appendix, in the stated order. Rows 2, 5, 8, 9, 11, 12, 14, 15, 17 and 18 have determinant 6 modulo 7. The numerator for the cube-root calculation is divided by the sixth power of the uniformizer in the number field before reduction modulo 49.

The new proof of the uniform support bound uses the published point calculation on the Klein quartic. It requires neither the class number calculation above nor the logarithm computation on the genus-six curve. The historical `uniform` directory in `../sections-2-6/proof-37.zip` contains a different proof of the earlier support bound. The ray class and Hecke calculations for the stronger numerical estimates still use the same 377 models per exponent.
