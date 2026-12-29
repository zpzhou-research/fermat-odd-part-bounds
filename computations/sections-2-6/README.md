# Archived calculations for Sections 3, 4, 6 and 7

The five ZIP files contain the programs and abridged run records for four signatures. The table and the record checker use the numbering of the paper. Use the signature to identify the corresponding archive.

## Offline record check

Run this command from this directory with Python 3.10 or later.

```sh
python -B check_archives.py
```

The program checks that each ZIP file is readable and has distinct entry names, then reads the records as data. It uses only the standard library. It compares counts, labels and endpoints and checks arithmetic on recorded values. It does not run archived programs, rebuild the Hecke operators or certify exhaustive coverage of the original searches. In particular, checking that a surviving integer meets all recorded congruences cannot show that every survivor was found. The programs have no dependency on upper bounds or search budgets.

| Signature | Paper | Archive | What the offline check compares |
|---|---|---|---|
| $(2,3,p)$ | Computation 3.6, Theorem 3.9 | [proof-23.zip](proof-23.zip) | Initial counts, the four fourth powers and recorded descent counts, minima at 11 and 17, and the six stages at 13 ending at −10,950,407. |
| $(3,4,p)$ | Computation 4.3, Theorem 4.4 | [proof-34.zip](proof-34.zip) | The restriction to the relevant 295 signed triples, including the 13 final triples at 11. |
| $(3,5,p)$ | Computations 6.10 and 6.11 | [proof-35.zip](proof-35.zip) and [extra-35.zip](extra-35.zip) | The 213 output files, 208 levels, 728 lines, 250 residue systems, recorded candidates and final test at 751. |
| $(3,5,p)$ | Computations 6.12 and 6.13 | [proof-35.zip](proof-35.zip) | The value of the recorded polynomial at −5, its factorization, the 19 primes and their saved nullities, and the gcd of each of eight determinant pairs. |
| $(3,7,p)$ | Computation 7.8, Proposition 7.10 | [proof-37.zip](proof-37.zip) | All 7,540 direct model labels, dimensions, the 20 relevant intervals and the remaining power cases at 11 and 13. |

## Related checks

The two tests labelled `archive comparison` concern the auxiliary primes in Sections 6 and 7. The following scripts check the calculations used in the paper.

- **Section 3.** For the 21,283 pairs of exponents in Lemma 3.8 use [descent23.py](../descent23.py). The archived descent tests cover larger rectangles for $p=29,31$.
- **Section 4.** For the scalar test on the 13 remaining triples in Theorem 4.4 see [the local checks](../uniform35/README.md).
- **Section 6.** For the minimum in Computation 6.8 use [the primes through 149](../uniform35/README.md). The archive comparison uses primes through 271 and gives a different minimum.
- **Section 7.** For Computation 7.7 use [the five split primes](../ray37.md). The archive comparison checks products from separate ray class calculations. For Lemma 7.2 and Appendix A see [support and rank](../support/README.md).

## Reading or regenerating the calculations

Extract each main archive into a separate empty directory. The README files in the archives describe the dependencies and commands for rebuilding the computations. Some steps are long. Keep the archived outputs unchanged and choose fresh working directories. The following details specify the subsets used in the paper.

- **Section 3.** Inside `proof-23/`, use `odd23-growth/cert/` for 11, 17, 19, 23 and the primes at least 41. For 29, 31 and 37 use `extension/cert/` through $10^{12}$ for both signs. The shorter run in the growth directory has a different endpoint. For 13 use `odd23/cert/stages.csv` and `pairings.csv`, starting with the 187 rows after the small-prime stage. The earlier million-bound calculation alone does not reach this endpoint. The full program starts at `verify.py`.
- **Section 4.** In `proof-34/log/extension.json` select $p=11,13,17,19$ and the rows with $b=0$. The exclusion of $3\mid z$ is proved in the paper. In this subset the older variable $W$ equals $w=|z|$. Compare with `log/full34.json`. The regeneration program is `src/replay34.py`.
- **Section 6.** The main archive has no common top-level directory. Its `evidence/run.json` identifies the sources and all 213 outputs. Of these, 207 level files are distributed separately in `extra-35.zip`. Before comparing a new run with the saved results, extract those files alongside `evidence/p11_N33.json`. The production verifier `verification/verify.py` uses the larger limit $2{,}300{,}000{,}000{,}000$. The paper uses only $2\le n\le 2\cdot10^{12}$, with $n$ odd. The triple $(11,N_{33},304513198781)$ survives through 691 and fails at 751. For $p\ge269$ see `all_primes.py`, `check_small.py` and `bareiss.py`.
- **Section 7.** Use `proof-37/certificates/models*.json` for the direct computations, together with `validation/` for their interval results. For 11 and 13 use `report11W.json` and `report13.json`. The symbol $W$ in these two files denotes $w/3^{v_3(w)}$. The other exponents use $w$ itself. The separate `report11.json` concerns the shorter assertion about $w$ alone. For the ray calculations see `fermat37/results/ray.json`. The archive distinguishes reusing saved kernels from reconstructing all the matrices and includes separate directions for both.
