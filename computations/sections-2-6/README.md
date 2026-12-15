# Archived calculations for Sections 2, 3, 5 and 6

The five ZIP files preserve the original sources and outputs of four calculations. They were collected in the v11 verification package. The table uses the numbering of the five-signature manuscript at v14.11. In particular, references inside the archives can follow earlier drafts. Section 4 supplies general arguments used in Sections 5 and 6.

## Offline record check

Run this command from this directory with Python 3.10 or later.

```sh
python -B check_archives.py
```

The program checks [the five original SHA-256 digests](ARCHIVES.sha256) and reads the archives as data. It uses only the standard library. It compares counts, labels and endpoints and checks arithmetic on recorded values. It does not run archived programs, rebuild the Hecke operators or certify exhaustive coverage of the original searches. In particular, checking that a surviving integer meets all recorded congruences cannot show that every survivor was found. The programs have no dependency on upper bounds or search budgets.

| Paper | Archive | What the offline check compares |
|---|---|---|
| Computation 2.6, Lemma 2.8, Theorem 2.9 | [proof-23.zip](proof-23.zip) | Initial counts, the four fourth powers and recorded descent counts, minima at 11 and 17, and the six stages at 13 ending at −10,950,407. |
| Computation 3.3, Theorem 3.4 | [proof-34.zip](proof-34.zip) | The restriction to the relevant 295 signed triples, including the 13 final triples at 11. |
| Computations 5.8, 5.10 and 5.11 | [proof-35.zip](proof-35.zip) and [extra-35.zip](extra-35.zip) | The minimum from the saved exceptional sets, 213 output digests, 208 levels, 728 lines and 250 residue systems. Check the recorded candidates and the last test at 751. |
| Computations 5.12 and 5.13 | [proof-35.zip](proof-35.zip) | Evaluate the recorded polynomial at −5, check its factorization, match the 19 primes with the saved nullities, and take the gcd of each of eight determinant pairs. |
| Computations 6.7 and 6.8, Proposition 6.10 | [proof-37.zip](proof-37.zip) | The products of forced primes, all 7,540 direct model labels, dimensions, the 20 relevant intervals and the remaining power cases at 11 and 13. |

## Reading or regenerating the calculations

Extract each main archive into a separate empty directory. The original README files in the archives describe the dependencies and commands for rebuilding the computations. Some steps are long. Keep the archived outputs unchanged and choose fresh working directories. The following details specify the subsets used in the paper.

- **Section 2.** Inside `proof-23/`, use `odd23-growth/cert/` for 11, 17, 19, 23 and the primes at least 41. For 29, 31 and 37 use `extension/cert/` through $10^{12}$ for both signs. The shorter run in the growth directory has a different endpoint. For 13 use `odd23/cert/stages.csv` and `pairings.csv`, starting with the 187 rows after the small-prime stage. The earlier million-bound calculation alone does not reach this endpoint. The full program starts at `verify.py`.
- **Section 3.** In `proof-34/log/extension.json` select $p=11,13,17,19$ and the rows with $b=0$. The exclusion of $3\mid z$ is proved in the paper. In this subset the older variable $W$ equals $w=|z|$. Compare with `log/full34.json`. The regeneration program is `src/replay34.py`.
- **Section 5.** The main archive has no common top-level directory. Its `evidence/run.json` identifies the sources and all 213 outputs. Of these, 207 level files are distributed separately in `extra-35.zip`. For inspection, extract those files alongside `evidence/p11_N33.json`. The production verifier `verification/verify.py` uses the larger limit $2{,}300{,}000{,}000{,}000$. The paper uses only $2\le n\le 2\cdot10^{12}$, with $n$ odd. The triple $(11,N_{33},304513198781)$ survives through 691 and fails at 751. For $p\ge269$ see `all_primes.py`, `check_small.py` and `bareiss.py`.
- **Section 6.** Use `proof-37/certificates/models*.json` for the direct computations, together with `validation/` for their interval results. For 11 and 13 use `report11W.json` and `report13.json`. The symbol $W$ in these two files denotes $w/3^{v_3(w)}$. The other exponents use $w$ itself. The separate `report11.json` concerns the shorter assertion about $w$ alone. For the ray calculations see `fermat37/results/ray.json`. The archive distinguishes reusing saved kernels from reconstructing all the matrices and includes separate directions for both.
