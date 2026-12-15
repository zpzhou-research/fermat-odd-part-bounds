# Verification records for Computation 7.11

This directory concerns the odd part of the last base in the equation
$x^4+y^5=z^{11}$. It covers both signs of $z$, all 2-adic valuations,
and all positive odd $w$ from 1 through 4999. It uses no height estimate.
The records refer to the computation in Section 7 of the lower-bound paper.

## Check the files offline

Use Python 3.10 or later. From this directory, run

```sh
python -B offline.py
```

The final line starts with `OFFLINE_RECORDS_PASS` on success.
The check uses only the standard library. It reads the ZIP files as data,
without executing the embedded Python source or starting PARI/GP.
Keep the original line endings. SHA-256 checks bind the program and inputs
to the archived requests.

The script reconstructs the signed labels, checks the class-number
transcripts, replays the 12,796 short witnesses and checks the small
congruences. It regenerates each GP request, verifies the recorded output
hashes, checks the coverage of the labels and compares the counts with
the archived report. The short witnesses use the routines in
`verifier/arithmetic.py` and `verifier/short.py`.

## Read the records

- `inputs/handoff.zip` contains the initial classification, short witnesses,
  auxiliary primes and 3,930 original class-number transcripts.
- `inputs/previous.json` contains 49 further transcripts.
  `inputs/fields.json` lists expected discriminants and 2-adic valuations
  of the class numbers.
- `review5000.zip` contains 498 additional class-number transcripts and
  2,500 GP outputs indexed by odd part. The recorded local run used
  PARI/GP 2.19.0. The copy of `resume5000.py` inside the archive is
  compared byte for byte with the source in this directory.
- `check5000.py` and `resume5000.py` are the original and resumed drivers.
  Both use `verifier/descent.gp`. The first driver supplied 1,877 completed
  outputs. The resumed driver supplied the other 623, allowing all available
  certified fields for each odd part.

Each sign has 22 labels, indexed by $j=0,11,20,21,\ldots,39$. The final
classification has 30 fifth powers, 382 further squares, 12,796 short
witnesses, 89,320 quadratic exclusions and 7,472 joint exclusions.
The only change from the initial classification is $(-1007,11,34)$.
This label reached the joint test with $m=16112$, whose class number 50
was already certified. The two pairs failed at 29 and 3. This accounts
for the change from 3,806 predicted quintic fields to 3,807 fields used.
Across the joint exclusions, the recorded outputs list 25,233 pairs.
An event code of 5 denotes the test at 5.

The offline check verifies the archived calculations to the extent above.
It relies on the recorded GP computations for the class groups,
the construction of representatives and the local exclusions performed
in GP. The descent, the perfect-power cases and the justification of
the short witnesses are proved in the paper. The 132 triples of Computation 7.8
are covered by this calculation. For the other exponents see the [records of Computations 7.7 and 7.8](../bounds45/README.md).
