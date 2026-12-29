# Octic fields with dyadic discriminant exponent 6

This directory runs the same tests for all four discriminants
$D=-2^6 5^b 7^c$ with $b\in\{4,6\}$ and $c\in\{5,7\}$.
The [proof](proof.md) states the local hypotheses, proves the coverage of the search
and gives the bounds for integer arithmetic and rounding. The search generates
its own input tables and uses no catalogue of number fields.

## Reproduce the calculation

From `even/`, use Python 3.10 or later with its standard library and a C++17
compiler supporting `__int128`. The default compiler is `g++`. Set `CXX` to
the executable name or path to change it. Keep assertions enabled.

```sh
python3 -B run.py --jobs 4
```

A successful run ends with `PASS all four discriminants at dyadic exponent 6.`
An unresolved polynomial, a failed process or an incomplete batch prevents
this message. The following two commands run the same calculation in parts.

```sh
python3 -B run.py --first-three
python3 -B run.py --last-only --jobs 4 --work work
```

The first command generates six tables in a temporary directory and runs the
three smaller cases in sequence. The C++ searches took about 57 CPU seconds
in the recorded run, excluding compilation, table generation and final checks.
For each triple and each trace label, the eight integers before `pass` count
prefixes remaining at lengths 1 through 8. The number after `pass` counts
polynomials entering the modular resultant tests. Elapsed CPU time is
cumulative within a triple and has no role in any test.

The last case took about 6.7 CPU hours in total. Wall time depends on the worker count and on the longest batches. The second command invokes
[the batch driver](../next/run.py) with `--mode full`, all five trace
labels and no restriction on the second coefficient. The driver enumerates
the admissible pairs $(a_2,a_3)$ for each trace label before launching any
batch. The five lists have lengths 14, 41, 26, 53 and 22. Each batch fixes
exactly one pair in one list. Thus the 156 batches are disjoint and cover
all surviving prefixes. The driver checks the exit status and candidate
count and prefix for each batch, then repeats the
exact arithmetic tests on the merged files.

Use an empty `--work` directory for a fresh run. To resume, repeat the second
command with the same directory. Never run two drivers in the same directory
at once. Only the last case uses multiple workers.

### Checkpoints for (6,6,7)

The driver stores each successful batch and its log together in a ZIP file.
It checks the candidate count and the first coefficients on every run.
Missing batches run again. A damaged archive stops the run. Remove that
batch to repeat it. The driver compares the five source files directly with
copies from the first run. Use a fresh directory if the sources or compiler
change.

Ordinary and `--sanitize` runs have separate directories under `--work`,
each subdivided by search range. Older runs and the distributed records
serve only for replay. They cannot skip batches in a new search.

From `even/`, test resumption, failure and corruption with one archived
batch and dummy processes, then compare the two prefix plans if desired.

~~~sh
python3 -B ../next/test_resume.py
python3 -B ../next/run.py --work plans --mode full --plan
python3 -B ../next/run.py --work plans --mode full --plan --sanitize
~~~

Both plans stop before the search batches. Expect 14, 41, 26, 53 and 22
prefixes and the message `Plan only. No exclusion.`

## Reading the results

Each tuple gives the number of polynomials entering the exact tests,
the number passing the discriminant and index test, the number also passing
the small integer root and local polygon tests, and the number unresolved
after all tests. Only the last count must vanish.

| $(6,b,c)$ | Entering exact tests | Index | Local | Unresolved |
|---|---:|---:|---:|---:|
| $(6,4,5)$ | 325 | 32 | 1 | 0 |
| $(6,4,7)$ | 6,915 | 363 | 15 | 0 |
| $(6,6,5)$ | 13,611 | 506 | 278 | 0 |
| $(6,6,7)$ | 321,743 | 4,403 | 944 | 0 |

[The recorded run](first-three.log) covers all five trace labels for each
of the first three cases at the full Hunter bound. For $(6,6,7)$ the batch
driver prints five separate tuples. Require its final message
`PASS (6,6,7) full all five trace labels`. Results at smaller cutoffs or
for a single trace label overlap this range and cannot be added to it.


## Repeating the full enumeration

A second run at the full Hunter bound reproduced all four rows. For the first
three discriminants every count in [the log](first-three.log) agreed. For
the last, we compared the five prefix lists and all 156 batches. The
[comparison](../even-audit/compare_batches.log) matched the eight search
counts and the count after the test at 3 for each batch, as well as all
321,743 polynomials in order within their batches.

To compare the output of the `--last-only` command above with the archive, run
the following from `even/` after the search finishes.

~~~sh
python3 -B ../even-audit/compare_batches.py work/ordinary/full
~~~

## Checking the saved polynomials

The [full log](../next/full.log) includes the final results for the five traces.
The [saved inputs](../next/full.zip) include each prefix list, batch output and log.
For a faster check with the standard library, run the following from this directory.

~~~sh
python3 -B ../next/checksaved.py
~~~

The [recorded check](../next/full-check.log) gives the result for each trace label.
The checker enumerates the pairs $(a_2,a_3)$ directly using the same
local tables and bounds as the search. It reads $a_4,\ldots,a_8$ from the
archive and repeats the exact tests. The Local column also excludes roots
in $[-12,12]$.

| Trace label | Entering exact tests | Index | Local | Unresolved |
|---:|---:|---:|---:|---:|
| 0 | 24,742 | 382 | 84 | 0 |
| 1 | 84,302 | 754 | 180 | 0 |
| 2 | 65,353 | 1,243 | 186 | 0 |
| 3 | 85,426 | 846 | 258 | 0 |
| 4 | 61,920 | 1,178 | 236 | 0 |

## Source files

* [run.py](run.py) sets the cases, generates the additional tables for
  $b=4$ and $c=5$, and checks that the first three searches completed.
* [tables.py](../next/tables.py), [graeffe.py](../next/graeffe.py) and
  [finish.py](../next/finish.py) supply the same bounds, rounding allowances
  and exact final tests in all four cases.
* [fast/octic.cpp](../fast/octic.cpp) accepts all four pairs.
  [next/octic.cpp](../next/octic.cpp) specializes the same search to
  $(6,6,7)$ and adds prefix listing and selection for checkpointing.
