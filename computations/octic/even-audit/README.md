# Additional checks for Proposition 2.1 and Appendix B

Run here with Python 3.12 and PARI/GP 2.19.1 available as `gp`. Keep assertions enabled.

~~~sh
gp -fq local.gp
python3 -B audit_inputs.py ..
python3 -B ../next/checksaved.py
python3 -B audit_saved.py ..
~~~

* [local.log](local.log) records the derivative example at 7, the elliptic curve and the differential trace at 3. Require empty standard error and a final PASS.
* [audit_inputs.log](audit_inputs.log) checks six local tables, the bounds and the first three coefficients in all four cases. It does not generate the subsequent coefficients.
* [replay.log](replay.log) checks the 156 archived batches of the largest case with the existing verifier.
* [audit_saved.log](audit_saved.log) starts from the 321,743 archived rows. It tests the polynomial discriminant, irreducibility and field discriminant directly using PARI. The counts at these three steps are 4,403, 2,682 and 0.

The last two commands start with the same list of polynomials. Of the
4,403 passing the discriminant test, 944 passed the small root and local
tests. Independently, PARI found 2,682 irreducible polynomials among the
4,403 and computed their field discriminants. None was $-2^6 5^6 7^7$.

## Comparing two full runs

We also [repeated the enumeration](../even/README.md) for all four
discriminants. For the largest case, [compare_batches.py](compare_batches.py)
compared the second run with [full.zip](../next/full.zip). The
[results by trace label](compare_batches.log) record agreement in all 156
batches. We retain one copy of the matching polynomials.

For a full run made from `even/` with `--work work`, use this command here.

~~~sh
python3 -B compare_batches.py ../even/work/ordinary/full
~~~

The program also accepts a second ZIP with the same layout as `full.zip`.
It compares the prefix lists, the counters at each stage and the candidate
rows in order. Only elapsed times and line endings are ignored. Compare
the two runs after generation. These checks do not start the search.
