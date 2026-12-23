# Extending the quadratic sieve to 25 bits

The completed run of [the sieve and aggregate](proth_cm58band25.py)
removed **544,537** additional indices from the
[previous 13,876,596](proth_cm58lowpart.md). There are **13,332,059**
unresolved and 53,776,805 verified composite indices in this pool.
The remaining mask, one byte per original index, has SHA-256

~~~text
b4bece803856920e4d6a8831f06a32f8405de1d2767fc3a29fba83c3ca6565fd
~~~

Use \(n_i=1+58(2^{166096403}(3073+6i))^2\), \(0\le i<2^{26}\).
For \(2^{24}<p<2^{25}\) generate both roots by the
[quadratic forms](proth_diffusion_fareydouble.py).
An independent segmented prime sieve, Euler criterion for \(-58\)
and FLINT square roots reproduced the pairs of progressions.
Substitution into the original expression modulo \(p^2\) verified
every incoming hit, with zero repeated prime powers in this band.

| Measured quantity | Count |
| --- | ---: |
| Split primes | 492,755 |
| Raw factor incidences | 2,738,766 |
| Incidences after the previous exclusions | 555,551 |
| Indices with one, two, three or four new divisors | 533,663 · 10,735 · 138 · 1 |

For each incoming index of rank \(i\) in the previous list, assign
a distinct prime \(q_i\) above \(2^{24}\), in rank order. For the
incidence count \(c_i\), the exact denominator of \(\sum_i c_i/q_i\)
is the product over the indices with hits. Indeed only its own
numerator can survive modulo each \(q_i\), and \(0<c_i<q_i\) there.
The replay independently multiplied the selected primes and checked
equality to the reduced denominator, which had 14,602,959 bits.
The tag calculation uses the known incidences. Generating them
directly by sieving already identifies every exclusion.

Applying the [same heuristic](proth_diffusion_fareypool.md) with
1.78825 expected primes and independent uniform labels gives
5,167,666 direct tests for 50% success. With 2,300,000 T4 seconds
per test, a further verification and 1,000 setup seconds, this
would cost about 376,891 T4-years for this family. The count
reduction of 3.92% here comes from the divisor sieve. The prime
yield and per-test time are assumptions.

The run took 17.15 internal CPU seconds and 18.72 elapsed seconds.
The measured CPU components included 8.18 seconds for earlier
filters, 4.66 for the new band and checks, 0.63 for tag assignment,
0.23 for the product and 3.22 for the rational sum.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58band25.py
~~~
