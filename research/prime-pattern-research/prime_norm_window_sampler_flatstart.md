# Charge the first screening interval per segment

At cutoff exponent 70 million the wheel alone can start the
[concurrent two-attempt schedule](prime_norm_window_sampler_overlap.md).
Charging the first band from 20 to 32 at the same rate as later bands
gives a one-year conditional floor of .50008313 at 2,040 µs per bit
plus 10 ms per visit. A flat price of 2 seconds for screening a whole
2,048-position segment through exponent 25 allows a slope of 2,080 µs
per bit. These are service budgets. Actual acquisition time remains open.
All rows assume Dirichlet GRH for candidate supply, full overlap and
the existing projected T4 proof and independent replay calendar.

## First interval

Keep 12,288 cubic segments, the original wheel through \(2^{20}\),
and the two screening clocks. Let \(B\) be the last exponent covered
by the initial exact response for a fee of \(F\) seconds per segment.
Use \(H_0=F+.001w+1.25=F+3.298\) in the clock calculation to cover
handling, movement and rounding. The previous fee was \(.03w=61.44\).
For \(B<32\), charge one ordinary band from \(B\) to 32. Thereafter,
starting at \(\max(B,32)\), use the finer schedule with increment
\(\max(\lceil\sqrt{10u}\rceil,\lceil u/128\rceil)\) clipped at the
final exponent. The price is \(.01+10^{-6}x(v-u)\) seconds on each
visited band. At \(B=20\) the first band is visited with certainty.
All the other visit rates use the existing
[unequal-cutoff estimates](prime_norm_window_sampler_laddercost.md#ordered-outcomes-in-a-segment).

| Initial exponent \(B\) | Flat seconds \(F\) | µs per bit \(x\) | Net floor |
| ---: | ---: | ---: | ---: |
| 20 | 0 | 2,040 | .50008313 |
| 20 | 0 | 2,050 | .49969605 |
| 25 | 2 | 2,080 | .50029385 |
| 25 | 25 | 2,050 | .50005303 |
| 32 | 61.44 | 2,050 | .50026843 |
| 32 | 65 | 2,050 | .50005533 |
| 40 | 96 | 2,050 | .50004818 |
| 50 | 126 | 2,050 | .50000807 |
| 64 | 157 | 2,050 | .50000782 |
| 80 | 183 | 2,050 | .50005711 |
| 128 | 237 | 2,050 | .50002921 |

Even at the 2-second price the slope improvement over 2,050 is
only 1.46%. Starting from the wheel removes the need to meet a
separate initial price while giving up 0.49% of that slope.

## A uniform gap

After the flat response, omit the interval \((2^B,2^C]\) uniformly
and start the finer schedule at \(C\). In the delayed version, each
position still clear after the last band pays 1,000 seconds to get an
exact response for the omitted interval. This restores the original
final marks before choosing the leading symbol of the segment.
During the gap experiment require each intervening response to give
an exact presence bit for eligible prime hits or their count modulo
16. An unrestricted count of composite hits can include products
from a skipped interval. For prime counts the
[first-wrap estimate](prime_norm_window_sampler_scalar.md#the-first-occupied-interval)
still charges every possibility of 16 distinct hits in any paid band,
without conditioning on earlier outcomes. Retain this debit even for
exact bits.

For \(b=B\ln 2,\ c=C\ln 2\), put
\[
 R_+=\frac{c+1/(2c)}{b-1/(2b)},\qquad
 R_-=\frac{c-1/(2c)}{b+1/(2b)}.
\]
The product bounds bracket the reciprocal density of the omitted
interval between \(R_-\) and \(R_+\). On arriving at \(C\) charge the
first visit with upper rate \(U_B\), taking \(U_{20}=1\). For each
later visit, including the final gap response at \(h\), use
\(R_+U_u\). These rates are below one on all tested later visits.

To verify this substitution for the
[finite sieve](prime_norm_window_sampler_mix.md), remove the same
prime coordinates from every eligible set. At small cutoffs the
Bonferroni reciprocal sum decreases and the independent product
increases. At large cutoffs all recursive anchors have exponent at
least \(218999000/(4096\cdot80)>668>C\). The actual reciprocal
density ratio \(R\) thus multiplies every product in the recursion
by the same factor. For a terminal reciprocal harmonic mass, remove
the omitted primes from the permitted denominators as well. Stripping
all powers of one such prime \(p\) loses at most a factor \(1-1/p\)
in the lower bound, by summing the geometric series of possible powers.
Thus the wheel density in the harmonic estimate becomes \(V/R\)
and the normalized terminal error is unchanged. All endpoint counts
are bounded by the previous counts. The cubic coefficient line argument
still freezes the other labels, and every slot difference is below
the wheel bound. This yields the same joint error allowances through
four sites.

For delayed restoration the nested stopped costs give moments
\(\sum_i U'_i(t_i^r-t_{i-1}^r)\) for \(1\le r\le4\), where \(t_i\)
is the accumulated price after step \(i\). Keep the full final
lower mark rate and ordered symbol bounds. For permanent omission
replace the upper and lower mark rates by \(R_+m_+\) and \(R_-\ell\)
in the ordered symbol bounds \(a,b\). Even with unlimited segments
and zero acquisition time this particular two-attempt comparison
can credit at most \(1-(b/(a+b))^2\). This ceiling concerns the
comparison alone. The actual success probability remains unresolved.

The permanent credit column rounds up. The other probability columns
round down and include all time and error charges for delayed recovery.

| Gap \(B,C\) | Flat seconds | Permanent credit | Delayed at 2,050 | Lower µs per bit | Delayed at lower price |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20, 32 | 0 | .361216 | .45235413 | 1,300 | .50018178 |
| 25, 32 | 2 | .439298 | .48023752 | 1,630 | .50109173 |
| 32, 40 | 61.44 | .448681 | .48159674 | 1,660 | .50013170 |
| 32, 50 | 61.44 | .369612 | .45803173 | 1,340 | .50039587 |
| 32, 64 | 61.44 | .296038 | .42613445 | 1,050 | .50114609 |
| 32, 128 | 61.44 | .154476 | .31457347 | 540 | .50149467 |

The [192-bit replay](prime_norm_window_sampler_flatstart.py)
reproduced the original 2,050 row. It verified restoration and
four stopped moment identities on 7,168 synthetic cases. Permanent
omission changed the final bit in 466 cases. The analytic pilot
and replay together took 1.77 low-priority M4 CPU seconds, 2.08
summed wall seconds and 89,210,880 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_flatstart.py
~~~
