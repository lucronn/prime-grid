# Reusing both signs in one quartic scan

## Protocol · December 20, 2026

For \(X=2^a\) write \(N=X^4+tX^3+vX^2+1\) and
\(s=t(-1)^a\). The [317-row plan](prime_norm_window_wheel_quarticpair.md)
requires \(v+s=0\bmod3\) to certify both bases 3 and 6.
One shared vector scan already considers both signs before
discarding other rows. Add \(v+s=-1\bmod3\), where \(N=1\bmod24\),
and omit \(v=-3,-2,-1,0,2\) from the full integer range
\([-239,239]\). Keep the original 317 labels per exponent where
eligible. Select the first odd prime from 5 through 61 with
Jacobi symbol −1 on each added candidate, discarding any candidate
without one. Verify the alternate base and its double on small
inputs. Use exact external small scalar corrections at the rare
signed steps and unit-scale squares. Check that the new endpoints
still give actual proofs. Investigate algebraic exceptions on
the extra rows. The census and probabilities concern the surviving
population only.

Freeze the 53-bin prefix, 4,096 exponents per bin starting at
83,048,202. Rebuild physical width bounds with both signs of the
joint field catalog at the native six-bit width. Clip new rows by
their actual capacities, protect all old labels and check the
wider proof. Count the two families through TF17 and TF18, with
and without the Jacobi gate. Compare the old prefix to 9,117,194
and 8,611,931. Require independent agreement on all TF17 row bins
and selected TF18 bins, including the two signs at duplicated
multipliers. Include a direct check of the witness gate. Reject
any incorrect exclusion or missed direct strike.

Use the slower measured fused full-Horner rate 13.2545426786 ms,
the larger setup and the entire paired compilation per slot.
Model all earlier setup, reserve, transfer and independent proof
charges. Additionally allow one minute per slot for external
corrections, one minute in the independent proof and full
preprocessing of all added candidates. Compare the original
nine releases at .8, 1.6, 1.8 and 2 ns per phase, with 5 ns per
integer for generating primes and 10 µs per prime per release.
The primary comparison is 1.6 ns. Eligibility, conditional prime
rates, deep thinning and dispersion on the new cohort require
explicit assumptions. Verify the relative TF18 survival in each
cohort. Report how much slower arithmetic can get and how much
less likely primes can be before losing the advantage.

Select on TF17. Use the prior queue allocator with first and
second releases at depths 52 and 56 ending at (1,2), (1,3),
(1,4), (2,4) or (2,6). Charge the next 0–28 bins at one
intermediate depth 58–60, followed by depth 60 or 61 strictly
above that intermediate depth. Test utilization 86–96 in steps
of two and width caps 4, 6, 8, 12 and 16. As before, pad the
last quota in steps of 512 until the exponential and independent
rational TF17 scores both exceed .50005. Minimize modeled elapsed
time. Freeze the plan before checking TF18 or measuring phase
times. Require TF18 rational score ≥.50 and TF18 survival at
least .90 of nominal on each used cohort prefix. Require a saving
against the older schedule on the paired clock, and test the
observed maxima plus full setup against that schedule at 1.6 ns.

Use fresh seeds 20261220531 and 20261220532, eight primes per
distinct depth per seed with three alternating timing passes
including two small positive controls. Compare the whole scalar,
whole vector and split vector strike lists and require correct
sign coding. Check every individual measured split against
10 µs plus 1.6 ns per phase. A timing failure rules out a
universal empirical price. This is a local M4 experiment, one
low-priority CPU thread. No new T4 request or full Euler power.

### Frozen before holdout evaluation

The count through TF17 is 9,117,194 old and 9,144,987 additional,
of which 9,144,274 have a selected witness. Search over 21,300
configurations gave 14,765 distinct plans. At 92% utilization
and a cap of eight bins the selected plan uses the following
(depth, end, slots, cumulative quota) tuples after 512 additional
tests at the last release.

~~~text
FROZEN = [
    (52, 1, 100835, 100835), (56, 2, 93611, 93611),
    (60, 4, 172792, 172792), (60, 7, 257626, 430418),
    (60, 11, 339714, 770132), (60, 18, 585201, 1355333),
    (61, 23, 403734, 403734), (61, 26, 227769, 642532),
]
~~~

The TF17 exponential and rational scores are .500083251
and .500073274. The physical TF18 validation and timed checks
use this frozen plan. The holdout counts were produced by the
same census process and withheld from plan selection.

### Sensitivity after the initial evaluation

The variance condition on the combined supply is stronger
than imposing it separately on each class with arbitrary
dependence. The score fell to .499638373 at dispersion 200.
Keep the original eight releases, depths, quotas and timing
observations. Check the prespecified probability gates again
with doubled dispersion, first under the original mean floor
and then jointly at .88 survival. Pad only the last amount
by multiples of 512, charging every slot. Report the first
point where all three scores exceed .50005, or a miss on
every allowable padding. This additional test uses the
already observed counts.

## Result

Using both signs saves **1.10795%** in the matched model at
1.6 ns, from 308,052.53 to **304,639.45 projected years**.
The CPU work falls by 7.865%. The new queue reserves 22,896
fewer complete tests, saving 8,135,995,095,632 modeled squares.
This local gain depends on unmeasured deep survival and conditional
prime probabilities on the additional family. No full target
power or target prime was obtained.

### Why the added candidates have a deterministic test

With \(y=(-2)^a\) the two signs give \(y^4+s y^3+v y^2+1\).
These are \(2+v+s\bmod3\), and all are one modulo eight.
The added class is one modulo 24. At a prime, both 3 and 6
would have Euler endpoint **plus** one, so the old minus-one
test would discard them. For each added candidate, use the first
odd prime \(b\) from 5 to 61 with \((N/b)=-1\). Since
\(N=1\bmod4\), reciprocity gives \((b/N)=-1\), and
\((2/N)=1\) gives \((2b/N)=-1\). This test requires only a
short periodic table for each base. A missing base leaves the
candidate unclassified.

Write \(L=2^{2a}\). For either selected base, a minus-one result
at exponent \((N-1)/2\) forces the order modulo every prime divisor
to be divisible by \(2^{\nu_2(N-1)}\), hence by \(L\).
A composite would be \((1+L)^2\) or at least \((1+L)(1+2L)\).
For \(N=L^2+(tX+v)L+1\) the former needs \(tX+v=2\), and the
latter exceeds \(N\). Conversely Euler's criterion gives minus one
at every eligible prime. The two bases support independent replays
using the wider arithmetic for the second. Distinct exponents
have disjoint size ranges. At fixed exponent the two cubic signs
are separated by \(2X\) in the coefficient of \(L\), exceeding
the multiplier span. The 633 distinct sign rows cover 474 values
of \(v\), with 159 represented twice.

The [witness replay](prime_norm_window_wheel_quarticwitness.py)
checked the algebraic exclusions at 316 added multipliers,
including multiples of three. Direct polynomial checks of
\(f(Y),f(Y^2),f(-Y^2)\) excluded reducibility, either square
sign and the exceptional negative four times a fourth power.
For an odd prime power obstruction, reflect the cubic sign
to one and suppose the reciprocal root is \(\beta^p\) in the
quartic field. Then \(\beta\) generates the field, is a unit
of norm one, and has polynomial \(Y^4-qY^3+c_2Y^2-c_3Y+1\).
All four conjugates and their inverses are bounded by
\(16^{1/p}\). Frobenius forces \(q=0,c_3=-1\bmod p\).
Newton sums excluded all 6,237 possibilities at primes through
13. At \(p\ge17\) the bounds give \(q=0,c_3=-1,|c_2|<3\).
The value −1 for \(c_2\) gives a rational root. For −2, 0, 1,
2 respectively the power sums at 5, 128, 14, 5 exceed the
triangle bounds. The binomial criterion then excludes power
substitution factorizations. These checks give no numerical
prime-rate lower bound.

On 3,160 distinct small inputs at \(a=9,\ldots,18\), FLINT
gave 277 primes and 2,883 composites. Both signed Euler paths
matched modular powering and the labels, 6,320 endpoints.
For a negative digit of the exponent use \((r+cN)/b\), where
\(c=-rN^{-1}\bmod b\) is centered with any tie opposite the
sign of \(r\). Positive digits multiply and recenter. Use the
same rule for \(2b\). At most eight corrections are needed
outside the unit-scale chain in the \(X^2\)-scaled representation.

The [full-size GMP check](prime_norm_window_wheel_quarticwitness.cpp)
uses \(a=83,052,291,\ t=1,\ v=-72\), a TF18 survivor whose first
witness is 61. Bases 61 and 122, dense values near both centered
limits, and both correction directions gave eight exact checks
including the two ties. The slowest measured host operation was
32.990 ms. Eight at that rate take .264 s excluding transfers and
packing. The projection charges 60 s per slot across both families
in addition to all previous charges. The host test does not time
a complete square chain on these rows.

### Census and validation

The [expanded sweep](prime_norm_window_wheel_quarticdual.c)
keeps the two signs distinct with one additional address bit.
It uses the same three sliding binary fractions as the earlier
scan. The 16-lane necessary condition is independent of the sign
gate. All starts are even. The unsigned residue recurrences and
the 128-bit reciprocal numerator fit through 61 bits, since
\(4p<2^{63}\) and \(2^{64+\lfloor\log_2p\rfloor}\le2^{124}\).
A scalar correction of the tentative quotient uses a remainder
below \(2p\). The [independent implementation](prime_norm_window_wheel_quarticdualcheck.c)
instead swaps the two signs on the second half of a period when
\((-2/p)=-1\). It checked all 33,549 TF17 row bins and 1,899 TF18
row bins before the witness gate. The census also checks each
periodic witness table by direct powers and enumeration of squares.

| 53 bins | Original | Added |
| --- | ---: | ---: |
| Raw positions within width | 63,303,611 | 63,305,951 |
| TF17 survivors | 9,117,194 | 9,144,987 |
| TF17 with a selected base | 9,117,194 | 9,144,274 |
| TF18 survivors | 8,611,931 | 8,638,208 |
| TF18 with a selected base | 8,611,931 | 8,637,548 |

The bounded base list excludes 713 added TF17 survivors
(.00780%), including 660 TF18 survivors. Direct substitution
verified that \(a=83,050,360,\ t=v=1\) survives TF18 and has
no selected base. The number of missed primes is unknown.
The schedule uses only the first 26 bins, which yielded
9,306,635 and 8,790,679 eligible survivors through TF17 and
TF18. At the used same-depth prefixes, observed TF18 survival
relative to \(17/18\) ranged from .999468 to 1.000535 on the
old rows and .999360 to 1.000702 on the added rows.

The field catalog found 698 distinct primes. Both cubic signs
and both primary and proof paths passed 30,336 endpoint twists.
Peak short and wider loads were .9999999892 and .0353697046.
The short bound relies on the same six-bit threshold model as
the previous plan. Full deterministic replay uses the wider
bound. Actual T4 timings still come from the two earlier rows.

### Matched projections and failure conditions

The [full replay](prime_norm_window_wheel_quarticdual.py) reconstructs
the previous score .500081889 and the new .500083251. The two
rational checks give .500073274 and .500073960. An independent
calculation from signed bin counts, timings and quotas agreed.
The eight releases charge 2,181,282 slots, 725,134,745,200,166
squares, 304,564.65 T4-years, an initial 68.32-year delay and
6.48 years of other costs. Both forecasts use the slower paired
full-Horner observation and the larger measured setup. The new
forecast charges the extra 218,922,659 positions across the full
grid, all paired builds per slot and a 60-second proof correction
allowance on top of the old wider replay and 75-day reserve.

| Phase ns | Old M4 years | New M4 years | Old elapsed | New elapsed | Saved |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .8 | 167,815 | 167,728 | 308,039 | 304,626 | 1.1080% |
| 1.6 | 284,104 | 261,759 | 308,053 | 304,639 | 1.1080% |
| 1.8 | 313,176 | 285,267 | 333,276 | 317,093 | 4.8558% |
| 2 | 342,248 | 308,774 | 362,349 | 340,601 | 6.0019% |

Compared with the old 1.6 ns price, the new schedule breaks
even at 1.69408 ns or at an additional 148.54 µs per primary
square, varying one price at a time. Base assumptions are
the previously published conditional prime law, .90 mean
survival relative to \(17/k\), combined variance at most
100 times the mean and the existing execution and carry debits.
For every prefix the sum of two cohorts with separate variance
bounds of 100 times their means has variance at most 200 times
the combined mean by Cauchy–Schwarz. This permits arbitrary
cross-cohort count correlations. The conditional prime assumption
is separate.

The nominal frozen scores fall to .496600 at 99% of the prime
rate, .499930 at .88 survival, and .499638 at doubled dispersion.
The nominal exponential score crosses .50 near .9997602 of its
assumed rate. Filling the last 11,029 unused slots costs 306,180
years and moves the rate crossing to .9946234. In the additional
sensitivity, dispersion 200 requires 3,072 extra slots at .90
survival. At .88 it takes 4,608 extra and 305,283.22 years,
still .899% below the old nominal comparison. The three scores
there are .500095519, .500069429 and .500071904. This reuses the
same observations. A universal lower bound on the actual rate
remains open.

The [timing harness](prime_norm_window_wheel_quarticdualtime.c)
agreed on all lists. Small controls gave 475 and 496 hits.
A further 64 planted cases covered both cohorts, both signs,
every lane and prime lengths 56, 57, 60 and 61 bits. The
first run had zero overruns in 384 matched split observations
on 64 high primes. The maximum ratio was .800786. Charging
each release's sampled maximum plus full setup gave 224,742
M4 years and 305,275 elapsed years. Two repetitions on these
same inputs passed again with projections of 304,637 years.
These are short local samples. Production prime generation
and sustained scan prices remain assumptions.

At the frozen 1.6 ns rate, release six starts delaying the GPU
below 13.04039 ms per square. A 10% faster GPU gives only a
4.67% elapsed saving without rescheduling. The direct TF17
alternative costs 341.15 modeled days for three attempts or
392.11 for four including independent proof and reserve.
Doubling candidate supply has not improved prime probability
per shallow attempt. The next arithmetic experiment should
price a fresh faster queue alongside any GPU improvement.

### Reproduction and compute

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticwitness.py
rtk proxy nice -n 19 clang++ -std=c++17 -Wall -Wextra -Werror -O3 -I /opt/homebrew/opt/gmp/include prime_norm_window_wheel_quarticwitness.cpp -L /opt/homebrew/opt/gmp/lib -lgmp -o /tmp/quartic-witness
rtk proxy /usr/bin/time -l nice -n 19 /tmp/quartic-witness
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticdual.py
~~~

The final census, queue and validation run took 9.62 M4 CPU
seconds and 9.75 wall seconds with 89,718,784 bytes peak RSS.
The main development runs and repeats used approximately 35.5 CPU
seconds in total. Ancillary checks were partially timed. The
largest measured process was the independent scalar check at
293,027,840 bytes peak RSS. All major computations used one
low-priority thread. There was no new GPU assignment.
