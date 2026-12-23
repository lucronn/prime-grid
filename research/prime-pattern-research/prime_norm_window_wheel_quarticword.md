# Wider windows in the signed quartic prime search

## Protocol before measurement · December 20, 2026

The [sliding byte screen](prime_norm_window_wheel_quarticstrip.md) sends roughly 3%
of all exponent positions to an exact test for the two cubic signs.
Try extracting 16-bit words, keeping the 9 to 16 high bits available
in a single two-byte lookup and bounding the missing suffix in
each lane. Use high products with one truncated reciprocal, a
redundant remainder followed by a single subtraction, and no
quotient correction on the inner loop. Both signs still share all
three streams. Keep every possible match for exact substitution
in the [633 signed rows](prime_norm_window_wheel_quarticdual.md).

* Require agreement on every ordered strike with the existing
  scalar and SIMD routines, including starts at every lane and
  both signs on constructed high primes, near the original small
  cutoff, near the shift and padding boundaries and on long
  physical intervals. Check split calls, clipped suffixes and
  endpoint residues. Force an invalid window orientation and
  a tighter mask on constructed cases. Count misses. Run the
  correctness controls with undefined-behavior checks.
* Time with optimization and assertions enabled on a single
  low-priority M4 thread. In a pilot compare 16 primes each
  near 54 and 61 bits, seed 20261221317, on the 26-bin strip.
  Balance first visits and require faster total cost, both
  bands, paired median and both lead orders. Include setup and
  exact tests. Choose the fastest of 0.4, 0.6, 0.8, 1.0, 1.2 or
  1.4 ns per position covering all new visits with the existing
  10 µs setup. Also report the matched ratio applied to the
  1.6 ns control. Stop on a failed speed or correctness gate.
* For an accepted rate reoptimize the [3,003 depth choices](prime_norm_window_wheel_quarticsteps.md)
  on the same [confirmed GPU prices](prime_norm_window_wheel_quarticturn.md), with
  the original 54,55 opening and depth cap 61. Preserve the full
  cost and three score floors. Reproduce the control and verify
  every selected last slot. Count the change in whole proof slots.
  Compare to a frozen queue and to the measured ratio sensitivity.
  No extrapolation past the price and survival assumptions.
* For a fresh paired check use 16 primes per selected depth with
  seeds 20261221318 and 20261221319. Include every required window
  and clipped suffix on the union of the main schedules. Alternate
  calls in ABBA or BAAB order. Test both leads, both seeds, the
  pooled and median times. Count all budget misses, with even one
  miss rejecting complete empirical coverage. Reprice at the peak
  per physical interval or suffix plus full setup on each arm.
  Report sustained timing and prime-rate uncertainty. No full
  search, GPU or new Colab request.

## Pilot and additional comparison fixed before new visits

The [paired run](prime_norm_window_wheel_quarticword.py) gave 32/32 wins, medians
and both bands and lead groups below .407 of control time.
The two means including setup were .613726 and .247809 ns per
position. The original and word maxima were 86 and 32 µs for
106,496 positions. The new arm qualifies for the .4 ns price.
The matched multiplier on 1.6 gives .6460435 ns, rounded up to
.64605 ns for the scheduler. The same pilot rule applied to the
old arm selects .8 ns. Include .8 against .4 as a second matched
comparison to avoid giving the word arm sole credit for favorable
CPU conditions. Reprice all four policies in the fresh experiment.

## Slower timing protocol after the first confirmation

All 480 pairs favored the new filter, with a pooled ratio of
.463150. However the .4 ns/position model missed 34 of 288
visits, the .64605 model missed 5 of 352, and the 1.6 and .8
models missed 147 of 480 and 269 of 416 respectively. Keep
the timing failures. A second experiment will price the two
implementations at observed prices specific to each window.
Use only the eight single calls, eliminating the time-sensitive
sharing decisions. Charge the maximum observed single-call
time per window across the two measured plans of each arm
**plus** the entire 10 µs setup and 5 ns per generated integer.
In µs these measured single-call maxima were

~~~text
byte  15 15 31 38 44 69 65 32
word   9 10 18 14 17 28 25 13
~~~

On each arm choose the best of the same 3,003 queues under
these charges. Include one additional word schedule with
25% extra on the observed scan component. Check scores,
slot minimality and duplicate the critical path using reverse
cuts. Report the matched comparison, the prior 269,031.04
projection and the effect of charging visits on both arms.

After selection use new seeds 20261221320 and 20261221321.
Draw 16 primes per selected depth on the union of those
intervals, disjoint from the pilot and the first confirmation.
Balance ABBA and BAAB, verify every output, and count the
budgets exceeded with and without setup. As a direct adverse
check charge the greater of the scheduled scan time and every
fresh peak for that window on either of its selected depths
within an arm, preserving the full additional setup. Report
the full paired saving and any reversal. Empirical maxima
test sensitivity to observed conditions only.

## Exactness of the word filter

The [implementation](prime_norm_window_wheel_quarticword.c) takes the same 16 phases
as the byte filter, at an even starting exponent. At the first
exponent a of each block it maintains canonical
\(Z=4^a,\ I=4^{-(a+15)},\ Y=2^a\bmod p\) for the known sieve
prime \(256\cdot239<p<2^{61}\). For a canonical r, put
\[
 h=\max(0,48-\lfloor\log_2 p\rfloor),\qquad
 R=\lfloor 2^{112-h}/p\rfloor,\quad
 H(r)=\lfloor (2^h r)R/2^{64}\rfloor .
\]
R fits an unsigned word since p is odd. The shifted input is
below \(2^{49}\) if h is positive and below \(2^{61}\) otherwise.
Thus \(H(r)=\lfloor 2^{48}r/p-\epsilon\rfloor\) with
\(0\le\epsilon<1/8\). At any shift \(d\le32\) the quotient
\(H(r)\gg(48-d)\) equals the true quotient of \(2^d r\) by p
or is one low. The residual computed in the low 64 bits is
in \([0,2p)\), so one conditional subtraction is exact.
This handles both advances and candidate reconstruction.
The backward stream uses the existing exact 32-bit retreat.

For lane k the three offsets o are \(32-2k,2+2k,32-k\).
Set \(s=(-o)\bmod8,\ L=2^s\). A two-byte lookup at
\((o+s)/8\) followed by an s-bit left shift gives
\(L\lfloor H/2^{o+s}\rfloor\bmod 65536\). The integer
before wrapping underestimates the scaled quantity
\(2^{48-o}r/p\) by less than \(L+2^{-o}/8\).
The three excess terms sum to less than .094 because all
offsets are at least two. Let \(A,B,C\) be the three words
and \(L_A,L_B,L_C\) their respective L values.

A strike requires \(4^{a+k}+4^{-(a+k)}+t2^{a+k}+v=0\bmod p\).
Write \(P=0\) above \(2^{26}\), otherwise
\(P=\lceil65536\cdot239/p\rceil\). The scaled contribution
of v is bounded by P plus .234. Integrality therefore gives
the following necessary intervals modulo 65536.
\[
\begin{aligned}
 -L_A-L_B-L_C-P &\le A+B+C \le P,\\
 -L_A-L_B-P &\le A+B-C\le L_C+P.
\end{aligned}
\]
Adding the negatives of their lower endpoints gives identical
upper endpoints. An unsigned minimum and inclusive comparison
test the union using NEON. The surviving lanes are checked by
the original exact procedure. This changes only the work done
to enumerate the same exclusions. It applies on the tested
little-endian arm64 host.

## Correctness and speed

The [driver](prime_norm_window_wheel_quarticword.py) compares every ordered list to
the scalar reference. The sanitizer and direct Python polynomial
checks agreed on 150 strikes in 40 cases with 32 planted
lane/sign targets. Swapping the two opposite streams lost 129
strikes and pretending every word retained all bits lost 28.
The planted losses were 18 and 24. The two small primes 131213
and 131221 gave 78 and 72 positions on the longer control,
with exact agreement across restarts and every clipped suffix.
The pilot retained .22686% of lanes for exact checks versus
3.09434%. The 32 pilot pairs used .403777 of byte time.

| New panel | Distinct primes | Window and depth combinations | Faster pairs | Total time ratio | Paired median ratio | Two lead ratios | Two seed ratios |
|---|---:|---:|---:|---:|---:|---:|---:|
| Shared intervals | 144 | 30 | 480/480 | .463150 | .482759 | .460136, .466171 | .468377, .458038 |
| Single intervals | 160 | 18 | 288/288 | .496078 | .500000 | .493817, .498369 | .490206, .501862 |

Each pair aggregates two runs per arm with reversed order.
The time reductions were 53.6850% and 50.3922%, approximately
2.16× and 2.02×. Each prime can occur in multiple intervals.
The 60 and 36 extra positive control comparisons are outside
the timed ratios. These measurements are for the scan only.

## Cost including candidate proofs

The [shared-call comparison](prime_norm_window_wheel_quarticwordcost.py) checked the
two prior T4 receipts, using .01169784824054 seconds per square,
99.420782430025 s per slot and 34,716,269.8881 s fixed costs.
The first and last include the existing preparation, exceptions,
reserve and independent proof assumptions as detailed in the
[quarter-turn schedule](prime_norm_window_wheel_quarticturn.md). The modeled pipeline
has one T4 and one concurrent M4 thread. All calculations use
the 9,306,635 TF17 and 8,790,679 TF18 positions, conditional
survival, prime frequency and dispersion assumptions of the
[earlier model](prime_norm_window_wheel_quarticsteps.md). A faster scan makes deeper
screening attractive before committing to the GPU. The same
depths retain precisely the same integer candidates.

| Nominal ns per phase | Depths after 54 and 55 | Full slots | Years | Budget misses | At window peaks plus setup, years |
|---:|---|---:|---:|---:|---:|
| 1.6 byte | 59, 59.75, 60, 60.25, 61, 61 | 2,181,002 | 269,031.04 | 147/480 | 381,958.47 |
| .64605 word | 60, 61, 61, 61, 61, 61 | 2,159,722 | 266,347.70 | 5/352 | 314,797.53 |
| .8 byte | 59.75, 60.5, 61, 61, 61, 61 | 2,162,648 | 266,718.05 | 269/416 | 514,420.56 |
| .4 word | 60.75, 61, 61, 61, 61, 61 | 2,157,592 | 266,069.52 | 34/288 | 337,503.20 |

Holding the 1.6 depths fixed at the .4 price gives 268,953.81
years. Optimizing both at their respective pilot budgets of .8
and .4 ns saves .243148%. The .64605 matched ratio saves .997410%
against 1.6. Every timing model missed some held-out visits.
An independent reconstruction used the intersection size
\(\max(0,\sum_{b=i}^{j-1}J_b-\sum_{b=i+1}^{j-1}n_b)\)
for shared spans from i through j with joins J and counts n.
Taking endpoint differences reproduced the four nominal and
four peak clocks within .000001 year. The fixed .4 schedule
reaches 269,031.04 years at .4626182 ns per position.

### Single-window comparison on slower measurements

The [single-call replay](prime_norm_window_wheel_quarticwordpeaks.py) optimized
each row independently before opening the second panel.
All three score calculations cleared the original floors
and lost at least one floor with one fewer test.

| Scan budget | Depths after 54 and 55 | Full tests | Projected years | Exponential score | Fresh overruns before and after setup | Years charging all higher peaks |
|---|---|---:|---:|---:|---:|---:|
| Byte | 59, 59, 59, 59.5, 60, 60.5 | 2,205,984 | 272,242.63 | .500099442 | 0, 0 | 272,242.63 |
| Word | 59.5, 60, 60.25, 60.5, 61, 61 | 2,174,637 | 268,285.25 | .500090885 | 2, 0 | 294,297.64 |
| Word plus 25% | 59.25, 59.75, 60, 60.25, 61, 61 | 2,180,262 | 269,013.70 | .500091019 | 3, 1 | 286,814.95 |

Each schedule has 256 timing visits. At the first observed
prices the word schedule saves 31,347 tests, 3,957.38 years or
1.453623% (1.014751×) on the matched unjoined byte comparison.
A 1% lower prime frequency reduces its score to .496607727.
The fresh maxima across all depths in µs were 11,11,28,27,38,
61,40,24 on byte and 7,7,12,14,14,49,14,20 on word.
Charging every future call the higher of both measured maxima
for its window, plus 10 µs, reverses the fixed choices. The
reversal is 8.10% for word and 5.35% with the extra margin.

### How often can the higher costs occur?

The [post-measurement sensitivity](prime_norm_window_wheel_quarticwordbounds.py)
uses the exact time \(T=\max_i(C_{\le i}+G_{\ge i})+F\)
for CPU stages C, GPU work G and fixed costs F. In passes 6
and 8 let fractions \(x_6,x_8\) pay 49 and 20 µs respectively,
with every other visit at the earlier peak. Above the word
schedule's original times, cuts 6 and 7 grow by
\(26,570.10x_6\) years and cut 8 by
\(26,570.10x_6+12,419.86x_8\) years. The largest common
fraction keeping the plan ahead of the matched byte budget
is 16.9931%, or 4.9059% versus 269,031.04. With 25% padding
the thresholds are 28.1322% and 6.6624% respectively.

The two ordinary word overruns were each at most 10 µs over
the scan allowance. Every relevant window had 32 visits.
Even assigning both overruns to each affected pass bounds
their sample means by 28.625 and 13.4375 µs. Billing the
full setup again gives at most 268,518.32 years on those
sample means. This bound describes the observed sample.
Sustained overrun rates need independent data.

Each raised word peak is strictly below the corresponding
byte peak. For a common unjoined queue, every cut saves at
least the first call-count times 6 µs, or 94.276 years.
Using the byte depths therefore costs at most 272,148.36
years on the two word panels' maxima. Retrospectively choosing
the best of the same 3,003 queues at the combined word maxima
gives depths 54,55,59.5,60,60,60,61,61 and **269,042.56 years**
at .500091576. The rational scores are .500077743 and .500078438.
The queue uses 2,180,782 tests and 724,968,773,038,538 squares.
This saves 1.175449% or 1.011894× versus the matched unjoined
byte plan. The 11.52-year gap above the prior shared estimate
is small relative to timing uncertainty. Preserve the existing
269,031.04 reference. No target primality classification follows.

## Reproduction

Use Python 3.12 with python-flint 0.9.0, gmpy2 2.3.2, NumPy
2.5.5 and the prior GPU receipts. The bounds script replays
the reported peak vectors and counts. New physical measurements
can change them. Use the following commands from the project
environment with one thread.

~~~sh
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quarticword.py
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quarticwordcost.py --physical
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quarticwordpeaks.py
rtk proxy nice -n 19 python -B prime_norm_window_wheel_quarticwordbounds.py
~~~

The initial pilot and sanitizer run used .77 CPU seconds,
1.14 elapsed. The extended correctness replay used 1.78 CPU
seconds, 2.35 elapsed. The shared scan, single-call and
bounds runs used 4.74, 3.81 and 3.72 CPU seconds with
6.00, 4.22 and 4.19 elapsed. Peak reported RSS across runs
was 71,581,696 bytes. No GPU assignment or full Euler test
was needed for this measurement.
