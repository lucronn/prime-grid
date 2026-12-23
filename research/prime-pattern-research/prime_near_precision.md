# Publishing smaller sieve increments after TF64

## Protocol · 2026-12-19

Compare the [64-part calendar](prime_near_fraction.md) against
1,024 equal increments per doubling above TF64. Keep the earlier
64-part grid through TF64, the same population, 75-day reserve,
primary, signed independent replay, .002002 execution debit,
pilot prices and finite-start moments. Retain the two previously
chosen final cutoffs \(73\cdot2^{61}\) and \(84\cdot2^{61}\)
at zero and one millisecond per linear operation respectively.
Check both adjacent fine cutoffs at the new deadlines. The
primary comparison uses the fixed endpoints. Require a saving
of at least ten calendar years at both prices. Also compute a
64-part control with the same conservative moment treatment.

Publish the latest completed list on a clock determined solely
by the public sieve-prime counts and the input lengths. Charge
all generation, arithmetic, restarts, publication, range work
and handoffs. Keep constant online history. Use the planned
depth as a lower bound at each launch, the final lower mean in
all moment denominators and the existing nested product bound.
Check the width and component-rate assumptions on the narrower
bands. Reproduce the old brackets, compare adjacent days, and
independently check winning signs with decimal arithmetic.
The experiment uses only small scheduling arithmetic.

Before measurement, telescope the three increasing emission
prices at TF64 and TF66. Charge the cumulative upper count at
the current price and subtract only the price increases times
the lower counts at earlier transitions. Apply this accounting
to both new schedules. In addition to the prepaid CPU time,
budget \(\lceil\Delta/(27\cdot10^{12})\rceil+4\) seconds per
publication gap of integer width \(\Delta\) to absorb launches
when the CPU is paced by the actual public counts.

## Follow-up after the fixed-endpoint replay

Both immediate deeper neighbors scored higher at the respective
new winning days. For a separate exploratory comparison, rank all
feasible fine endpoints at and above TF66, using the two-moment
log expansion from the [fractional calendar](prime_near_fraction.md)
with the new conservative denominators. Freeze the top choice at
the registered winning day, find its own adjacent-day bracket and
recheck the competing endpoints at both days. Confirm the selected
endpoint by direct multiplication. Keep the original fixed-endpoint
result as the primary comparison even if this refinement succeeds.

## Results

The smaller increments save **15.19 and 17.97 modeled years**
at the original final cutoffs. Comparing rows with identical
moment and clock assumptions attributes 14.47 and 17.16 years
to the finer publication grid itself. The additional CPU work
at fixed endpoints costs .35 and .37 CPU years respectively,
concurrent with the T4. One year of operation reaches none of
the finer bands.

| Calendar | Years at 0 ms | Years at 1 ms |
|---|---:|---:|
| [Original fractional endpoints](prime_near_fraction.md) | 139,031.87 | 159,372.02 |
| Revised clock, 64 parts | 139,031.15 | 159,371.21 |
| Revised clock, 1,024 parts | 139,016.68 | 159,354.05 |
| Fine grid, exploratory endpoints | 139,016.54 | 159,354.05 |

The column prices one T4 linear operation. The original model
assumes a uniform 2,040-bit start, \(S=2^{26}\) distinct
near-square positions, zero prior exclusions, independent prime
flags **only** on the final list and no label-dependent scheduling.
The [primary and signed independent replay](prime_near_snapshots.md)
take \(332198947\) square equivalents each at .0066899224 T4
seconds, plus respectively \(332200996\) and \(332211232\)
linear operations, and one second of handoff each. Reserve 75 days
and the replay before fitting whole primary steps. A year in
these long schedules has 365.25 days. The table gives sufficient
budgets under the stated assumptions.

| Linear ms | Days | Final cutoff / \(2^{57}\) | CPU years to final publication, upper | Primaries | Guaranteed final-list launches |
|---:|---:|---:|---:|---:|---:|
| 0 | 50,775,841 | 1,168 | 137,062.42 | 1,974,014 | 27,746 |
| 1 | 58,204,067 | 1,344 | 158,244.07 | 1,968,545 | 13,708 |
| 0 | 50,775,790 | 1,180 | 138,507.90 | 1,974,012 | 7,218 |
| 1 | 58,204,067 | 1,348 | 158,725.03 | 1,968,545 | 7,766 |

The last column counts planned launches on the all-miss path,
subject to the short-list charge below. The first two rows
are the registered fine-grid comparison. The exploratory
optimization saves another 51 days at zero linear price.

| Final cutoff / \(2^{57}\) | Previous day | Reported day |
|---:|---:|---:|
| 1,168 | .499999969682587 | .500000087887473 |
| 1,344 | .499999884418506 | .500000002099950 |
| 1,180 | .499999989772053 | .500000108496261 |
| 1,348 | .499999917445870 | .500000035127244 |

## A clock that needs only the latest published list

For the doubling from \(2^g\) to \(2^{g+1}\) take every endpoint
\(2^g(1+i/h)\) for \(0\le i<h\), beginning at TF43.
Use \(h=64\) below TF64 and \(h=1024\) above, ending at a
preselected final cutoff. For the control \(h=64\) throughout.
Let \(\Pi(B)\) count the emitted primes through \(B\), the two
classes \(1,7\bmod8\). The prices per such prime, including
two 50 ns strike or range operations, are
\[
 (a_0,a_1,a_2)=(1.13027344,1.52431641,1.52529297)
                     \cdot10^{-6}\ {\rm s}.
\]
Use the first through \(C_0=2^{64}\), the second through
\(C_1=2^{66}\), and the third thereafter. Through phase \(r\),
the cumulative emission component of the public clock is exactly
\[
 a_r\Pi(B)-\sum_{\ell<r}(a_{\ell+1}-a_\ell)\Pi(C_\ell).
\]
This follows by adding the disjoint prime ranges. For a guaranteed
publication time insert the [upper count](prime_near_supply.md)
at \(B\) and the lower count at each price change, using the
[wide extension](prime_near_wide_supply.md) over TF64. This
cancels uncertainty on the part of the work charged at the same
rate on both sides of a transition.

Add the following CPU seconds to both clocks.

* Pay \(1000+2200000+.001 S\) up front, including the original
  CPU coordination allowance. The first update covers \([0,2^{43})\).
* At every update of width \(\Delta\) pay \(60+6S(5\cdot10^{-8})\)
  for publication, rank building and range work. Pay \(5\cdot10^{-9}
  \Delta\) for generation through TF64. Above that point pay
  \(10^{-8}\Delta\) and a fresh 3,600 seconds per band for both
  base generators, allocation and reset.
* To pace the worker while allowing CPU interruptions at T4
  launches, pay an extra
  \(H=\lceil\Delta/(27\cdot10^{12})\rceil+4\) seconds per update.
  The first launch comes after the first publication. Thereafter,
  every update takes less than \(8\cdot10^{-8}\Delta+4000+H\)
  seconds including one extra second for boundary overlap.
  Indeed the fraction of emitted primes among \(\Delta/4\)
  positions is below .17 by interval Brun–Titchmarsh, and
  \(10^{-8}+.17a_2/4<8\cdot10^{-8}\). Primary starts are over
  2,200,000 seconds apart. The number of one-second launch
  operations intersecting a gap is at most one plus this length
  divided by 2,200,000, strictly below \(H\).

The worker tallies the actual public emissions and waits at
each publication until the clock based on these counts. This
clock depends on the public cutoffs alone. All padding assumes
the component times cover the work of each band, including
launches, for the realized start. Publishing as soon as a
label-dependent computation happens to finish would need a
different independence argument.

Use a working bitmap, a published bitmap and an attempted set
as in the [original pipeline](prime_near_pipeline.md). Build
the pending snapshot and its rank tree separately and swap them
in at the public time. During the build, mask a newly attempted
bit from both the live tree and the copied portion, or skip it
when its word is reached. Update counts in the pending tree
consistently with its copied words. Reserve an additional
16 MiB for the shadow bitmap, tree and scratch. The previous
[peak](prime_near_compact_queue.md) including 384 KiB of
metadata then becomes **4,223,927,808 bytes**, below 4 GiB.
Only a fixed number of counters, cutoffs and timestamps must
be live. Public prices are integral in \(10^{-14}\) second
ticks, and signed 128-bit totals suffice. The larger arrays in
the replay are for the offline comparison. T4 arithmetic and
checkpoint storage are separate.

### Generation on the shorter bands

Through TF64 retain the [two original streams](prime_near_full.md)
and their \(2^{20}\)-position segments. Above TF64 use the
[compact single stream](prime_near_compact_queue.md) twice with
\(2^{16}\)-position segments and a new queue for each pass.
Every endpoint is segment-aligned. The shortest new band is
\(2^{54}\) integers. In the direct and queued visit bounds
replace the processed-position count by \(M=\Delta/4\) and
use the same Euler-product bounds, with \(2\pi(R)/M\) for
the queued endpoint correction at base limit \(R\). For the
first range the crude \(\pi(R)\le2^{28}\) suffices.

| Upper depth | Minimum \(\log_2\Delta\) | Direct visits / \(M\) | Queued visits / \(M\) | Emissions / \(M\) | Assumed ns per queued visit | ns per odd, upper |
|---:|---:|---:|---:|---:|---:|---:|
| 56 | 37 | 2.52 | .40 | .17 | 25 | 9.133 |
| 64 | 50 | 2.52 | .475 | .124 | 25 | 9.956 |
| 67.5 | 54 | 2.40 | .76 | .12 | 40 | 19.276 |

The emission bound is \(4/\log(\Delta/8)\) per processed
position. The table uses the original 3 ns scan, 5 ns emission,
1.5 ns direct mark, 8 ns direct record and 10 µs segment prices.
The arithmetic prices are from small public-prime panels.
Sustained queue, CPU handoff, primary and proof costs remain
projections.

## A conservative product for possibly deeper launches

Round every upper publication time up to a second and add one
more second for numerical slack. Schedule the maximum number
\(M_0\) of complete primary steps backwards from the budget
remaining after reserve and replay. Let \(m_j\) be the counts
at each **guaranteed** cutoff, computed by differencing the
numbers of steps fitting after the upper times. There are
\(b_0\) guaranteed final launches and \(E=M_0-b_0\) earlier
launches. A launch uses the latest physically published list,
which can be deeper, and excludes every prior attempt.

Write \(t=\log B_{\rm final}\), \(p=e^\gamma t/(332192808\log2)\).
For each guaranteed earlier cutoff, use the
[common-factor ratio lower bound](prime_near_snapshots.md)
\(r_j\) with the \(2\cdot10^{-16}\) finite-start subtraction.
By nesting, the true ratio of final to actual mean is at least
the ratio for the guaranteed cutoff. Every actual mean is at
least the [final lower mean](prime_near_fraction.md) \(u\).
The common variance bound is \(V=S+1.62\cdot10^{-10}S^2\).
Substitution in the [nested product inequality](prime_near_nested.md)
therefore bounds failure before execution losses by
\[
 (1-p)^{b_0}\left[
 \prod_{j<{\rm final}}(1-pr_j)^{m_j}
       \left(1+\frac{pEV}{u^2(1-p)}\right)
      +2V\left(\frac{pE}{u}\right)^2
 \right]+B_{\rm short}.
\]
Even if an earlier launch has already reached the final list,
one may treat its true ratio as one and charge the same extra
moment terms. For \(g=u-M_0>0\), the shortage debit is the
smaller of \(pV/(4g)\) and
\((1-(1-p)^{M_0})V/(V+g^2)\). Subtract .002002 and
\(M_0 2^{-128}\) from success for execution and capped sampling.

This use of one lower mean avoids needing the earlier grid's
minimum spacing argument. At fixed total, advancing one early
launch increases its ratio, leaving the moment allowances
unchanged. Moving onto the final list also decreases both
corrections. When a new launch fits, its extra factor reduces
the leading failure probability by over \(.44(.63)p\) for
the tested brackets, since \(M_0\le2200000,\ p<3.63\cdot10^{-7}\).
The extra linear and quadratic penalties together cost under
\(2\cdot10^{-11}\) using \(u>2970000\). The missing-test
penalty is the smaller throughout the brackets, and increases
by less than \(2\cdot10^{-11}\) per addition since \(g>770000\).
Thus the adjacent days bracket the crossings for these fixed
stopping points.

## Checks and limitations

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_near_precision.py
~~~

The [check](prime_near_precision.py) replays the original adjacent
days, uses integer ticks and log products for the search, and
checks both sides with forward launch indices and 40-digit direct
products. At zero linear price the neighboring cutoffs scored
.500000019246 and .500000150766 on day 50,775,841.
At 1 ms they scored .499999983078 and .500000016798 on day
58,204,067. For the exploratory comparison there were 1,185
and 1,354 feasible endpoints from TF66 onward. At both adjacent
days the winning lower bounds beat the other score enclosures
by at least \(2.81\cdot10^{-10}\) and \(1.80\cdot10^{-9}\).
These comparisons rank alternative fixed models without looking
at prime labels. They give no evidence about the accuracy of the
assumed prime density.

The two low-priority runs used **1.26 M4 CPU seconds**, 1.34
summed wall seconds and 24,428,544 bytes peak RSS. No GPU, cloud,
training, inference or full-size search was needed. The added
publication frequency accounts for about .01% of the calendar.
Further timing precision alone has little potential to close
the gap to one year.
