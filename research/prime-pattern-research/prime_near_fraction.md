# Extending the incremental calendar past TF66

## Protocol · 2026-12-19

Use the [64-snapshot baseline](prime_near_snapshots.md)
of 139,864.64 and 160,604.24 years. Continue the same
uniform TF66 near-square scan in 64 equal steps to TF67,
then up to \(1.40625\cdot2^{67}\), subject to the
[smaller queues](prime_near_compact_queue.md) fitting
in 4 GiB. Keep one M4 thread, one T4, every earlier
launch, the final-population model, 75-day reserve,
.002002 execution loss, sampler, primary and independent
replay costs. Charge a new generator setup and a public
update for every added band even if no tests launch there.
Leave each launched test running to completion. Require
the chosen last update to be available for at least one
complete primary and its replay.

* Widen the existing public-prime strike benchmark to
  68 bits by parameterizing only the word width. Leave
  the original default at 66. Compare the same two
  implementations on the last 2,048 eligible sieve primes
  below \(2^{67},\ 9\cdot2^{64},\ 11\cdot2^{64},\,
  2^{68}\) and check 256 above \(2^{66}\) for the lower
  transition. Use the existing deterministic 2,040-bit
  start. Check both returned positions by direct integer
  evaluation on every member, and repeat the original
  width on a small 66-bit panel. Freeze the greater
  of the previous 1.42431641 µs and the slowest panel's
  faster median over five alternating passes. No full
  near-square label or production search.
* Extend the finite mean, variance and prime-count
  enclosures to \(w=\log_2 B\le67.5\) and use the exact
  common-factor cancellation in the existing ratio bound.
  Keep the older conservative variance at the earlier
  checkpoints. Use 20 ns per odd integer for continuation,
  50 ns per range or strike, 3,600 seconds startup per
  added band and 60 seconds per rank rebuild. Test 50 ns
  generation and twice the new arithmetic charge. Permit
  a different last checkpoint at each linear price.
* Find the earliest day whose latest feasible checkpoint
  clears the half-odds comparison. Test all earlier final
  checkpoints at the winning and previous days, retaining
  the best feasible product floor. If a possible crossing
  occurs before the next publication, verify that fixed
  final expenditure separately. Compare a secant estimate,
  lower final density and the original TF66 crossings.
  Treat the day comparison as a sufficient model budget.
  Give no one-year credit for a stage taking millennia.

## Results

Under the same near-square density and performance assumptions,
a sufficient 50% calendar is **139,031.87–159,372.02 years**.
The additional sieve bands save 832.77 and 1,232.22 years
against the 64-part TF66 calendar. Relative to the original
[whole-bit TF66 schedule](prime_near_wide.md), the savings
are 1,344.32 and 1,743.74 years. All times include the primary
proof, independent signed replay and reserve.

| Linear seconds | Last cutoff | CPU sieve years | Primaries | At last cutoff | Mean survivors rounded out |
|---:|---:|---:|---:|---:|---:|
| 0 | \(73\cdot2^{61}\) | 137,090.60 | 1,974,229 | 27,561 | 2,992,785–2,994,194 |
| .001 | \(84\cdot2^{61}\) | 158,272.21 | 1,968,767 | 13,582 | 2,983,792–2,985,198 |

The respective depths are 67.189825 and 67.392317 bits.
The final survivor probabilities are about one in 2,775,908
and one in 2,767,568. Use zero prior exclusions, independent
prime flags of probability \(e^\gamma w/332192808\) only
on the final survivors, and uniform draws without replacement
from the latest published list. The final depth is chosen
before sampling. These are alternative models at the different
cutoffs. No new observation of prime frequencies enters them.

| Linear ms | Winning day | Probability one day earlier | Probability on winning day |
|---:|---:|---:|---:|
| 0 | 50,781,390 | .499999999997282 | .500000001771354 |
| 1 | 58,210,631 | .499999990410702 | .500000108194782 |

At zero linear cost, one further release is feasible, but
it gives a weaker lower bound. Ending there instead crosses
on day 50,781,436, with just 196 primaries on that list.
At 1 ms the best release is also the deepest feasible one.
The [independent replay](prime_near_fraction_check.py) used
launch indices counted forward, a log product and a 36-digit
direct multiplication recurrence. It confirmed both sides
of both crossings and the winning releases among 75 and 85
feasible choices starting at TF66. Even the closer preceding
day is below half by \(2.71826\cdot10^{-12}\). The displayed
precision checks the arithmetic. The precision of the hardware
and probability models is much lower.

| Reoptimized comparison | 0 ms years | 1 ms years |
|---|---:|---:|
| TF66 only | 139,864.64 | 160,604.24 |
| Central | 139,031.87 | 159,372.02 |
| Secant bound | 139,732.10 | 160,177.80 |
| Lower final density | 139,069.71 | 159,415.41 |
| 50 ns generation in added bands | 139,280.39 | 159,725.69 |
| Double arithmetic cost in added bands | 139,286.42 | 159,734.11 |

The lower density uses \(3.6999/(P_{\rm hi}H\log2)\)
with \(H=332192808\) and the finite survival upper endpoint,
including the small rounding margin. The secant comparison
favors shallower final depths 66.599913 and 66.794416.
The [annual comparison](prime_near_annual_cutoff.md)
reaches at most TF50.21 under the central annual prices.

## Measured work and storage

The [benchmark](prime_near_wide.c) keeps the earlier
66-bit default. For the 68-bit version use the same split
after 64 bits. The high limbs are at most 15, the sum of
the two high products and carry fits in 74 bits, and the
final shift is four. The radix-scaled Horner multiplier
is \(2^{132}\bmod p\). The highest required power-of-two
exponent bit is at most 66 for the public-prime inputs.
Both implementations produced the same two indices in
each case. Direct substitution checked both on the
[original progression](prime_near_wide.md).

| Upper boundary divided by \(2^{64}\) | Binary µs | Doubling µs |
|---:|---:|---:|
| 8 | 1.45507812 | 1.42236328 |
| 9 | 1.43408203 | 1.40576172 |
| 11 | 1.43994141 | 1.41748047 |
| 16 | 1.44482422 | 1.42529297 |

Each entry is a CPU median over five alternating passes
on 2,048 active primes. Including the 256-prime transition
panel, there were 16,896 verified strikes. Dropping the
unit translation failed all 16,896 and truncating the
two large products failed all 8,448 carry controls.
The 256-prime default-width check verified 512 strikes.
Its faster median of 1.46093750 µs is a small-panel noise
check. The registered continuation price uses the four
large panels and the prior floor, giving 1.42529297 µs.
These times measure public-prime arithmetic alone.

The [six-byte enumerator](prime_near_compact_queue.md)
fits at most 657,140,754 base entries in a projected
4,207,150,592 bytes for the whole CPU sieve, including
64 MiB of workspace and 384 KiB for releases. All 1,563
records at 176 bytes fit. Independent T4 memory and
checkpoints are separate. The 20 ns price assumes at
most 40 ns per queued mark plus the component rates in
that analysis. Neither the multi-gigabyte queue nor a
full-size primary was timed.

For \(j=1,\ldots,64\), take \(B_j=2^{66}+j2^{60}\).
Then for \(j=65,\ldots,90\), take \(B_j=j2^{61}\).
All boundaries align at \(8\cdot2^{16}\). With \(S=2^{26}\)
and \(T_0\) the 64-part TF66 time, release \(j\) at
\[
 T_j=T_0+j(3600+60+6S\cdot 5\cdot10^{-8})
       +10^{-8}(B_j-2^{66})
       +1.52529297\cdot10^{-6}(\pi_+(B_j)-\pi_-(2^{66}))
\]
in seconds. This charges two strikes per active emission,
fresh setup for both streams at each step and every
publication. TF67 completes in 119,728.71 years and the
last available grid endpoint in 169,809.95. Use the
[earlier prices](prime_near_snapshots.md) through TF66,
including CPU launch allowances, the T4 primary and
independent replay times with one-second handoffs, 75
days of reserve, .002002 absolute execution loss and
\(2^{-128}\) sampling loss per launch.

## Supply and numerical checks

In the [wide supply calculation](prime_near_wide_supply.md)
replace \(j\) by \(w=\log_2 B\le67.5\). The combined
product error increases to at most .000235564, the
harmonic mass is below 3.046 and the .000214 relative
count allowance about the four-term expansion still
holds. The count is at most
\(1.032\,2^{67.5}/(135\log2)<2^{61}\).
For the same uniform 2,040-bit start, Bonferroni orders
31 and 32 give the common CRT rounding bound
\[
 R=\sum_{r=0}^{32}\frac{2^{63r-2040}}{r!}<2^{-130}.
\]
The single-position discrepancy is at most
\(a=3.046^{32}/32!+R<1.147\cdot10^{-20}\).
The ordered-pair allowance
\(6.092^{33}/33!+R+2a<9.087\cdot10^{-12}\).
Thus the earlier variance \(V=S+1.62\cdot10^{-10}S^2\)
covers all releases. The complete-period survival is
above \(2.995/67.5\), so cancellation in the
[common-product ratio](prime_near_snapshots.md) still
costs under \(2\cdot10^{-16}\) in finite-start margins.
Even at this lower endpoint the mean exceeds the full
2,200,000 launch cap by over 777,645. Chebyshev bounds
the chance of a shorter list by .00011218. The actual
calendar uses the smaller missing-slot charge from the
[nested proof](prime_near_nested.md).

For fixed day and price, place the full schedule
backwards once. Stopping at an earlier release combines
all later launches into its final block. The [grid replay](prime_near_fraction.py)
checks every feasible final starting at TF66. It also
checks the central and timing-stress bracket days back
through TF65. With even the best possible screening
ratios through TF65, \(1-(1-p_{65})^M-.002002<.5\)
at those counts \(M\), covering all earlier cutoffs.

For efficiency write \(s_i=\log B_i,\ t=\log B_{\rm final}\).
The lower ratio for an earlier launch has the form
\[
 r_i=a_i/t+d s_i-2\cdot10^{-16},\quad
 a_i=s_i\left(1-\frac{1/s_i+3/(2s_i^2)}{210}
                   -\frac2{B_i-2}\right),\qquad
 d=\frac{1/t-1/(2t^2)}{210t}.
\]
Accumulate the first and second moments of \(a_i,s_i\)
with launch multiplicities, including their cross term.
For \(E\) earlier launches the log product lies between
\[
 U-\frac{Ep^3}{3(1-p)}\quad\text{and}\quad
 U=-p\sum r_i-\frac{p^2}2\sum r_i^2 .
\]
In the slope correction bracket \(1/(1-pr_i)\) by
1 and \(1/(1-p)\). The curvature and secant terms use
the original expressions. The code confirms the selected
release by direct 54-digit products, comparing against
the upper score bounds for all alternatives at both
neighbors. It reproduces both original TF66 crossings.

At a fixed final cutoff above TF65 the product bound
increases with the deadline on this grid. A one-release
advance raises an earlier ratio by at least .00016,
since the logarithmic separation is at least
\(\log(128/127)\) and the derivative is above
\(.999/(\log B_{\rm final})\). For all the tested rates,
\(3.46\cdot10^{-7}<p<3.63\cdot10^{-7}\), the product
of miss factors exceeds .44 and every earlier mean
exceeds \(2.97\cdot10^6\). The gain exceeds
\(2.4\cdot10^{-11}\). The increase in the slope charge
is below \(pV/((2.97\cdot10^6)^2(1-p))<2.9\cdot10^{-12}\).
The curvature increase is below \(10^{-11}\) by
substituting \(2M/(2.97\cdot10^6)\) for the sum and
\(2/(2.97\cdot10^6)\) for its increment. A move onto
the final list drops both contributions for that launch.
Inserting a new earliest launch gives over \(9\cdot10^{-8}\)
before corrections since \(r_i>.63\). Both shortfall
bounds increase by less than \(4\cdot10^{-10}\) for one
addition by the mean gap above. For the secant, a move
to the final list decreases the average marginal loss
over early slots, and an insertion costs at most \(.371p\)
in extra missed mass against at least \(.44p\) before
the shortfall correction. This justifies bisection on
the best feasible fixed stopping point. The latest-only
check at zero linear price holds the same last release
throughout its additional 46 days.

## Reproduction

~~~sh
rtk proxy clang -O3 -std=c11 -Wall -Wextra -Werror prime_near_wide.c -o /tmp/near66
rtk proxy clang -O3 -std=c11 -Wall -Wextra -Werror -DSIEVE_RADIX_BITS=68 prime_near_wide.c -o /tmp/near68
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_fraction.py /tmp/near66 /tmp/near68
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_near_fraction.py --rate 1.42529297
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_near_fraction_check.py
~~~

Two builds, the width pilot, the earlier snapshot
regression and two pricing passes used 6.77 M4 CPU
seconds, 6.97 summed wall seconds and 55,738,368 bytes
peak RSS. Two independent checks used .48 M4 CPU
seconds, .51 summed wall seconds and 19,857,408 bytes
peak RSS. The two queue replays used .20 M4 CPU seconds.
No accelerator or cloud computation was used.

