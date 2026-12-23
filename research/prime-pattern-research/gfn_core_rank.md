# Prime yield from the smoothest half of the disjoint GFN grid

## Protocol · December 21, 2026

The [odd axes](gfn_disjoint_grid.md) lower the cost of preparing
candidates. Does the same information select subsequent primes more
often at the same depth? Many repeated small prime components might
produce dependencies in short products beyond the conventional
screen. Under fresh local residues the score has no such predictive
power. The [sign study](gfn_sign_ranking.md) tested a different
quantity. Here test **increasing largest prime component** of D,
already supplied by the two axes. Fit no parameters. Use all known
components with multiplicity to reconstruct the bases.

* Use the 2,399 by 2,399 odd axes for \(B=2D,\ D=xy\) without
  using target labels or target survival. Independently sort each
  axis by SHA-256 of the ASCII string "core-rank-" followed by the
  decimal axis value. For \(j=2,3\) respectively take ranks
  [0,768) and [768,1536) on each side. Use \(N=B^{2^j}+1\).
  Leave the remaining axis entries and j=4 for a fresh confirmation.
  Remove perfect powers of D, deduplicate within a panel and remove
  all D in the intersection from both. Check that reduced powers
  are distinct. Preserve new selections before labeling either panel.
* Screen both panels exactly by all primes below 2,048. This covers
  every prime used in building either axis. Split D into bins of
  width \(2^{26}\) by integer quotient, also matching the exact
  bit length of N. Within each bin choose half rounded down by the
  smallest maximum component with common random priority for ties.
  Use NumPy PCG64 seed 20261222500+j on the ascending survivors.
  Compare the same slot count using that priority alone and the
  same priority after screening through 4,096. Leave any shortfall
  empty. Also report a diagnostic selecting all but the roughest
  one in sixteen, rounding the number removed down in each bin.
  Controls and scores use the identical B in each bin.
* Require an Euler failure or a rigorous primality decision on
  **every** common survivor. Use the base-three Euler test followed
  by a certificate with the supplied prime components of B.
  Independently replay each positive. Require a second reconstruction
  of the chosen prime counts and digests. Time preparation, scoring,
  screening, selected proof, replay and discarded labels separately.
  Keep duplicates, unresolved candidates and reserved data out of
  all prime-rate estimates.
* Primary comparison is the actual top-half prime count divided by
  the exact conditional mean of uniform selection within bins.
  Require at least 1.05× in both panels, one-sided p below .025
  under 4,095 conditional hypergeometric shuffles and 95% paired
  height-bin bootstrap lower bound above one. Use PCG64 seed
  20261222510+j, shuffles then 4,095 bin resamples. Require at least
  as many primes and occupied bins as deeper random selection
  on both panels. Any failure retires the proposed direction and
  keeps j=4 untouched. Report lift, recall, missed primes and
  costs. These finite panels share components. Inference assumes
  exchangeability within bins or representative blocks as applicable.
  No result on these powers validates the physical prime rate.
* As a separate sensitivity conserve total expected prime count
  over the modeled deep inventory. For the earlier 1,653,816
  nominal jobs and 1,748,000 supply illustration, compute how
  much a genuine two-tier uplift could change the job count when
  both tiers are needed. State the hazard assumptions explicitly.
  No new device work.

## Follow-up protocol after the two panels

Deeper screening won both small comparisons. Test whether one
extra bit pays for itself under the [latest three hardware
prices](gfn_shift_four.md) on both rectangles. Use the full
previous 79-bit preparation totals and the existing packed-list
score, fees, dispute, retry and proof allowances. At depth b
transfer the nominal or stressed per-job rate by b/79 and
each prefix survival floor by 79/b. Keep the variance multiplier,
sampling, incident and error assumptions. Assume the coverage
bounds continue to hold, with no further cost for validating
them. No claim of actual extra screening or of a calibrated
prime probability beyond the present depth.

* Check b=79 and 80 at both densities. Reproduce all twelve
  old prices to .01 year. Check both quota neighbors. Give
  the extra depth free modular work, paying only the .25
  residual per extra position at the current tariff. Also
  test extending the average high-band price. Hold all
  earlier work fixed. Compute the break-even added expense.
* Bound possible savings at **all real depths** b≥79. Use
  the gross discovery ceiling with the maximum prefix width
  credit and zero failure on every funded interval, while
  still charging for recovery. Lower-bound the expense on
  intervals 1/64 bit wide, checking both endpoints against
  b=79 and 80 prices. Above 86 bits compare added expense alone
  with the complete budgets. Require a bound below .5% in all
  twelve scenarios to retire depth alone under this cost floor.
  Report any near-optimal fractional depth as a bound only.

## Reduced powers with exact labels

The [holdout driver](gfn_core_rank.py) used all the small primes
on the supplied axes. Any odd prime q dividing \(B^{2^j}+1\)
has \(\operatorname{ord}_q(B)=2^{j+1}\), so only primes congruent
to one modulo that order need a direct check. Both screens precede
any ranking comparison on the resulting populations. Every
base is even and coprime to three. All \(N\equiv5\bmod12\).
Consequently the base-three Euler value must be −1 for any prime
N here. Each failure proves compositeness.

For each pass put \(M=N-1=B^{2^j}\). For every prime r in the
known product B require a witness a satisfying
\(a^M=1\bmod N,\ \gcd(a^{M/r}-1,N)=1\). The Euler pass supplies
both conditions for r=2 and the first for a=3. For any prime
divisor of N the order must then contain the full power of r in
M. Combining all r gives order divisibility of the group size by
M, forcing the prime divisor to be at least \(M+1=N\). This proves
primality. The separate replay used Python integer powers to
rebuild \(a^{B^{2^j-1}}\), raised it to \(B/r\) and checked its
r-th power and gcd. The distinct r recovered every occurrence
in B. All 446,130 common survivors received a decision.

| Counts | \(j=2\) | \(j=3\) |
| --- | ---: | ---: |
| Pairs | 589,824 | 589,824 |
| Distinct D | 587,040 | 586,922 |
| Perfect powers removed | 2 | 6 |
| Cores common to both removed | 5,480 | 5,480 |
| Eligible | 581,558 | 581,436 |
| Survive below 2,048 | 244,004 | 202,126 |
| Survive below 4,096 | 223,339 | 185,815 |
| N bits | 159 | 317–318 |
| Primes | 29,986 | 12,649 |
| Prime rate among eligible | 5.1561% | 2.1755% |
| Prime rate at 2,048 | 12.2891% | 6.2580% |
| Prime rate at 4,096 | 13.4262% | 6.8073% |

Both panels used 534 bins. Each primary count is compared with
\(\sum_i m_i\lfloor n_i/2\rfloor/n_i\) on the common screen,
where \(m_i\) and \(n_i\) are the observed prime and survivor
counts in bin i. Screening more deeply preserved every prime.

| Power and policy | Tests | Primes | Bins hit | Recall | Missed | CPU ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4, random | 121,873 | 14,883 | 528 | 49.63% | 15,103 | 2,917 |
| 4, smoothest half | 121,873 | 14,987 | 527 | 49.98% | 14,999 | 3,034 |
| 4, deeper random | 121,873 | 16,252 | 528 | 54.20% | 13,734 | 3,148 |
| 4, trim roughest | 229,000 | 28,153 | 530 | 93.89% | 1,833 | 5,072 |
| 8, random | 100,930 | 6,322 | 515 | 49.98% | 6,327 | 4,379 |
| 8, smoothest half | 100,930 | 6,364 | 513 | 50.31% | 6,285 | 4,503 |
| 8, deeper random | 100,930 | 6,857 | 518 | 54.21% | 5,792 | 4,614 |
| 8, trim roughest | 189,736 | 11,890 | 523 | 94.00% | 759 | 7,847 |

The smoothest half gave 14,987 against 14,977.14 expected,
**1.00066×**, p=.45654 with paired interval [.99004,1.01156].
The second gave 6,364 against 6,316.25, **1.00756×**, p=.18774
with interval [.98989,1.02546]. The trim diagnostic gave 1.00038×
and 1.00138×. Deeper random selection gave 1.08512× and
1.08561× versus the original bin means. With measured overhead,
its primes per CPU second exceeded random by 1.20% and 2.94% in
this run. Shared preparation charges include constructing both
panels in every arm. The primary preparation / selected tests /
replay / discarded label times were 563 / 1,108 / 1,363 / 2,324 ms
and 473 / 2,088 / 1,942 / 3,801 ms. Discarded labels serve only
to evaluate the arms.

Both primary comparisons failed. Retire the proposed ranking and
keep j=4 in reserve. A separate implementation reconstructed the
odd axes, screened by gcd against the primorial through 2,047
and checked the selected numbers with a base-five Euler condition
and two probable-prime tests. Its two selections and selected
prime sets agreed exactly with the certified results. SHA-256 of
ascending little-endian uint64 D, selection then selected primes
for each power in order

~~~text
d61171e5d59c7ca260d8c2c34de0ca6076528fd60f36c20adb87db0b1b35bb36
bfce737a9f54bb8fedd1578f66acd26c3a5883542f98042edf44ce426cadc0b0
33e4bc367d2c340359f4c3d618ff50bf253db3a42501743aae8700f44437f524
875a87dee34646dcf7163f75ec30fe34fe591a5dc38ecfbac97c867003d75d68
~~~

## The effect of a real ranking on a finite supply

For illustration only, take the conditional mean floor of
1,748,000 for the [first rectangle](gfn_disjoint_grid.md) as an
exact inventory and split it into halves of size h=874,000.
Assume independent prime indicators with probabilities
\(p(1+d),p(1-d)\), conserving the expected count, with
\(p=1.781072417990198\cdot79/333192839\). Use the upper half
first. Match the constant-rate **gross** target
\(1-(1-p)^{1653816}=.5026163729182\) before fees and debits.
For \(n>h\) solve
\[
 (1-p(1+d))^h(1-p(1-d))^{n-h}\le (1-p)^{1653816}.
\]
A 5% improvement in the upper half would save **4,957** jobs
(.2997%, 1.00301×). A 10% improvement would save 10,464
(.6327%, 1.00637×). Both adjacent counts were checked with
direct powers and independently by logarithms. To first order
the saving is \(d(1748000-1653816)/(1-d)\) while both halves
are necessary. The available pool is close to the quota, so
the price of drawing from the less promising half matters.
No measured prime selection gain is carried into the budget.

## One additional bit at full size

The [price test](gfn_core_depth.py) keeps the
[79-bit shared-pair charges](gfn_shift_four.md) and the
[original quota function](gfn_symmetric_budget.py). The
small experiments moved from 11 to 12 bits. The nominal
density law multiplies the per-job hazard by 12/11 there and
only 80/79 here. The calculation below uses the full-size
assumption directly. It assigns no extra credit to the
small-sample results. Continue the sign-aware survival
fractions, sampling coverage, covariances, lift assumptions
and incident laws as in the protocol. The two 80-bit model
mean floors are 1,726,150 and 1,656,630 survivors.

The original high band spans \(2^{55}-2^{48}\) positions.
At fixed overhead the [.25 term](gfn_matched_overhead.md)
costs 1,774.22018147 T4-years. The next band would contain
\(2^{55}\) positions. Scaling that term alone adds **1,788.19**
years. Keeping the entire mean cost per position adds 1,939.84
and 1,961.00 years for shifts one and four respectively. These
are assumed rates. No timing or statistical validation at
80 bits is implied.

| Shift, density | 79 jobs | 80 jobs | 80 retries | Score one below | Score at 80 quota |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1, nominal | 1,653,816 | 1,633,142 | 3,248,047 | .500087498188 | .500087710665 |
| 1, 99% | 1,670,546 | 1,649,663 | 3,280,878 | .500087485785 | .500087696120 |
| 4, nominal | 1,653,856 | 1,633,182 | 3,248,126 | .500087432703 | .500087645026 |
| 4, 99% | 1,670,641 | 1,649,758 | 3,281,067 | .500087549753 | .500087757570 |

The common threshold is .500087571661. In addition to the
registered twelve prices, the [joint width and valuation
transfer](gfn_phase_transfer.md) became available during the
study. Apply it to both depths as a further check. The following
nominal prices use that transfer for the two newer schedules.
All units are T4-years. The break-even column is the most the
extra screening could cost before eliminating the saving from
the **20,674 avoided full tests** and their associated work.

| Schedule | 79 bits | Break-even | 80, residual only | 80, average price |
| --- | ---: | ---: | ---: | ---: |
| Shift one, archived | 99,995.96 | 1,223.72 | 100,560.43 | 100,712.07 |
| Shift one, peaks | 114,491.53 | 1,404.94 | 114,874.78 | 115,026.43 |
| Shift one, adverse | 116,043.53 | 1,424.34 | 116,407.38 | 116,559.02 |
| Shift four, archived | 100,449.12 | 1,228.27 | 101,009.04 | 101,181.85 |
| Shift four, peaks | 114,398.42 | 1,403.25 | 114,783.36 | 114,956.17 |
| Shift four, adverse | 115,812.41 | 1,420.66 | 116,179.94 | 116,352.75 |

All 20 old 79-bit totals reproduced within .01 year. With
fixed overhead alone the 80-bit budget rose .2961% to .5645%
across these comparisons, including the full-width totals and
the 99% density cases. Charging the average rate costs more.

## Bounding every fractional extension

This bound covers the same ascending, width-budgeted selection
and conditional pricing model. For \(b\ge79\) let \(p=p_{79}b/79\),
\(H=333192839\), and use \(\alpha=\alpha_{79}79/b\).
For the eight frozen prefix sizes \(c_i\) and width discounts
\(w_i\), define \(C=\alpha_{79}\sum_{i<8}c_i(w_i-w_{i+1})\).
The [packing formula](gfn_symmetric_budget.md) sets targets
at most \(\alpha c_i\). Its total budgeted width credit G
in steps, and its lower expectation W used in the score, obey
\[
 0\le W\le G\le n w_8+79C/b.
\]
This uses the actual price formula. A lower bound on expected
supply by itself would give no upper bound on survivor counts.

Write \(a=p/[H(1-p)]\). Since fill is at most one and
\(1-e^{-az}\) is concave, the width chord is at most
\(1-e^{-aW}\). Thus delivered success before flat debits is
at most the gross score, itself at most
\[
 1-(1-p)^n e^{-aG}.
\]
Set T equal to the success threshold plus the flat residual
in [recovery](gfn_prefix_recovery.md) and ignore the remaining
nonnegative debits. Put \(J=\sum_{i=1}^{96}T^i/i\), a lower
bound on \(-\log(1-T)\). Since \(-\log(1-p)\le p/(1-p)\),
a necessary quota satisfies
\[
 n\ge
 \frac{(79/b)(J/p_{79}-C/H)-J}{1+w_8/H}.
\]
The numerator decreases with depth over the entire range.

For each of 448 equal bins between 79 and 86, take this
necessary count at the upper endpoint, subtract \(10^{-30}\)
and round down. Use the lower endpoint for the discount term
\(79C/b\) and incremental charge \(1788.190419\ldots
(2^{b-79}-1)\). The power is rounded down at 16 decimal
places and the inequality checked with integer 64th powers.
Beyond 86 bits the extension alone exceeds every original
budget. The numerical price replay uses 60-digit decimals.

The lower count gives a lower invoice. For the archived
schedule the added primary price per slot exceeds the mixed
price times \(w_8\), and the extra plain premium is
nondecreasing. At the other prices one slot exchanges at
most nine blocks. Its full price exceeds both this difference
and the maximum width discount together. The joint discount
factor is constant on the tested affine segment and at most
the mixed-rate ratio. The retry cap is nondecreasing since
adding original jobs can only decrease the Bernstein score at
fixed retries. The slow cap also increases with the count.
After removing the old slow step price and the refunded
terminal copies, the per-retry remainder is positive at
all three prices. The archived slow premium is nonnegative,
and recent schedules charge all retries at the larger time
per step.
The driver retains every fixed charge, including independent
verification, in all bins.

| Upper bound on saving, % | One nominal | One 99% | Four nominal | Four 99% |
| --- | ---: | ---: | ---: | ---: |
| Archived | .02282 | .02307 | .02339 | .02716 |
| Peak, full width | .03870 | .04121 | .03901 | .04496 |
| Adverse, full width | .04188 | .04464 | .04183 | .04801 |
| Peak, joint credit | .03843 | .04092 | .03875 | .04467 |
| Adverse, joint credit | .04158 | .04433 | .04154 | .04771 |

The largest ceiling was 56.22826 years (.04800951%) in
the interval [79.21875,79.234375] on shift four at 99%
density under the full-width adverse tariff. A separate
reconstruction inverted the retry bound by a quadratic,
rechecked the two incident laws, and reproduced that result
and both 80-bit adjacent scores. Retaining logarithms and
rounding the count up tightened that case to 56.09063 years.
These are upper bounds. The study found no basis for
extending the common screen at its existing rates. A change
in the per-position price or prime-rate relation would
require a fresh comparison.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_core_rank.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_core_depth.py
~~~

One low-priority M4 thread took 14.62 CPU / 15.00 wall
seconds for the holdouts, peak RSS 249,282,560 bytes.
The price runs, including an initial zero reference used
in a comparison ratio and corrected to the matched budget,
took 3.48 CPU seconds together. The final run took 1.41
CPU / 1.66 wall seconds. Independent checks used 6.31 CPU
seconds for the reduced powers and .77 user seconds for
the price sensitivity. No GPU or cloud work.
