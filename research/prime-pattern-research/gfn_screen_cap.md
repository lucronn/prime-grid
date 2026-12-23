# What a cap on the final GFN screen buys

## Protocol · December 21, 2026

Test reserving the costly final screening bands
only for a capped prefix of intermediate survivors,
without changing the existing arithmetic or giving
the prefix any ranking credit. Keep the 32-bit
list and [incremental prices](gfn_stream.md#screen-width-and-matched-costs)
identical for each comparison. Require at least
.4% lower modeled time at .500087571661 on the
primary 67-bit plan to keep an extra supply
assumption. Show the savings with no added supply
model separately.

* Use the original 4,025,755 measured 32-bit
  survivors, then the same plus the first 320,000
  [base-five survivors](gfn_universal_witness.md)
  in increasing D. Within each original joint list
  use the predeclared D order for all stages.
  Reserve 60 seconds total for a fresh 32-bit
  build and direct checks after the measured
  17.01 s M4 invocation. Allow a full hour instead
  as a stress. Charge all C shallow survivors
  through the intermediate depth, and all K
  reserved positions beyond, including any idle
  ones. Keep 41 original wide paths, the additional
  pooled budget of 82 generic powers and one
  extra second per GFN primary on the extension,
  all earlier overhead, proof, CPU drain, winning
  reserves and both execution debits.
* At final depth 67 with fourfold widening, and
  65 with sixteenfold widening, first optimize
  each untruncated plan using the [earlier chord
  method](gfn_depth_mix.md). Hold its GFN quota
  fixed for all caps. Reprice at the same depth
  with an intermediate stop from 61 through one
  below the final depth. Use the deterministic
  ceiling C minus 1,566 old sample rejections, and
  the guarded ceiling 3,370,000 plus any additions.
  Validate the latter by the actual intermediate
  count before taking the saving. If the guard
  fails, use the uncapped schedule. Quantify the
  archived 40-bit sample's one-sided confidence
  separately from the modeled hit probability.
* For a schedule with a fixed cap even on overflow,
  assume an upper mean u equal to 1.05 times
  C times 32 divided by the intermediate depth,
  variance at most 100 times the mean there,
  and the previous lower mean and variance at
  the final depth. Allow arbitrary dependence.
  Charge the sum of positive-part bounds on final
  shortage and intermediate excess through one
  chord. Resize the Mersenne prefix to restore
  the floor, giving no credit for filtered-out
  jobs. Search K from ceiling(u) to C on multiples
  of 10,000 plus both endpoints. Report as grid
  comparisons. Repeat with upper factor 1.10,
  and with 1.10 plus lower final factor .80,
  dispersion 200 at both stages and 1% cuts
  in both success rates.
* Test the inequality on small joint laws,
  including opposite movements of both counts
  and the worst deterministic prefix order.
  Reconstruct both adjacent Mersenne scores from
  powers at high precision, validate the independent
  agent's fixed example and decompose the saving
  from the changed 32-bit price. No new screening,
  accelerator work or cloud use.

### Calibrated follow-up registered after the first price grid

The [new T4 receipt](gfn_screen.md) arrived during
the old-price run. Replay its verified separate-launch
rate, the same 25% allowance and its doubled-price
stress on both cohorts. Scan every final depth from
62 through 72, comparing also the uncapped 61 case.
At each depth hold the original GFN quota from the
uncapped optimizer and rerun the same intermediate
cap grid. Compute the independently checked
neighboring scores and full charges on each winning
depth. Compare each winner to the best uncapped
depth, the actual-count guard and the same old
all-raw measurement-based price where applicable.
Use the same .4% hurdle. The small T4 samples
calibrate the projection. A complete campaign has
yet to run.

## Capping a nested list

The best extended grid point costs **139,617.70
projected T4-years** at .500087584681. It saves
1,544.19 years against the matched uncapped
extended list. The extra assumption is an upper
bound on intermediate supply in addition to the
lower bound on final supply. The actual intermediate
counts and sustained run rates are unmeasured.

Let T and S be the uncapped intermediate and final
counts on a fixed list of C inputs already screened
through 32 bits. Keep the first \(\min(T,K)\)
intermediate survivors, then test up to n of the
final survivors Y among them. Deterministically
\[
 S-Y\le(T-K)_+,\qquad
 (n-Y)_+\le(n-S)_++(T-K)_+ .
\]
Even placing all final survivors last respects this
inequality. The skipped inputs remain unresolved.
Only an actual failed screen can eliminate a prime
candidate with certainty.

Let \(m\le E S,\ E T\le u\), with variances bounded
by V times their respective means. For a random
variable of mean \(-d\) and variance at most v,
Cauchy–Schwarz bounds its expected positive part
by \(a(d,v)=(\sqrt{d^2+v}-d)/2\). Scale S down
by \(m/E S\), shift T up by \(u-E T\) and apply
the bound to each loss. Thus
\[
 E(n-Y)_+\le A=a(m-n,Vm)+a(K-u,Vu).
\]
For K equal to C the second term is exactly zero.
No independence between stages is required.
The [driver](gfn_screen_cap.py) checked 5,856
small joint laws including opposing counts. Both
independent reviewers recovered the pathwise
bound. A lower supply estimate alone cannot
control the overflow term.

Use the [existing conditional model](gfn_depth_mix.md#inputs-and-probability-model)
on the new prefix, including after seeing both
counts, the retained list and earlier misses.
The conditional Mersenne credit must also hold
after misses on this specific list. With final
hazard h, prefix share \(H_k/H_*\) and full
Mersenne miss probability r, the net floor is
\[
 1-\left[e^{-hn}+(1-e^{-hn})A/n\right]r^{H_k/H_*}
   -2(.0020021).
\]
This is the chord bound on the missed slots.
It charges each stage's shortage once. A small
intermediate count already limits S and creates
no third penalty. This calculation needs neither
an overflow event debit nor a change in the
execution reserves.

### Two alternatives without the upper moment prior

The [archived sample](gfn_bases.md#candidate-range-and-measured-supply)
already excluded 1,566 distinct 32-bit survivors
by depth 40. Hence reserving \(C-1566\) final
screens after depth 61 never clips. A second
implementation can measure T on the paid first
stage, then reserve 3,370,000 positions plus all
added inputs if the count fits. Otherwise pay
for the uncapped plan. The tested list is identical
in both branches.

The earlier uniform sample retained 6,626 of 8,192.
For a 40-bit population of at least 3,370,001,
the one-sided without-replacement Chernoff bound
at this observation is
\(\exp[-8192D_{\rm KL}(6626/8192\Vert3370001/4025755)]
\le1.043\cdot10^{-10}\) with natural logarithms.
Every 61-bit survivor passed depth 40. This is
a sampling confidence calculation on the original
cohort, separate from the prime prior. The count
guard determines the actual charge. Its savings
apply only on passage. The hit score applies to
the whole policy, which reverts to full screening
on a failed guard.

## Measured-rate projections

The sealed [separate-launch T4 windows](gfn_screen.md)
give 0.18910652958 ns per position per base at
the slowest window. With the 25% allowance the
price through depth b is
\(P_b=60+64.9765088(2^{b-61}-1)\) seconds.
For intermediate depth j the bill is
\(60+C P_j+K(P_b-P_j)\) seconds. The first 60 s
covers the full shallow scan on the M4. An hour
there adds .0001122 years. The trial timed short
windows on two bases. A complete screen and the
base-five primary rate have yet to be measured.

Compared with the [all-raw projection](gfn_screen.md#impact-on-the-mixed-search)
of 141,860.41 years, using the measured 32-bit
inventory first gives **141,546.92** on the
original list at 69 bits. This change saves
313.50 years independently of any cap. The guard
can save another 344.30 years if it fits.
At each final depth hold the GFN quota at the
uncapped optimizer's value and restore the score
by adding Mersenne jobs as needed. The cap changes
the best depth from 69 to 70 at the measured
increment, or 68 to 69 at double that increment.

| Cohort and price | Uncapped | Guard if covered | Capped | Years saved vs uncapped | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 141,546.92 | 141,202.62 | 140,114.58 | 1,432.33 (1.0119%) | 1.01022× |
| Extended | 141,161.89 | 140,817.59 | **139,617.70** | 1,544.19 (1.0939%) | 1.01106× |
| Original, doubled | 143,307.31 | 142,964.36 | 141,859.88 | 1,447.43 (1.0100%) | 1.01020× |
| Extended, doubled | 143,048.39 | 142,705.44 | 141,492.67 | 1,555.72 (1.0875%) | 1.01100× |

All four use \(u=1.05C32/j,\ m=.90C32/b,\ V=100\).
The extension contains 320,000 additional shallow
survivors among 1,610,594 measured in the five
class. Its full plan pays for the [pooled confirmation
budget](gfn_witness_choice.md#capping-the-fallback-cost)
and one second per primary. Both cohorts include
the main power, 10% GFN allowance, fixed overhead,
native Mersenne proof and final CPU drain, the
100-year winning reserve and independent confirmation.

| Nominal inputs | Original | Extended |
| --- | ---: | ---: |
| Intermediate and final depths | 65, 70 | 65, 70 |
| Intermediate cap | 2,150,000 | 2,320,000 |
| GFN quota | 1,632,901 | 1,754,382 |
| Mersenne quota | 237,256 | 117,398 |
| Mersenne primary squares | 80,313,014,112,208 | 39,391,823,465,398 |
| Final shortage bound | 1,652.22 | 1,281.96 |
| Intermediate overflow bound | 745.98 | 755.51 |
| Screening years | 2,327.69 | 2,511.79 |
| Score with one fewer Mersenne job | .500087507960 | .500087394154 |
| Selected score | .500087694922 | .500087584681 |

At fixed depth 70 the screen policy saves 1,833.72
and 1,986.94 years respectively after resizing the
Mersenne prefix. The main table gives the smaller
saving against the better uncapped depth. Both
comparisons clear .4%. On the extended plan
127,806.94 years still go to GFN primaries.
Even eliminating screening entirely would remove
only 1.80% of this projected campaign.

With the upper factor 1.10 the original and extended
prices rise to 140,219.29 and 139,730.59. The combined
stress at that upper factor gives 143,712.76 and
142,724.94 after resizing, or 145,265.72 and
144,397.89 with doubled incremental price as well.
These are discrete comparisons, with no claim of
a global optimum. A separate 48-digit reconstruction
recovered both nominal caps and prices, the adjacent
prefixes and every reported nominal shortage term.
The source independently recomputes the charges
and scores with 55-digit decimal powers.

### Before the new receipt

Under the prior fourfold price at 67 bits, the
same grid chose 62 as the stop. The two caps were
2,290,000 and 2,470,000. The original went from
144,948.69 to 144,182.98 and the extension from
144,798.11 to 143,966.76. Against the earlier
144,835.20 extended price, charging the measured
shallow pass once saved 12.30 years and incremental
widening saved 24.79 before the cap. At sixteenfold
and 65 bits the stop was 61. The prices dropped
from 148,641.24 to 147,917.57 and from 148,687.14
to 147,901.53. The agent's independent fixed
example with 1,697,324 jobs and cap 2,440,000
reproduced .500087696126 and 144,242.13 years
when every raw base pays the narrow price.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_screen_cap.py
~~~

The old and calibrated grids used 10.12 CPU and
10.27 wall seconds combined on one low-priority
M4 thread per run, peak RSS 298,614,784 bytes.
The two independent archive checks used 9.04
more CPU seconds. No new GPU or cloud work for
these calculations. Next investigate a selector
on the same survivor population. Its yield must
be measured separately from reductions in
screening charges.
