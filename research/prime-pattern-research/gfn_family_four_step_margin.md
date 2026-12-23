# How fast must the fourth-power arithmetic run?

## Protocol before repricing · December 23, 2026

Use the [34-copy shared screen](gfn_family_four_mark.md) on
\(C=4(xy)^4\), the [40-bit inventory and two sign samples](gfn_family_four_even_census.md),
and the [recounted verification and recovery charges](gfn_family_four_even_margin.md).
The 1.96785% arithmetic surcharge in that model was the ratio
of encoded instruction spacing in a [linked build](gfn_fourth_link.md).
Determine the actual time ratios that would suffice for the same
modeled delivery probability. This uses only the three public
files with pinned hashes and runs on one low-priority M4 thread.

* Hold the reference at 93,490.705158 T4-years and delivery at
  0.500089126765061. Target both the reference and 99% of it.
  Apply the observed worst shared/standard CPU screen ratios
  rounded up, 1.1005743 across panels and 1.1880153 across widths.
  Scale both late time and setup, keeping the two 25% reserves.
  Test nominal prime yield and a 1% loss on this family alone.
* Multiply every charged primary arithmetic rate and the raw retry
  rate by the same factor in [0.99, 1.03]. Preserve the retry count
  and 1.05 premium, 13 recovery checks, checkpoint fees, exit
  allowance, proof, audit, independent replay, sorting and
  supply/packing charges. Recompute every sixteenth-bit cutoff
  from 82 to 85 inclusive. Confirm the previous costs at the exact
  spacing ratio. Price 1.009 as the main sensitivity. Include the
  unit-visit ratio as a second static comparison.
* Class prices are affine. Check the order of all 337 prices at
  both endpoints. If it changes, split at every order change,
  recompute prefix budgets and bound the sampling charge jointly.
  Restrict to a fixed order with conservative price caps if a union
  over all orders would exceed the existing sampling debit.
  Check the packing debit throughout the range. Preserve integer
  quotas, screening windows, grants and whole-second rounding.
* Solve for the largest common multiplier each budget permits,
  including the effect of jumps in whole-second charges. Reprice
  just below and just above each crossing with the independent
  Decimal accounting. Report the controlling depth and approximate
  per-step and per-window targets. Check the yield margin at 1.009
  by inverting the funded quota. Treat these as conditional
  projections. Device measurements and the actual terminal prime
  rate are open.

## Conditional result

At 0.90% slower arithmetic and nominal yield, the width comparison
costs **92,497.833398 conditional T4-years**. It saves 992.871760
years, or 1.062001% (1.010734×). The panel comparison saves
1,111.312033 years, or 1.188687% (1.012030×). The common 1%
target costs 92,555.79810642 years. The remaining width margin
is 57.964708 years. Losing just over **0.063738%** in relative
prime yield consumes it.

The two screen prices transfer CPU ratios from synthetic windows
to the incumbent T4 rate. The 34-copy graph still needs an
integrated device check. The 40-bit census verifies shallow stock.
The assumed deeper survival law and terminal prime probability
remain unverified. Keep the 93,490.705158 reference for modeled
delivery of 0.500089126765061.

| Screen | Relative yield | Bits | Primary jobs | Retry grants | Spacing proxy | 0.90% slower | Visit proxy |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Panel | 1 | 84.5 | 1,548,385 | 3,084,612 | 93,304.936200 | 92,379.393125 | 91,701.360521 |
| Width | 1 | 84.375 | 1,550,678 | 3,089,169 | 93,424.748680 | 92,497.833398 | 91,818.795545 |
| Panel | .99 | 84.5 | 1,564,025 | 3,115,694 | 94,230.596465 | 93,295.693683 | 92,610.804362 |
| Width | .99 | 84.375 | 1,566,342 | 3,120,298 | 94,351.833788 | 93,415.544412 | 92,729.639302 |

The last three columns give T4-years. The linked spacing and
unit-visit ratios imply surcharges of 1.967854130880% and
0.117713429702% respectively. These count static instructions
on earlier fourth-power controls. The panel choice uses
388,736,063,997 windows. The width choice uses 356,472,542,425.
All three price scenarios and both cost crossings pick the
indicated depth in each row.

## Timing requirements

Each threshold below is the maximum common percentage change
in charged arithmetic time. A negative entry requires a speedup.
The last three columns translate the 1% threshold to approximate
ms per arithmetic step for eligible mixed steps, eligible plain
steps and raw mixed steps (including the base rate for retries).
Raw plain steps use the same factor on 5.423939039535 ms.
The 1.05 retry premium is charged separately.

| Screen | Relative yield | Match reference | Save 1% | Mixed ms | Plain ms | Raw mixed ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Panel | 1 | +2.182186833712% | +1.103528925660% | 5.327251 | 5.409513 | 5.511541 |
| Width | 1 | +2.043839389744% | +0.966778328193% | 5.320046 | 5.402196 | 5.504086 |
| Panel | .99 | +1.122743811719% | +0.054884803878% | 5.271997 | 5.353405 | 5.454376 |
| Width | .99 | +0.985722122892% | −0.080555443239% | 5.264861 | 5.346159 | 5.446992 |

The common 0.90% trial corresponds to 5.316527, 5.398623 and
5.500446 ms respectively. The panel and width transfers assume
77.451903 or 83.605483 ms per late window of \(2^{22}\) positions
before the two reserves and 389.514841 or 420.461927 ms of
setup per 64 windows or partial batch. The shared screen covers
four times the physical divisor range per position. That factor
already enters the number of windows. A sustained trial needs
to include each phase, recovery, setup and the full screen.

At 0.90% slower arithmetic the [yield inversion](gfn_family_four_even_margin.md#funding-and-inversion)
gives the following limits, keeping the incumbent yield fixed.
The two cost calculations agree on all 196 adjacent affordable
and unaffordable quotas. A separate Decimal inversion checks the
winning yield in each case.

| Screen | Jobs at reference | Yield loss allowed | Jobs at 1% saving | Yield loss allowed |
| --- | ---: | ---: | ---: | ---: |
| Panel | 1,567,353 | 1.210241836009% | 1,551,396 | 0.194141686034% |
| Width | 1,567,624 | 1.080989834889% | 1,551,667 | 0.063738036189% |

## Why the crossing is exact in this model

Write \(r\) for the common arithmetic time multiplier. Each
class fee is the arithmetic coefficient times \(r\), less
the fixed checkpoint credit. In the original order the smallest
adjacent fee differences at 0.99 and 1.03 are 1,651.958054 and
4,987.111528 ms. Every adjacent difference is affine and positive
throughout. Thus a single order of the 337 classes covers the
whole range, including the 14 classes that straddle a possible
span transition.

All prices use the same [prefix exposure bound](gfn_family_four_even_census.md#conditional-supply-and-price-ordering)
and the same 1,844,326 final conditional mean floor. The packing
term is a ratio of affine functions with a positive denominator.
It lies between its endpoint values of 3.405829 and 3.408319 jobs
to the shown precision. Adding the 5.131148 global charge and
one rounding job gives the same ten-job debit throughout. The
previous joint sampling bound \(22e^{-27}<10^{-10}\) suffices.

For fixed depth, screen ratio and yield, the verified quota
fixes the retry count. Let \(A>0\) be the primary arithmetic
price, \(C\) the signed checkpoint adjustment and \(R>0\) the
retry arithmetic price including its premium, all in ms. Group
the remaining charges, including the shared screen, into \(B\).
The total in ms is

\[
 T(r)=B+Rr+1000\left\lceil (Ar+C)/1000\right\rceil .
\]

For target \(L\), dropping the ceiling gives an upper bound
\(u=(L-B-C)/(A+R)\). Put \(k=\lfloor(Au+C)/1000\rfloor\).
The point \((1000k-C)/A\) is affordable. Beyond it and up
to \(u\), the primary bill is exactly \(1000(k+1)\). Thus
the largest affordable multiplier is

\[
 \max\left\{\frac{1000k-C}{A},
              \frac{L-B-1000(k+1)}{R}\right\}.
\]

Take the largest crossing over the 49 depths. The
[rational calculation](gfn_family_four_step_margin.py) verifies
that at each winning point either the bill equals the target
or the next whole-second jump exhausts the slack. All eight
winners land on jumps with 251.72 to 968.75 ms of slack. The
[independent Decimal accounting](gfn_family_four_even_margin_check.py)
rebuilds the class counts, checkpoints, prefix floors, quotas
and fees. It agrees on all 49 prices at each displayed scenario
and on both sides of every crossing at \(r\pm10^{-15}\).

## Reproduction

Use the three [archived files](gfn_family_four_even_census.md#replay)
in the order shown. The run checks their SHA-256 digests.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_family_four_step_margin.py live.bin ranks.bin check-ranks.bin
~~~

The single low-priority M4 run used 9.08 user and 0.09 system
seconds, 9.33 elapsed seconds and 225,640,448 peak resident bytes.
It used only the existing public inventory and samples.
