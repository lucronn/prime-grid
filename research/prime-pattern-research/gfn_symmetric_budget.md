# Pricing the symmetric GFN family at 50% discovery odds

## Protocol · December 21, 2026

Use the [40-bit census](gfn_symmetric_grid.md) ascending
by D, without selecting on deeper strikes. The operation
reduction alone does not give the total savings. Compare
to the [joint-cut budget including windowed replay](gfn_window_replay.md)
at nominal and 99% prime density. Require an improvement
in both cases at the same charged success floor .500087571661.
Report sensitivity to timing errors and to charging extra
traffic for the two lists of 3,782 keys.

* At prefix sizes 500,000 through 3,500,000 by 500,000,
  then 3,800,000, test a common sign-aware survival
  floor .46 through 79 bits, given actual 40-bit survival.
  Rebuild the [fixed progression sample](gfn_survival_product.md)
  using its original digest, 131,072 proposals, and KL
  upper endpoint .038046. In each prefix draw 32 fresh
  uniform ranks per retained progression prime, in prefix
  order then position order by NumPy default_rng seed
  20261222001. With X the fraction compatible, test
  mean .522 via a log lower sum of \(x-x^2\) with
  \(x=.522-X\). Require all eight sums at least 26
  and \(5\cdot10^{-11}+8e^{-26}<10^{-10}\).
  Bound the variance coefficient by two using the
  primitive-row minor bound, starting at k=65,536.
  Reject this pricing model on failure of any gate.
* Use shortest survivors first. Charge each prefix
  slice at its largest input. Guarantee a hard initial
  budget against the prescribed prefix targets and a
  length-adjusted gross score after charging all expected
  shortages, including trimming. Retain 41 recovery pairs,
  both execution debits, the 100-year audit provision,
  direct proof and independent replay, the same incident
  and restart model, k-dependent mask and Euler upper,
  all lookup, sampling and fixed-witness charges. Use
  the changed step and check counts and new terminal
  and independent tariffs. Preserve the 41 additional
  wide paths with an allowance for the changed sides.
  Use the old conservative caps for slow intervals.
  Check adjacent quotas, all-fill and shortage controls.
* Assume high-band seed operations transfer at the
  previous unit price. Scale nonscalable work and all
  earlier bands by at least 7,564/6,626 to charge for
  both lists. Bound tag confirmations with the previous
  **ordered** pair count increased to \(3782^2\), including
  both orientations and diagonals. Test the price at
  \(3782^2/10826200\) for nonscalable work as well.
  Report the quoted rate needed to retain savings.
  Treat tariff transfers as conditional projections.
  No new accelerator work or target labels.

### Replication and adverse timing protocol

The first sign test passed. The grid design used small-axis
arithmetic, aggregate costs and the 40-bit census. Reusing
the previously published harmonic sample requires independence
of the fixed prefixes from the identities of the sampled
prime positions. Repeat with fresh positions to avoid that
dependence. Use 262,144 proposals with Python Random seed
20261222002 and PCG64 rank seed 20261222003, 16 ranks per
prime per prefix. Use the same .522 threshold, information
lower bound 26 and .46 survival gate. Compute the signs by
the symbol in the opposite direction. Use this replication
alone for the new budget if all tests pass. Report a failed
gate as a failed replication. Include its full sampling debit.

The [slower matched trials](gfn_dither_columns_trial.md)
reverse the ordering of the two phase prices. Recalculate
the comparison at the measured peaks with all jobs charged
to the top of each respective strip, no width discount,
and the higher refresh charge, preserving the actual list
policy for success. Also report a fixed-list sensitivity
retaining the physical width savings guaranteed by our
initial budget. Compare to the matched old maximum-width
quote, labeling the asymmetry of that second sensitivity.

## Conditional supply

In the [model with prescribed signs](gfn_sign_prefix.md)
condition on the entire observed 40-bit census. For each
fresh prime position \(q=1+2^{24}k\), retain the quadratic
characters of all prime seeds. Model the remaining lifts
independently across odd primes and across positions. The
translation from the power of two is fixed. The primitive
exponent vectors give strike probability \(1/k\) when
\((D/q)=(-1)^k\) and zero otherwise.

Sample a dyadic band uniformly from 16 through 54, then k
uniformly in the band, thinning with probability \(2^b/k\)
in band b. Prime positions remain with probability \(1/(39k)\)
per proposal. Conditional on their count the retained
positions are iid with mass proportional to \(1/k\).
Write H for the total reciprocal mass. The [driver](gfn_symmetric_budget.py)
inverts the binomial KL upper bound on a grid of one
millionth to obtain \(H\le39u\) with risk \(5\cdot10^{-11}\).

In one fixed prefix let X be the sampled matched fraction
at each prime position. Under a mean of at least .522
the nonnegative factors \(1+x\), \(x=.522-X\), have
expectation at most one. As \(x\ge-.478\), the log of
the product is at least the sum of \(x-x^2\). At 26,
Markov and a union bound over eight prefixes give total
risk at most \(9.088\cdot10^{-11}\), including the KL
event. No independence between prefixes is required.
Jensen and the log remainder summed over all k now give
\[
 \frac{E S_c}{c}\ge\exp(-.522\cdot39u-1/(2\cdot65535)).
\]
The first test had 4,517 positions and \(u=.038046\),
giving .46091202. The independent replication used
8,925 positions and \(u=.036543\), giving **.47523302**.
It is the basis of the invoice, retaining the originally
specified .46 floor. Both sets of ranks are zero-based.

| Prefix | Last D | Initial log lower | Fresh log lower | Fresh sum of matches | Fresh sum of squares |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 500,000 | 424664798227 | 57.341 | 72.113 | 71,045 | 601,649 |
| 1,000,000 | 427977822833 | 64.895 | 60.157 | 71,230 | 604,840 |
| 1,500,000 | 430529172073 | 62.741 | 42.677 | 71,618 | 609,588 |
| 2,000,000 | 432694246649 | 55.642 | 38.813 | 71,595 | 610,561 |
| 2,500,000 | 434618319815 | 60.721 | 60.777 | 71,254 | 604,698 |
| 3,000,000 | 436599777217 | 55.444 | 72.952 | 71,008 | 601,408 |
| 3,500,000 | 438858579029 | 63.507 | 46.906 | 71,501 | 608,423 |
| 3,800,000 | 440417663969 | 50.520 | 68.822 | 71,148 | 602,564 |

SHA-256 in order, first rank array, fresh k array, fresh
rank array. Ranks are little-endian uint32 in prefix,
position, draw order. The k values are little-endian uint64.

~~~text
dccccfad382e24eadbcb1ec1726436575f7d8cb3735ba8c80f357e29fd9db828
46df55a12f710e1857fbb178fd8c0218fa9a17a93aa55ac8141a6b9009597f85
088cc4979d0bcf4808b16561bd24fe14b19761b424b2a296050a78e5cf92ae51
~~~

### Correlations among smooth products

Every exponent sum is at most 16 since \(5^{17}\) exceeds
the strip. Thus the [two-row minor gcd](gfn_survival_product.md)
g is at most 256. It is nonzero because vectors are distinct
and primitive. For fixed signs the relative covariance upper
weight of two survivors is bounded by
\[
 \exp\!\left(\sum_{k\ge65536}(g-1)/(k-1)^2\right)-1
 \le (g-1)/(65534-g+1).
\]
For \(2\le g\le16\) the congruence classes of the second
row are unit multiples of the first modulo g. Each class
has a g-th-power-free part at least five. Using the old
strip diameter argument, now with no two-adic shifts, the
neighbor count is at most
\[
 \varphi(g)\left\lfloor
 \frac{\lfloor(H_0/5)^{1/g}\rfloor-\lfloor(L_0/5)^{1/g}\rfloor+5}{3}
 \right\rfloor-1 ,
\]
where \(L_0,H_0\) are the new endpoints for D. For larger g
the supports coincide since an exclusive coordinate would
be divisible by g. On a given support the exponent of the
smallest prime is fixed if all other exponents are given,
since \(H_0/L_0<2\). Replace the smallest prime by five
and the others in order by seven, eleven and so on to
upper-bound the number of remaining positive exponent tuples.
At support sizes 2 through 9 the counts are 12, 57, 142,
207, 182, 99, 31, 4. The two parts of the row sum are
at most .075338 and .808607. Thus for each prefix the
weighted row inequality gives variance no greater than the
mean. The invoice uses twice the mean as prespecified.

## Packing and success

Only use the first 3,800,000 survivors of the shallow census.
The expected supply after the modeled screen is at least
1,748,000. Let \(w_i\) be the guaranteed bit saving in slice
i against the maximum length. Subtract the [directed log](gfn_valuation_order.py)
of its last D from 324,804,230. In order the values are
772,993, 678,944, 607,012, 546,305, 492,609, 437,559, 375,108
and 332,190. The primary cost per slice is at most
\(P-w_i r_m\) with \(P=1847545.34445937\) seconds and
\(r_m=.005390360982187437\) seconds per mixed step.
All use the [shift-one proof and terminal charges](gfn_symmetric_carry.md).

For quota n and prefix c let \(t_c=\min(n,\lfloor.46c\rfloor)\),
\(\mu_c=.46c\). Write \(J(t,c)\) for the upper bound on the
expected shortfall from t, namely
\[
 \min\{t,(\sqrt{(\mu_c-t)^2+2\mu_c}-(\mu_c-t))/2\}.
\]
This follows from Cauchy–Schwarz as in the [original hard budget](gfn_valuation_order.md).
With \(\delta_i=w_i-w_{i+1}\) for the first seven boundaries,
the hard initial budget is
\[
 nP-r_m G,\qquad G=nw_8+\sum_{i=1}^7\delta_i t_{c_i}.
\]
After screening take the shortest surviving inputs up to
quota and budget. A deficit at an early boundary costs at
most \(r_m\delta_i\) per missing input. Removing one job
saves at least \(P-r_m w_1\) at the charged slice prices.
The expected number of missing jobs is bounded by
\[
 U=1+J(n,c_8)+\frac{r_m\sum_i\delta_i J(t_{c_i},c_i)}
                            {P-r_m w_1}.
\]
The expected selected width saving is at least
\(W=G-\sum_i\delta_i J(t_{c_i},c_i)-Uw_1\). This follows
by counting selected jobs in each prefix, charging missing
jobs at the largest possible slice saving. Exhaustion of
256 small lists included 32 trims with no violation.

Use the [inverse-height model](gfn_height_gain.md) with
\(H_*=333192839,\ s=1000032,\ p=1.781072417990198\cdot79r/H_*\)
at density r. Put \(m=(1-p)^n\). The fill chord and
the width chord give gross success at least
\[
 (1-m)(1-U/n)+m(1-\exp[-pns/(H_*(1-p))])\,W/(ns).
\]
Specifically, the independent surrogate's failure product
is at most \((1-p)^T\exp[-pW_{\rm actual}/(H_*(1-p))]\)
at T selected jobs. Lower-bound the two contributions
separately on \(0\le T\le n,\ 0\le W_{\rm actual}\le ns\).
For the subsequent dependent gates the [one-position
replacement](gfn_prime_dependence.md) now costs at most
\(256/(2^{55}-1)\). It requires the same fresh lifts,
terminal thinning and per-input marginal calibration at
this different family. There is no empirical validation
of the conditional prime rate on these smooth bases.

## Recovery and screen costs

Use the [paired first-prime checkpoints](gfn_prefix_recovery.md)
and identical conditional incident laws. The old cap function
charges at least 65 slow intervals per job in its underlying
trial count, dominating this grid's maximum of nine.
Use its full caps and excess-risk bounds. The terminal cap
is 12,000 and the reserved clean retries for the 41 recovery
pairs are included. Of the two .0020021 debits, replace
the two .0005 incident portions by the checkpoint calculation.
Retain lookup and Euler-sampling allowances of \(10^{-8}\)
each, \(10^{-10}\) apiece for sign sampling and fixed-three
inconclusives, and \(10^{-19}\) for the lift allowance.
Every job pays 318 boundaries and every retry pays one
with 5% premium. The fixed price in seconds is
\[
 7200+100\cdot31557600+41(3045904+3\cdot32.161051)
       +164\cdot2911279.9076649065.
\]
This covers generation and ordering, audit, extra wide
paths and the independent windowed powers including winners,
disputes and recovery. The arithmetic and fault tariffs
must cover the changed low radix, terminal copies and
new comparison halo.

The [mask and collision bounds](gfn_doubled_screen.md)
apply at the same positions. All products have \(B<2^{40}\).
For M ordered pairs both the mean collision bound and the
standard-deviation allowance are proportional to M, the
latter from a variance bounded by M times the mean.
Multiply the earlier 87.646-call allowance by
\(3782^2/10826200\), including the diagonal. Both inverse
batches and the decision to inspect a tag must be covered
by the fixed set of mathematical powers at all masked
positions. Use \(126+f(31977+6\cdot110-18)\) before direct
confirmations, \(f\le.32734517\), and the old deterministic
mask-density ratio. For the raw early bands and the .25
fixed term above 72 bits use 7,564/6,626 times the prior
unit price, separately scaling the .8 modular-operation
term by actual calls over 164,871. This estimates 2,472.38
T4-years. Scaling the early and fixed terms by the ordered
pair ratio instead gives 2,801.63. In particular the new
full-join operation reduction alone does not imply a
cheaper campaign screen than the earlier 2,424.07 years.

## Results under the archived tariffs

| Charge or score | Nominal | 99% density |
| --- | ---: | ---: |
| Jobs | 1,653,392 | 1,670,108 |
| Total / slow retry caps | 3,288,288 / 1,056,299 | 3,321,506 / 1,065,586 |
| Expected missing upper | 11.02848 | 13.01031 |
| Expected bit saving lower | 913,557,170,687 | 919,108,526,786 |
| Gross | .503099352420 | .503099627182 |
| Score one job below | .500087367083 | .500087384582 |
| Score at quota | .500087577083 | .500087592464 |
| Initial T4-years | 96,642.038200 | 97,619.730924 |
| Retries | 1,202.358278 | 1,214.496887 |
| Fixed | 119.087102 | 119.087102 |
| Screen | 2,472.379762 | 2,472.379762 |
| **Total T4-years** | **100,435.863342** | **101,425.694674** |
| Earlier joint plan | 101,044.622457 | 102,046.501290 |
| Saving | 608.759115 | 620.806616 |
| Percent saved | .602466% | .608357% |
| Speedup | 1.006061× | 1.006121× |
| With ordered pair traffic | 100,765.109439 | 101,754.940771 |
| With 100 ms extra per export | 101,582.953897 | 102,584.382397 |

Both gates pass at the archived rates. Raising just the
initial bill by .630% nominally or .636% at 99% density
would erase the saving. Increasing just the new screening
cost by 24.62% or 25.11% has the same effect.

### A reversal at slower observed rates

At the [recent high-D phase peaks](gfn_dither_columns_trial.md)
use 6.2248931 and 6.1468673 ms for mixed and plain,
23.203218 and 4.154600 ms for draws and exports. Replace
old mixed/slow retry step fees by the higher new step price
on every retry. Preserve other charges. Under these rates,
moving a plain step into the mixed phase **increases** the
bill. Pricing every initial job at full strip length for
both families gives the following T4-years.

| Family | Nominal | 99% density |
| --- | ---: | ---: |
| Earlier joint | 114,829.67 | 115,966.32 |
| Symmetric | 115,103.61 | 116,241.11 |

Giving only the symmetric plan credit for its guaranteed
discount lowers its estimates to 114,924.12 / 116,060.53,
still above the earlier full-width quotes. A subsequent
[disjoint-list check](gfn_disjoint_grid.md) corrected the
earlier repricing of 114,923.35 / 116,059.76. A missing job
saves a whole job at the revised price P', while a shorter
job saves mixed steps at the revised price r'. For a list
of t jobs with total width saving S, the original cap implies
\((n-t)P+r_m S\ge r_m G\). Thus the new discount is at least
\(r_m G\min(P'/P,r'/r_m)\). Using only the second ratio
failed in 252 of 924 small transfer cases. The corrected
bound passed all cases. The effect reverses across observed
timing regimes. Carry and memory costs on the new family
and sustained phase throughput all remain unmeasured.

An independent pure-decimal reconstruction using the
published endpoints, a quadratic inversion of the retry
bound and a separate valuation sum matched both primary
quotas, all four caps, both adjacent score pairs, the two
screen prices and the archived totals through nine decimals.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_symmetric_budget.py
~~~

The first and replication runs together used 6.51 CPU /
6.75 wall seconds, peak RSS 357,629,952 bytes, including
two complete low-band censuses. The independent price
calculation used .14 CPU / .16 wall seconds, peak RSS
17,498,112 bytes. These were low-priority M4 checks.
No accelerator work, long certificate or prime claim.
Next reduce the number of axes needed at both phase
orders and check the tariff on actual host operations.
