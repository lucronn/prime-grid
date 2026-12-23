# What a deeper screen would cost at 100 million digits

The [historical 10.0793% cut](gfn_discovery_history_gaps.md#where-pooling-matters)
prompted a test at n=23. For the wider unsplit schedule a deeper
cut alone can save **at most .317259% / .319020%** at the existing
per-position tariff, conditional on the assumptions below. These
are upper bounds on possible savings in the priced schedule. None
of the four tested depths reduced the budget.

## Comparison

Match each [unsplit control](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
at its selected discovery and proof score. Nominal uses offset −.5,
1,562,424 jobs, score .500088362461610258 and 112,623.480312 T4-years.
Density .99 uses −.25, 1,578,221 jobs, .500088676974111191 and
113,741.961589. Keep the sign estimates, debits, 256 width classes,
13 checkpoints, serial verification, retry policy, proof, replay,
audit and previous screening. Recalculate local quota crossings at
the same offsets. Charge one extra T4-day for review. The
[bounded retry policy](gfn_wave_grant_limit.md#result) has a separate
nominal cost of 112,535.807783 T4-years and a .99 cost of
113,653.136004. The results here apply to the unsplit controls.

Let \(A=2^{24}\), \(X=13\cdot2^{80}\), \(b_0=\log_2 X=83.700439718\ldots\)
and \(Y=AK=2^b\) for integer K. Each row below extends the existing
screen once from X to Y and charges \((Y-X)/A\) additional positions.
The [archived price](gfn_wave_extend.md#matched-discovery-and-proof-budgets)
corresponds to 63.915569142 ns per position, including 1.301143020 ns
of setup. The extrapolation reuses that rate even outside the
measured range. The [current arithmetic](gfn_progression.cuh)
specifies \(q<2^{86}\) and the [gate](gfn_progression_gate.cuh)
takes a 64-bit k. The 88- and 93-bit costs are hypothetical.

| b | Conditional mean supply floor | Jobs nominal / .99 | Added T4-years | Total T4-years nominal / .99 | Speedup nominal / .99 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 84 | 1,667,656.89 | 1,556,894 / 1,572,635 | 437.831 | 112,670.116 / 113,784.684 | .99959× / .99962× |
| 85 | 1,648,041.82 | 1,538,583 / 1,554,139 | 2,772.915 | 113,709.853 / 114,811.331 | .99045× / .99069× |
| 88 | 1,591,865.17 | 1,486,153 / 1,501,178 | 35,464.085 | 142,692.048 / 143,755.928 | .78928× / .79122× |
| 93 | 1,506,283.89 | 1,406,298 / 1,420,514 | 1,193,665.549 | 1,295,244.453 / 1,296,251.049 | .08695× / .08775× |

At 93 bits the nominal full-test cap falls by 156,126 jobs.
The retained budget is 101,578.903481 years. After review, the
remaining 11,044.574093 years for 589,359,061,636,212,588,544
positions allow .591389 ns each. Setup alone costs 24,299.707 years
with the archived batch size, even granting free arithmetic.

| b | Break-even ns nominal / .99 | Required speedup on added positions | For 1% total saving | For 5% total saving |
| ---: | ---: | ---: | ---: | ---: |
| 84 | 57.108 / 57.679 | 1.119× / 1.108× | Exceeds gross gain | Exceeds gross gain |
| 85 | 38.875 / 39.267 | 1.644× / 1.628× | 4.949× / 4.898× | Exceeds gross gain |
| 88 | 9.724 / 9.823 | 6.573× / 6.507× | 8.307× / 8.223× | Exceeds gross gain |
| 93 | .59139 / .59738 | 108.077× / 106.993× | 120.349× / 119.140× | 220.502× / 218.246× |

## Conditional change to the score

Use RH for zeta and the character GRH in the
[quarter-band projection](gfn_quarter_band.md#conditional-check-under-grh).
The bound on the conductors depends on the same odd kernels.
Take \(h=.00036,\ t=Xe^{-h},\ z=Ye^{-h}\). For the four cuts
\(Xe^h<z\). The [outward ramp](gfn_depth_ceiling.md#conditional-upper-mass)
and the inward ramp give the following log survival bounds. Write
\(m=\log(b/b_0)\) and

\[
 E(u)=\frac h{2\log u}+\frac{133.981428A}{\sqrt u\log u}
       +\frac{A}{u\log u(1-u^{-2})}.
\]

The modeled conditional survival of each row through the additional
screen lies between \(e^{-H}\) and \(e^{-L}\), where

\[
\begin{aligned}
 L &=m-E(X)-E(z)-2A/X-2/\sqrt X-3A/X^{2/3}-2/X,\\
 H &=(m+E(t)+E(Y))X/(X-1)+1/[2(X/A-1)] .
\end{aligned}
\]

The lower expression subtracts the prime-power charges. The upper
keeps them, converts the weight from \(A/q\) to \(A/(q-1)\) and
adds a conservative log remainder over all later k. The resulting
intervals at 84 and 93 are [.00354782000428,.00359731509748] and
[.10533924275391,.10537128254070], rounded outwards.

The [conditional discovery law](gfn_wave_final.md#conditioning-on-the-final-screen)
still requires marginal floors on every eligible row at 79 bits,
fresh higher lifts through the new cutoff and independent terminal
thinning. Uniformity gives a common factor \(e^L\) in the per-row
prime floor. Multiply p and the dummy probability \(p e^{.06}\)
by this factor once. This leaves the old normalized exposures and
padding argument intact. Round both \(e^L\) and \(e^{-H}\) down
to 24 decimal places. For supply multiply each old prefix floor
by the latter and round down again to ten places. The earlier
[variance and valuation argument](gfn_wave_extend.md#transfer-to-the-discovery-calculation)
covers the entire tail under the same model. Recompute all targets,
shortfalls and delivery weights. The 3,129,803 observed 46-bit
survivors of 3.6 million original candidates provide the starting
data. Later survival, prime calibration, incidents and timing transfer
remain assumptions.

## A bound across all intermediate cutoffs

This calculation bounds savings attainable by changing the cutoff
in the same score formula at the stated tariff. It permits any slot
offset. It also grants sufficient inventory and perfect delivery
before the common debits. For all \(b_0\le b\le93\), the outward
ramp requires only \(Y\ge X\). Since E decreases,

\[
 H-m\le (E(t)+E(X))X/(X-1)+\log(93/b_0)/(X-1)
             +1/[2(X/A-1)]<.000026 .
\]

Each checkpoint covers at most C jobs. Nonnegative weights sum to
at most one, the padded average log exposure is below .06 and
shortages can only decrease the [score](gfn_wave_shared.py).
The common risk debit exceeds .003014. Hence, putting
\(u=p e^{.060026}\) with p the original 79-bit rate, the modeled
score is bounded above by \(1-(1-u b/b_0)^C-.003014\).
Both controls exceed .500088. With
\(\lambda=-\log(1-.500088-.003014)\), use
\(-\log(1-v)\le v/(1-v)\) to obtain

\[
 C\ge\lambda\left(\frac{b_0}{u b}-1\right).
\]

The [retry formula](gfn_clipped_pool.py) requires a positive
Bernstein margin for its initial allowance J. Consequently
\(J-272>(318C+J)(1-e^{-.00622298})\), giving
\(J>318(e^{.00622298}-1)C>1.98C\). The later adjustment adds
3,814 starts. Use only 1.98C fast retries, full length, 3C moved
blocks and the most generous width credit of 898,489 bits per job.
The [maximum serial bill](gfn_skip_slope_price.py) includes that
full-length placement at its actual credit and retry cap. Granting
more credit and fewer retries lowers its cost. With inherited
fees the relaxed fixed cost F is 2,074.521551089 years and cost
per job U is .070651851920543 years.

Drop the additional review day, round screening down to 63.9155 ns
per position and let \(R=(X/A)\cdot63.9155\cdot10^{-9}/31557600\).
For \(d=b-b_0\ge0\), the relaxed total costs at least

\[
 F+U\lambda\left(\frac{b_0}{u(b_0+d)}-1\right)+R(2^d-1)
 \ge I+Sd+\tfrac12 R(\log 2)^2d^2 ,
\]

where \(I=F+U\lambda(1/u-1)\) and
\(S=R\log 2-U\lambda/(u b_0)\). This uses
\(1/(1+x)\ge1-x\) and \(e^x\ge1+x+x^2/2\) for \(x\ge0\).
The quadratic can lose at most
\(\max(0,-S)^2/(2R(\log 2)^2)\) below I.

| Quantity | Nominal | .99 density |
| --- | ---: | ---: |
| S, T4-years per bit | −1.425051 | −14.723039 |
| Maximum drop from I, years | .001114 | .118902 |
| Budget floor, T4-years | 112,266.173183 | 113,379.102892 |
| Saving ceiling, rounded up | .317259% | .319020% |

The relaxation already grants slack at the starting depth. Small
improvements remain possible. For larger cutoffs the added screen
alone already exceeds the full budget at 93 bits if the same price
floor holds. A different cost per position or discovery model requires
a fresh calculation.

## Reproduction

Use the [offline Python prefix](gfn_direct_sass.md#reproduction)
with [gfn_discovery_history_gaps_price.py](gfn_discovery_history_gaps_price.py).
The final M4 run used 7.04 CPU / 7.10 wall seconds and 94,306,304
bytes peak RSS. Decimal precision 60 and 224-bit Arb. No new GPU
or cloud allocation. A separate calculation with cumulative credits,
noncancelling shortfall formulas and reversed delivery differences
reproduced the nominal 93-bit crossing at 1,406,298 jobs, 2,802,236
retry grants, 919,021 slow grants and 737,069,454,594 bits of
credit. The primary scores at 1,406,297 and 1,406,298 are
.500088338364561 and .500088585389810. An independent 75-digit
Decimal calculation reconstructed the fee from 286 mixed and 30
plain checks, two tails and 1.98 fast grants per job and reproduced
both savings ceilings within \(10^{-9}\) percentage points.
