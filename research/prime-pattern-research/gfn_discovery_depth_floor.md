# Joint limit on depth, primary quota and retry capacity

## Protocol before minimization · December 21, 2026

Changing the [number of shared windows](gfn_discovery_parity_depth.md)
saved 449.506386 nominal T4-years on a three-point comparison.
The continuous surrogate put its best depth close to the chosen
one. A separate retry calculation at fixed depth suggests that
buying different numbers of primaries and retries has less than
six years of upside. Check all three knobs at once. Use the
published half-depth schedules at densities 1, .99 and .95
and match each schedule's own delivery score, rounded down by
less than one part in a trillion.

Allow real window counts, unlimited candidate supply, any mix
of lesser screening depths at the same per-position calibration,
and arbitrary primary and retry caps. Keep the standard S pilot
tariff, its mandatory charges and the current incident and
delivery rules. Each paid late window screens the entire grid.
Give the benefit of every window to every position. The full
budget has to cover at least the pilot price. Seek a lower
bound on this price over the entire relaxation. Use only the
single-incident law and its first overload term, and remove the
other positive risks in the relaxation. Enclose the minimum
with a supporting line using interval arithmetic. Compare to a
separate Newton or grid minimization and the actual tariffs.
Test whether even this relaxation saves less than .02% at
each density. Report the largest possible improvement at fixed
depth too.

For scale, repeat the nominal bound assuming 2×, 10×, 100×
and unlimited acceleration of just the primary and retry
exponent work. Keep all other spending, including verification.
Allow the screening depth to adjust. These are limits for
this accounting model, independent of the pending GPU trial.
They give no experimental credit. Check sensitivity to the
cost of the additional late windows. Use published rates and
the 32-bit price envelope, with no new candidate outcomes.

## Why every supported quota must pay for a long prefix

Write W for the number of whole-grid windows, b for
\(44+\log_2 W\), n for primary slots and A for grants. Each
marginal success probability in the [current quota model](gfn_discovery_parity_depth.md#matched-cost-results)
is bounded by \(p=c b\), where
\(c=5.345470278820122\cdot10^{-9}\rho\) rounds up the
calibrated rate for relative density \(\rho\). Even a mixture
of smaller depths cannot achieve a larger independent gross
success probability for any prefix of a given size. This
step uses the calibrated product calculation. It would need
to change for a new predictor with demonstrated lift.

Use the [recovery score](gfn_prefix_recovery.md#incident-and-retry-bounds)
with the current 41 overload slots and eight attempts.
For \(\lambda=.00622298\cdot1.00000002\) put
\(u=1-e^{-\lambda}\) and
\(F=318\lambda^3(1+u+\cdots+u^7)/6\).
The single-incident law alone makes the charged risk at least
F at every positive endpoint. It becomes one whenever
\(A-286\le(318j+A)u\) at endpoint j by the rule at or
below the binomial mean. Every later endpoint also receives
risk one. This is a property of the scoring rule, independent
of whether an actual campaign would exhaust its grants.

Take j to be the largest prefix endpoint with positive
delivery weight. All endpoint weights are nonnegative and
sum to at most \(1-F\) by telescoping. The prefix probability
at each is at most \(1-(1-p)^j\), even with unlimited supply.
For score target t keep only the fixed .0030142203 debit and
drop the separate dependence debit. Necessarily
\[
  (1-F)[1-(1-p)^j]\ge t+.0030142203.
\]
With \(H=-\log(1-(t+.0030142203)/(1-F))\), the inequality
\(-\log(1-p)\le p/(1-p)\) gives
\[
  n\ge j\ge J(b)=H\left(\frac{1}{cb}-1\right),
  \qquad A\ge\frac{318uJ(b)+286}{1-u}.
\]
This remains necessary even if the last funded primary and
the last payable prefix differ. Arbitrary grant allocations
here refer to the cap in this score, with its existing risk
and incident laws.

## Price minimization

The pilot is a required branch of the charged maximum.
Its [component charges](gfn_discovery_skipped_price.py) are
affine in the three purchases. In T4-years write the fixed
fee as B including early screening, the primary and grant fees
as m and r, and the additional window fee as w. In seconds
the standard m and r are 1,867,245.794707 and 10,713.825681,
respectively. The late w is .439390478066 seconds.
The [calculation](gfn_discovery_depth_floor.py) reproduces
every half-window budget to within \(10^{-30}\) T4-years
from its separate coefficients and rounds the coefficients
down before substitution. A lower price bound is
\[
 B + w(2^{b-44}-2^{26})+\frac{286r}{1-u}
   +\left(m+\frac{318ur}{1-u}\right)J(b).
\]
The derivative of its nonconstant part \(a/b+w2^{b-44}\)
is \(-a/b^2+w(\log 2)2^{b-44}\), strictly increasing.
Bracket its zero on [70,100] with 96 bisections using
224-bit interval arithmetic. A supporting line from the
left bracket endpoint evaluated on the right bounds the
minimum from below. At 100 bits the window charges alone
exceed the minimum. Even subtracting 75 years for the whole
early screen at 70 bits gives a larger price. Shallower
allocations require at least as many primaries and grants.

| Density | Current price | Minimizing b in relaxation | Floor | Maximum years saved | Maximum at fixed b |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 98,766.185452 | 80.852756 | 98,759.624086 | 6.561366 | 3.874573 |
| .99 | 99,745.414684 | 80.866756 | 99,737.741584 | 7.673100 | 3.935596 |
| .95 | 103,914.873398 | 80.924840 | 103,900.405460 | 14.467937 | 4.391766 |

The targets used were .500088714358, .500088809795 and
.500246475601. Lower costs are rounded down and savings
ceilings up. The largest possible percentage reductions on
these tariffs are .006644%, .007693% and .013923%.
This retires joint fine tuning of all three caps for a .02%
improvement on this model. The minimum of the relaxation need
not be attainable. It grants full supply and discounts risks.

## Arithmetic and screen sensitivity

Multiply only primary and retry exponent costs by the residual
factor in column one, leaving setup, checks, recovery overhead,
proof, replay and audit paid. Independently vary the per-window
charge after the early cutoff. Each entry optimizes its own
depth and matches the nominal delivery target. All floor
prices below are truncated to hundredths of a T4-year.

| Exponent cost | b at standard fee | Half fee | Standard fee | Double fee |
| ---: | ---: | ---: | ---: | ---: |
| 100% | 80.852756 | 97,576.50 | 98,759.62 | 99,970.88 |
| 50% | 79.932607 | 51,073.29 | 51,698.22 | 52,337.96 |
| 10% | 78.009203 | 13,285.58 | 13,449.93 | 13,617.95 |
| 1% | 76.462834 | 4,587.02 | 4,642.97 | 4,699.90 |
| 0% | 76.105483 | 3,606.97 | 3,650.54 | 3,694.77 |

At the same rate of prime discovery, eliminating the exponent
work alone would still leave over 3,650 T4-years of other
charges at the standard screen fee. Large reductions beyond
that level would require changing those charges or the
number of tests. A faster combined arithmetic operation may
also reduce checkpoint or verification costs. Such a change
requires a new price comparison.

A second calculation using Newton iteration and scalar prices
agreed to six decimal places. Run
`python -B gfn_discovery_depth_floor.py` in the project
Python environment. The one-thread run used 2.36 CPU seconds,
2.37 elapsed seconds and 129,499,136 peak resident bytes.
This calculation used no new candidate labels or accelerator
time.
