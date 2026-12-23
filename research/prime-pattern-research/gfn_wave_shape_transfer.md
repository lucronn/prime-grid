# Can the two measured T4 inputs support different prices on the paid list?

## Decision · December 21, 2026

Using the two observations as a common upper envelope gives **zero
additional timing credit** from the valuation or bit-length mix.
One separate accounting change tightens the modeled upper budget
by **.702589 / .718906 T4-years**, about .00062% of the campaign.
It aggregates the valuations of all survivors before selecting any
paid subset. It depends on the existing higher-lift model and clock
transfer assumptions. No primary arithmetic was accelerated.

## Device evidence

The [fixtures](gfn_grid_t4.py) are \(2\cdot425666959249\)
and \(16\cdot55826137939\). The latter is the seventh original
40-bit rank boundary. The [paid family](gfn_wave_final.md#conditioning-on-the-final-screen)
is \(N=(16D)^{2^{23}}+1\). Each row has \(a=v_2(D)\in[0,6]\).
The shift-one base lies outside that family. The extra valuation
changes the numbers of steps in the mixed and plain phases.
The 32 subdivisions in each of eight groups constrain lengths
using [order statistics](gfn_wave_quantile.md).

| Cooperative engine, ms per step | Mixed | Plain |
| --- | ---: | ---: |
| Measured shift four, pooled by phase | 5.865718 | 5.837452 |
| Measured shift one, pooled by phase | 5.002836 | 4.996187 |
| Conservative transfer from shift four alone | 6.187878935 | 6.051375179 |
| Combined transfer set by shift one | 6.480088699 | 6.519932732 |

The [timing study](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
ran each shape on its own allocation. The raw phase ordering reverses
after charging the ratios against the reference engine. This leaves
input and allocation effects confounded. A pricing rule assigning
the smaller transferred rate to a positive fraction needs evidence
that the corresponding input class always admits that smaller rate.
Neither benchmark measures the other valuations on the same devices.

For each row let \(x,y\) be its mixed and plain step counts.
Both coefficients are nonnegative. The same shape maximizes both
transferred rates, so maximizing \(xm+yp\) over the two observations
gives the existing price for every row. This holds even if the exact
joint histogram of \(x,y\) is supplied. In particular any unseen row
could attain both current rates while matching all the observations.
The [earlier width and valuation work](gfn_phase_transfer.md)
and [two phase orders](gfn_ring_campaign_cost.md) already charge
the effect of a shifted step count.

For scale, applying the shift-four-only tariff to every job would
reduce the serial projection by 5,195.34 / 5,247.57 T4-years,
assuming complete transfer. This calculation switches the
valuation endpoint to \(3C\) because plain becomes cheaper, and
charges the slower rate on every slow retry. The larger saving
has no experimental support as a campaign claim.

## A joint upper bound on the expensive steps

Keep the [existing selection](gfn_wave_shared.md#how-many-jobs-fit-the-width-budget),
price cap, odds, 13 recovery checkpoints, retry pools, screening,
proof and replay. Work conditionally on the prescribed signs and
the fresh higher lifts of the existing model. Fix the 3,129,803
measured 46-bit survivors and let \(Y_i\) indicate survival of
the full remaining screen. For any subset of T paid survivors
the block count satisfies
\[
 B(T)=3T+\sum_{\rm paid}a_i\le 3T+Z,\qquad
 Z=\sum_i a_iY_i .
\]
The previous cap sums six separate high-probability limits.
Here we apply the [weighted martingale inequality](gfn_wave_weighted.md#one-upper-tail-per-pivot)
once to Z. We only use the original 40-bit counts as upper bounds
on the 46-bit valuation groups. No distribution of valuations
among the 470,197 missing rows is presumed.

For the early range 46–79 let \(f_i\) denote the compatible
fraction. To bound the sum of \((1/2-f_i)_+\) in each group,
apply the [fixed worst subset](gfn_progression_holdout.md#one-fixed-worst-subset)
argument with r equal to each of the six measured 40-bit tail
counts below. These r depend only on the earlier inventory.
Use \(m=92218,\ \alpha=.05,\ \rho=r/3600000\),
\(b=.002463370946088,\ u=.000687653008071\) from the
[early certificates](gfn_wave_valuation.py). Round up a bound
on the sum using the smaller of the old
\(.015386471596\max(r,430000)\) and
\[
 \frac{r}{2\alpha}\left[1-\exp\left(
 \frac{-\alpha b+(\log(1-\alpha)+\alpha)\sqrt u}{\rho}
 -\frac{\log(10^{10})}{m}\right)\right].
\]
Padding any smaller group to r only increases its total deficit.

| Minimum a | 40-bit count r | Early deficit bound \(D_r\) |
| ---: | ---: | ---: |
| 1 | 2,720,687 | 12,446 |
| 2 | 1,758,989 | 10,045 |
| 3 | 970,861 | 8,076 |
| 4 | 387,918 | 6,617 |
| 5 | 129,763 | 5,966 |
| 6 | 29,759 | 5,675 |

For the [late main range](gfn_joint_exposure.md#matching-the-earlier-scores)
and [quarter](gfn_quarter_band.md#simultaneous-mass-bound), the
corresponding total deficits are at most
\(A=3600000\cdot.002452\) and \(Q=5760000\cdot.002046745514357\).
Let \(E=1.062268191059\) be the early mass floor,
\(H=.09674630136322\) the late main floor and
\(M=.10413824981602\) the late combined floor.
One can reduce the true late masses to \(h,M-h\) with
\(H\le h\le M\), since their sum is at least M.
On every group their total weighted deficit is at most
\(hA+(M-h)Q\le HA+(M-H)Q\) since \(A<Q\).

For a row the strike probability is at least one minus the
exponential of the negative compatible mass. Apply the chord
from zero to \(s=(E+M)/2\), continued horizontally.
The total removal expectation on t actual rows of a group is
at least
\[
 (1-e^{-s})\left(t-\frac{E D_r+HA+(M-H)Q}{s}\right)_+.
\]
Subtract this from t and substitute \(t=r\) since the resulting
upper bound increases with t. Summing the six group bounds gives
\(E Z\le3391094.340600876\) rounded up. The six indicators for
a single row have been counted with exactly its valuation.

The positive increment bound is \(c=\sum r/2^{22}=1.430029153824\)
rounded up. The pathwise variance limit is
\(V=.505\sum_{a=1}^6(2a-1)r_a=8616613.505\), since these odd
increments sum to the square of each row's weight. With
\(\lambda=\log(10^{10})\) and \(z=c\lambda/3\), round down
the mean bound plus \(z+\sqrt{z^2+2V\lambda}\) to obtain
**3,411,025**. The six extra witness tails and one weighted
tail cost \(7\cdot10^{-10}\) in total. Adding them to the
[earlier 1.73e−8 accounting](gfn_wave_slots.md#pricing-the-later-screen-on-those-groups)
stays within its \(2\cdot10^{-8}\) debit. Keep every later
selection and risk charge as well.

## Pricing and replay

At the [inherited check prices](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
the extra cost per block is
\[
 2^{23}(.00651993273160819188-.00648008869930816857)
 -8(78.277509747-72.986281359)=291.9061410002\ldots
\]
seconds. The two full-list ceilings \(3C+3411025\) dominate
every shorter list on the same event. Filling vacancies
preserves the existing width proof. The gain is the difference
in block ceilings times this positive slope. The retry price
uses its original span caps independently of the new bound.

| Density | Old blocks | New blocks | Saving in T4-years | Percentage | Conditional total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nominal | 8,196,297 | 8,120,341 | .702589 | .000623% | 112,704.265641 |
| .99 | 8,245,653 | 8,167,933 | .718906 | .000632% | 113,827.392304 |

The implied speedups are 1.00000623× and 1.00000632×. Extra
overhead of 14.12 / 14.31 seconds per initial job would erase
the advantage. This is a conditional change to the reserve
only. Full candidate timings, conditional prime density and
the incident model still require validation.

The [Decimal replay](gfn_wave_shape_transfer.py) exercised 13,608
survival masks and 14 timing comparisons. A separate 192-bit Arb
evaluation gave upper-tail bounds \(1.00093046\cdot10^{-10}\)
and \(9.98621694\cdot10^{-11}\) at 3,411,025 and 3,411,026.
The M4 runs took .06 / .11 CPU seconds and .11 / .18 wall
seconds respectively, peak RSS 28,114,944 bytes. These checks
use archived counts and timings.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B gfn_wave_shape_transfer.py
~~~
