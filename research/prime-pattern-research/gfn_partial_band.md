# A fractional final screening band on the fixed clipped grid

## Protocol · December 21, 2026

[Prior comparison](gfn_trimmed.md) at 78 bits
uses the 436-row cut with C = 5,588,809. The
last band contains \(K=2^{54}\) positions
\(q=1+2^{23}k,\ K\le k<2K\). Test completing
just the first \(xK\) positions at
\(b=77+\log_2(1+x)\). Keep 39 confirmation pairs,
all earlier work and the [same job charges](gfn_clipped_recovery.md).
The comparison still charges the full last-band
amount for direct tag confirmations. The same
full-band lookup tail covers every subset.
Test the original per-position pricing assumption
and show the fraction of the expected savings
in screening that could be lost before break-even.

* Preliminary independent algebra gives at most
  about 60 T4-years savings at fixed linear price.
  Compare all 257 fractions from zero to one in
  steps of 1/256. Choose the fraction maximizing
  the smaller saving relative to the full band
  across nominal and stressed supply. Require at
  least 25 T4-years in both. Give a mathematical
  bound for any intermediate stopping point.
  Use the original mean, dispersion and hazard
  formulas at the effective bit depth as explicit
  assumptions. Verify both adjacent integer scores,
  the same two incident laws and the new retry caps.
* Freeze that cut before a fresh holdout. Check
  the power-gate cost on 8,192 independent positions
  passing the small mask in each of the retained
  prefix and omitted suffix, sampled with replacement
  using Random(20261221469), prefix first. Check all
  Euler passes for primality. Derive simultaneous
  one-sided 95% bounds on the omitted work from
  proved primes and on retained work from all passes.
  Also test a tighter statistical tail separately.
  Require positive matched savings in both supply
  scenarios even at the 95% lower omitted-work price.
  These arithmetic sensitivities cannot certify an
  absolute device-time budget.
* Draw a disjoint sample of 4,096 clipped survivors
  after the two previous pilot exclusions, ascending
  D frame with Random(20261221470). Mirror the same
  fractional cut in the 36- and 40-bit bands.
  Screen through all 9,704 earlier progression primes
  in the 32-to-40 range. Require simultaneous 95%
  lower survivor fractions above .90 times 32/b at
  both fractional checkpoints. Report the observed
  and local-product differences relative to full bands.
  Use no new candidate primality labels or device runs.

## Cost and odds

The [driver](gfn_partial_band.py) prices all
257 cuts. It uses the same
[private rows](gfn_trimmed.md), maximum-length
prices for extra jobs and independent proof
reserves. A full final band costs 1,285.548843
projected T4-years before direct confirmations.
Keep the entire .812322-year [confirmation
allowance](gfn_confirm_bound.md) even at the
shortest cut. With the original tag coefficients
each count on a prefix is at most the corresponding
count on the full interval, so its lookup tail of
\(10^{-8}\) still suffices. Assume all other
screen work scales with the retained length.

The best nominal fraction is 154/256, saving
58.02146 years. Supply stress and the smaller
of the two savings select **157/256**. This
retains 11,047,892,835,893,248 positions up to
exclusive k = 29,062,291,345,375,232 and
\(b=77.689997971419\). The shorter screen saves
497.14584 years before the extra job charges.

| Quantity | Nominal | Stress |
| --- | ---: | ---: |
| Jobs at 78 bits | 1,682,340 | 1,700,121 |
| Jobs at chosen cut | 1,689,053 | 1,706,901 |
| Score one job short | .5000875704391 | .5000873833738 |
| Score at quota | .5000877762698 | .5000875857368 |
| Retry cap | 3,360,340 | 3,395,807 |
| First prime, quarantine and overload risk, at most | .000289347 | .000351223 |
| Full band years | 112,818.48311 | 113,980.99815 |
| Chosen years | **112,760.60735** | **113,927.50654** |
| Saved years | 57.87575 | 53.49161 |
| Percent saved | .05130% | .04693% |
| Speedup | 1.00051326× | 1.00046952× |
| Screen saving lost at break-even | 11.6416% | 10.7597% |

The [recovery bounds](gfn_clipped_recovery.md)
use 39 extra pairs. At the largest job counts,
1,704,186 and 1,722,188 at 77 bits, the respective
risk sums stay below .000342 and .000414 under
both incident laws. Keep the second .0005 for
exhausting the retry count. The two .0020021
execution debits, .01F premium, setup, full
verification and independent replay allowances
remain in all totals. Independent arithmetic
matched the chosen cut, both optima, costs,
quotas and retry caps.

## Bound on all intermediate cutoffs

Use the [same score](gfn_rectangle.md#matched-cost-results)
with \(c=32sC,\ a=1.781072417990198\,\mathrm{rate}/333192839\),
\(z=bn\), and \(m=c/b\). The supply and
conditional prime priors at noninteger b are
assumptions. In each bit interval \([l,h]\),
an upper bound before the debits is
\[
  (1-\exp(-z[-\log(1-ah)]/h))
  \left(1-\frac{\sqrt{(c-z)^2+Vcl}-(c-z)}{2z}\right).
\]
The hazard per unit z increases with b, as
does the shortage fraction. Use the favorable
endpoint of each separately. The resulting
score increases in z through c by the same
derivative argument as the integer quota,
since \(-c\log(1-ah)/h<1.2\). With n fixed
at the 78-bit quota or below, the true score
also increases with b. Indeed the loss
\(A/n\) has derivative with respect to
\(\log b\) at most \(mA/[n(m-n)]\), by
differentiating the square root. A sharper
bound replaces m in the numerator by n since
\(A(A+m-n)=Vm/4\) gives
\(-m\,dA/dm=A(n-A)/(2A+m-n)\).
Thus the derivative of the gross score divided
by \(1-(1-ab)^n\) is at least
\(.5(1-A/n)-A/(m-n)>0\) near the quota,
using \(n\ge1.6\) million and \(m-n>130000\).
Smaller n cannot reach the floor even with
perfect supply. Hence all feasible cutoffs
need at least the 78-bit quota.

For each of 256 equal bit intervals bisect
the optimistic score to .0001 in z, reduce
the lower endpoint by .001 and require a
score gap above \(10^{-15}\). This supplies
a necessary lower bound \(z_0\). In the
[Bernstein calculation](gfn_clipped_pool.md)
let \(p=1-\exp(-.00622298)\),
\(T=\log 2000,\ A_0=T(p+1/3)\). The unrounded
retry threshold is
\[
 \frac{318np+272+A_0+
 \sqrt{A_0^2+2Tp(318n+272)}}{1-p}.
\]
The square root increases, so each additional
job adds at least \(318p/(1-p)\) retries on
average up to one retry of rounding slack in
the whole difference. At price u per extra job
including that linear term, price v per retry,
full-band slope Y and 78-bit quota \(n_*\),
the gain in years is bounded by
\[
 Y(2-2^{b-77})-u(z_0/b-n_*)+v .
\]
This is concave. Take the larger endpoint of
its midpoint tangent, round out by .000001 year
after the 55-digit calculation, and maximize.
The ceilings are **58.05964** years nominal and
**53.50560** stressed. An independent tangent
calculation located the same maximizing cells,
172 and 175 counting from zero. The scope is
the fixed tariff, supply, ordering and check
model. Even the best real cut under those
assumptions has little upside left.

## Independent position and supply controls

For a position surviving the mask, the
[gate](gfn_position_gate.md) uses \(17+h(k)\)
calls on failure and
\(72158+23h(2k-1)+h(k)\) on a completed join,
before confirmations. The ranges [54,108] and
[54,110] enclose the two power counts.
Every sampled Euler pass was a FLINT-proved
prime. An independent grouped-mask, direct
power and primality calculation reproduced
the means, counts and hashes. The earlier
16-block sample put only two blocks in the
suffix.

| Region | Proposed | Kept | Pass | Mean calls |
| --- | ---: | ---: | ---: | ---: |
| Retained | 65,969 | 8,192 | 2,405 | 21,833.80017 |
| Omitted | 65,915 | 8,192 | 2,488 | 22,595.32373 |

For risk t use radius \(\sqrt{\log(2/t)/16384}\).
Bound the omitted full-join fraction below by
the proved-prime frequency less the radius
and the retained fraction above by Euler passes
plus the radius. A union bound covers both for
the frozen split. These are two separate price
comparisons. The first values the work removed
from an otherwise identical full computation.
The second increases the price of retained work
against the frozen historic bill. Both retain
the assumed mask density and seconds per call.

| Risk | Radius | Omitted full-band equivalent, lower | Retained equivalent, upper | Smaller matched saving | Smaller saving vs frozen bill |
| --- | ---: | ---: | ---: | ---: | ---: |
| .05 | .01500504 | 1,262.98241 | 1,296.13094 | 44.76475 | 47.00181 |
| \(10^{-8}\) | .03415575 | 1,238.59477 | 1,320.94662 | 35.33359 | 31.78282 |

Charging a separate \(10^{-8}\) sampling
debit to the chosen quotas leaves margins
\(1.94608\cdot10^{-7}\) and \(4.07583\cdot10^{-9}\)
over .500087571661. Charging it throughout
the menu adds one job to 10 nominal and 12
stressed entries, including the full stressed
band. The winners are unchanged. None of
these probability bounds measures physical
GPU speed.

After the 3,714 and 4,096 earlier pilot
exclusions the fresh frame has 5,580,999 D.
The same first-strike array supplies the
whole and partial comparisons. Extend the
simultaneous 95% limits for the fresh frame
to all 5,588,809 by allowing arbitrary results
on both earlier pilots.

| Partial b | End k exclusive | New primes | Live of 4,096 | Whole band live | Observed | Local product | Local gain | Population limits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 35.6900 | 6,608 | 469 | 3,715 | 3,688 | .90698 | .90639 | .00721 | [.88261,.93021] |
| 39.6900 | 105,728 | 7,901 | 3,313 | 3,292 | .80884 | .81549 | .00620 | [.78461,.83221] |

Both lower limits meet the pilot gate. This
measures shallow supply. The conditional prime
hazard, deep survivor count, sustained rates
and incident laws remain unmeasured. No new
prime labels were assigned to survivors.

SHA-256 over prefix and suffix kept k in draw
order, sampled D and additional first strikes,
little-endian uint64 except uint32 strikes

~~~text
0ee5ae31268ce2450cb92f8dfef21017b8825e7bb0a54e5c5a7a416ecf771319
82ed95798e8c08a2c456562dbdd961d1cf208bc765110649f71b255e54531852
abfb6c695ff28b4aba46194425fe32b62706cc9914fab00d1f468f498f677b01
9f8eda9ec473c3e3b2c85ec83a774c87b0a674916cc1d05a3edd025f176b7826
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_partial_band.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_trimmed.py
~~~

The new run and previous menu regression
used 8.59 CPU / 9.00 wall seconds on one
low-priority M4 thread, peak RSS 296,632,320
bytes. The separate gate replay used .70 CPU /
.71 wall seconds and 35,160,064 bytes peak RSS.
No device runs or target-size powers.
