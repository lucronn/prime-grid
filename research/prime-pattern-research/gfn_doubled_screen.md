# Pricing the shared screen at twice the GFN exponent

## Protocol · December 21, 2026

Replace the half-price assumption in the
[doubled-grid projection](gfn_doubled_order.md).
Keep the same 6,413,294 unresolved shallow
survivors, capacities, depths, live valuation
ceilings, proof, incident and replay costs.
No target label or device trial. Price the
whole 79-bit screen, including the full
rectangular list before clipping. Keep 112,760.61
and 113,927.51 T4-years as the nominal and
stressed [partial-band references](gfn_partial_band.md).

* The independent design audit identified
  1,205 live values, 617 literal seeds too wide
  for 16 bits, and fourth powers up to 65 bits.
  Try 16-bit heads, a high seed marker, and
  reuse the power of two computed by the
  [Euler position gate](gfn_position_gate.md).
  Require 32 KiB including the scalar reserve.
  Compare all 6,626 keys, links visited, tags,
  positives and product counts at the audited
  73, 76, 77, 78, 79 and 82-bit upper primes
  and the 77-bit midpoint prime against direct
  modular powers. Test nonunit and unit composite
  rejection, four planted positives, negatives
  and a forced full chain. Recheck the legacy
  layout. No arithmetic credit for a failed
  assertion or a mismatch. Distinguish band
  limits from the 82-bit arithmetic control.
* A preliminary audit found the previous
  equal lookup allocation too loose at 73 bits.
  Recompute the [interval and tag bounds](gfn_confirm_bound.md)
  on the seven relevant bands, giving the 73-bit
  tag event twice \(10^{-9}\) and each remaining
  event \(5\cdot10^{-10}\). Require fewer than
  100 direct modular calls per kept position
  on average in each band. Price at 24 per
  confirmation even if 23 suffice. Charge the
  full \(10^{-8}\) risk to both scores.
* For a fresh control use Random(20261221475)
  to draw 16 aligned blocks of 8,192 per band
  without replacement in increasing bit order,
  then 12,288 independent uniform k with
  replacement conditional on passing the mask
  in the combined high interval. Use a separate
  seed 20261221476 for the twelve test parameters.
  Count all Euler survivors including any
  pseudoprimes as full joins. Check the C++ mask
  and gate against independent exact arithmetic,
  prove passing positions with FLINT or count
  composites, and compare block counts with the
  separate uniform control. Compute the latter's
  one-sided Hoeffding upper endpoint at risk
  \(10^{-8}\). Also price every masked position
  as a full join, with maximal exponent costs.
* Keep the original price through 72 bits after
  halving positions. Use 80% scalable and 5%
  extra charge as before. Check sensitivity to
  using the deterministic upper bound on mask
  density versus the measured calibration
  density. Require both projected bills to beat
  their respective references at the independent
  upper endpoint, charging another \(10^{-8}\)
  for sampling uncertainty in that scenario.
  Report the total gain, hardware break-even
  and the dependence on extrapolated rates.
  Arithmetic counts alone earn no measured
  wall-time saving.

## Full position arithmetic

For \(L=2^{23},B=256xy,N=B^L+1\) every odd
prime divisor q of N has \(q=1+2Lk\). At a
prime position q, \(A^k=1\) for \(A=2^L\bmod q\)
by the quadratic character of two. Discard a
failure. Use the [three-limb implementation](gfn_position.h)
with argument 2k, retaining k for this check,
the affine index and the inverse exponent.
The [bounded join](gfn_bounded_join.cpp) is
compiled with GFN_DOUBLED by the [driver](gfn_doubled_screen.py).
To compare \(x^L\) with \(-(256y)^{-L}\),
multiply each product tree root by \(A^8\)
and check its inverse using exponent \(2k-1\).
At a prime q all axes are units and the scaled
root is an Lth power. Inversion failure proves
the position composite. At every matching tag
recompute the direct power from the two original
axes, including when a composite passes both
gates. Require full chains and replay any output
overflow before accepting coverage.

The [compiler](gfn_bounded_join.py) checks the
original factorization and every terminal value.
Every pair of distinct axes has ratio below
two in either order, so no terminal is required
as a factor later. The seed and product counts
are 2,799 and 5,032, with 770 and 435 internal
ones. The parity rank of the factor vectors
and their within-side differences is 2,799.
Mark a literal with bit 31 and store its value
in the low 17 bits. Products still encode two
16-bit indices. The largest possible fourth
power is below \(2^{65}\), smaller than q here.
Use a 64-bit square and a 128-bit fourth power
before conversion. The old 32-bit square would
already lose a bit at 65,536. Encoding \(2^{64}\)
and squaring 17 times supplies the shared first
seed. Three more squarings give the shift.

| Workspace | Bytes |
| --- | ---: |
| 1,205 internal triples | 14,460 |
| Inverse tree | 3,072 |
| 1,024 unsigned 16-bit heads | 2,048 |
| 2,926 packed links and tags | 11,704 |
| Index coefficients and scalar reserve | 1,024 |
| **Total** | **32,308** |

Using 32-bit heads would require 34,356 bytes.
The maximum head is the sentinel 4,095. The
serial host mirror establishes the representation.
A parallel table needs synchronized insertion
or separate owners for each bucket. Read-only
codes, axes and hash parameters take 31,324,
26,504 and 48 bytes respectively. The externally
stored audit keys take 106,016 bytes. Register
use, traffic, synchronization and occupancy are
unmeasured. The little-endian code digest matched
an independent compiler check.

For \(h(k)=\lfloor\log_2 k\rfloor+
\operatorname{popcount}(k)-1\), a rejection
costs \(18+h(k)\) modular products. A full join
before direct powers costs
\[
 18+3+22(2799-1)+5032+3(2926-23)+46+
 h(k)+23h(2k-1)=75364+h(k)+23h(2k-1).
\]
This includes the partial batch of 110.
Charge 24 calls for every direct power.

| Prime position | Calls | Link visits | Longest chain | Aliases |
| --- | ---: | ---: | ---: | ---: |
| 73 high | 77,690 | 10,500 | 9 | 0 |
| 76 high | 77,811 | 10,514 | 10 | 0 |
| 77 high | 77,858 | 10,576 | 9 | 0 |
| 78 high | 77,931 | 10,499 | 9 | 0 |
| 79 high | 77,955 | 10,636 | 11 | 1 |
| 82 high | 78,051 | 10,461 | 10 | 0 |
| 77 middle | 76,754 | 10,674 | 10 | 0 |

Independent powers reproduced all 46,382 keys.
The first run assumed no aliases in an additional
count check. At the 79-bit endpoint k =
36,028,797,018,963,831 the new seed produced one.
For x = 64,901 and y = 51,703 the full tags
722,343,069 and 1,796,084,893 differ by \(2^{30}\).
The direct residue 434,643,219,692,148,080,392,953
correctly rejected this false match. The replay
checks the exact alias count against arbitrary
precision arithmetic, including the extra 24
calls. A separate implementation reproduced
every chain total, maximum and the collision.

Both the test parameters and the all-zero map
recovered the four planted sign combinations
and rejected 2,926 deliberately colliding
negatives. At the two composites following the
77-bit midpoint control with offsets 1 and 7,
the gcds with the right product were 4,063
and 1. The gate rejected both in 75 and 74
calls. Inversion alone rejected them after
18,571 and 18,570. The previous raw and indexed
joins passed again at 29,856 bytes.

## Confirmation and cost tails

Each b-bit band contains \(K=2^{b-25}\)
positions. With the earlier mask through 8,192
use the [outward interval recurrence](gfn_confirm_bound.md)
at t = b−25. For all 10,826,200 pairs even
before clipping, \(N<2^{40L}\), so a pair
has at most \(\lfloor40L/(b-1)\rfloor\)
distinct prime divisors in this band. A
composite hit requires a divisor p in the same
progression below the square root of the ceiling.
Bound its possible masked multiples by the
upper interval density at
\(\lfloor\log_2(K/p)\rfloor\) times K/p,
rounded down. At b = 79 there are 3,506 such
p, at most 188,446,741 masked multiples summed
over p, and at least 2,219,512,529,385,850
kept positions. The independent audit agreed.

Use a fresh uniform choice of twelve parameters
in the earlier pairwise-independent affine hash.
The test seed is for reproduction only. Raising
the 73-bit error allowance for false tags from
\(5\cdot10^{-10}\) to \(2\cdot10^{-9}\)
reduces its 118.0645 call bound below 88.
With the original allowance on the other thirteen
events the union costs \(8.5\cdot10^{-9}\).
The scores still pay \(10^{-8}\). These are
simultaneous band averages per kept position,
including the genuine pair bound.

| Bits | Genuine pairs upper | Visits upper | Direct calls upper |
| ---: | ---: | ---: | ---: |
| 73 | 2.37435 | 13,171 | 87.646 |
| 74 | 1.62102 | 12,405 | 82.056 |
| 75 | 1.25770 | 11,866 | 60.703 |
| 76 | 1.07957 | 11,486 | 47.522 |
| 77 | .99633 | 11,218 | 39.243 |
| 78 | .95792 | 11,029 | 33.888 |
| 79 | .94018 | 10,895 | 30.334 |

## Fresh position samples

| Bits | Mask survivors | Euler passes | Calls before confirmation |
| ---: | ---: | ---: | ---: |
| 73 | 16,461 | 5,253 | 406,223,531 |
| 74 | 16,424 | 5,189 | 401,623,613 |
| 75 | 16,284 | 5,080 | 393,349,289 |
| 76 | 16,418 | 5,038 | 390,043,048 |
| 77 | 16,251 | 4,984 | 386,158,033 |
| 78 | 16,384 | 4,942 | 383,239,908 |
| 79 | 16,322 | 4,806 | 372,785,397 |

The 917,504 raw positions gave 114,544 kept
and 35,292 passes. FLINT proved all passes
prime. These are primes q used for screening.
No search input N was labeled. Weighting
conditional band means by raw band lengths
gives .29966795 passes and 23,269.492 calls
including direct allowances. The actual pooled
mean can differ if mask density varies.

The separate rejection sample used 99,026 draws
from \(2^{48}\le k<2^{55}\). It produced 3,686
passes, all prime, among 12,288 kept positions.
Under independent sampling the one-sided upper
endpoint is
\(3686/12288+\sqrt{\ln(10^8)/(2\cdot12288)}
<.32734517\). An independent implementation
matched every block total and the entire sample
tally. The model permits pseudoprimes. Charge
every pass in full.

## Projected 50% price

The 24 shallow prime positions leave
\(2^{55}-256\) raw k to cover. Price \(2^{48}-256\)
through 72 bits at 1.05 times the original four
units per axis-position. Above 72 bits use
\(.25+.8C/164871\) times those four units
for C conditional calls. Use the same
[calibration](gfn_screen.md), including the
slowest measured window and 25% premium.
For an upper pass fraction f use
\(C=18+108+f(75364+23\cdot110-18)+87.646\).
The high interval's deterministic upper mask
density is .125820830 rounded up. For the
density sensitivity multiply C by 1.01061146,
the ratio to the 22 short windows' aggregate
density .124499706, using unrounded values.
This is a pricing assumption. The slowest
calibration window was at 62 bits on a different
workload. All setup, scheduling, link visits,
output processing, overflow recovery and
synchronization must fit the assumed price.

| Scenario | Screen years | Nominal T4-years | Stressed T4-years |
| --- | ---: | ---: | ---: |
| Prior half price | 2,701.19 | 110,665.14 | 111,769.33 |
| Fresh block estimate | 2,634.20 | 110,598.15 | 111,702.34 |
| Independent upper | 2,718.11 | 110,682.05 | 111,786.25 |
| Upper with density | 2,727.50 | **110,691.45** | **111,795.64** |
| All kept join, upper density | 4,550.53 | 112,514.47 | 113,618.67 |

Use the density-adjusted independent upper
for planning. After a further sampling debit
of \(10^{-8}\), the scores are .5000875775814
and .5000877402646 for 1,660,976 and 1,678,004
jobs with 3,304,545 and 3,338,383 retry slots.
Both previous integer quotas miss the floor.
Keep every [proof, execution and replay allowance](gfn_doubled_order.md)
and the same unverified assumptions on supply,
conditional prime rates, witness index and
incidents. The totals outside screening are
107,963.944835 and 109,068.137837 years.

Versus the partial-band plans the nominal
saving is 2,069.16 years, 1.8350% or 1.01869×.
Stress saves 2,131.87, 1.8712% or 1.01907×.
Even charging every kept position a full join
saves a modeled 246.13 nominal years. A 1.9848%
primary price increase erases the planning gain.
The screen alone requires 418,582 raw positions
per second at the planning rate, with break-even
at 238,016 per second if all other prices hold.
No comparable device rate has been established
for this grid. Keep the partial-band reference
for measured comparisons pending device evidence.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_doubled_screen.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_bounded_join.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_confirm_bound.py
~~~

The three doubled runs including the initial
alias counting failure and two legacy checks
took 6.33 CPU / 6.87 wall seconds on one
low-priority M4 thread, peak RSS 77,053,952
bytes. The independent plan and arithmetic
checks used .984 CPU seconds and the mask,
sampling and pricing checks 1.04 CPU seconds.
No GPU or cloud compute.
