# A fourth-power family with two factors of two in the radix

## Protocol before opening any screening outcomes · December 23, 2026

Test \(P=C^N+1,\ C=4z^4,\ z=xy,\ N=2^{21}\).
A geometry pilot with 2,500 values on each axis predicted
5,916,207 distinct z with 214 prime inputs. Take x in
[805000,838956] and y in [732181,763064]. Keep odd composites
coprime to three, order by largest prime factor and then by
value, take 2,500 on each side and restore ascending order.
Enforce the [rotated radix](gfn_discovery_rotated_emit.py)
limits including the full field product. Deduplicate and leave
out every z that is a perfect power. The current grid and old
fourth powers have different odd-factor or two-adic valuations.
Use only this new pool. Do not open the reserved cuts or purchase
compute. One low-priority M4 CPU thread per run.

Compared with the [incumbent](gfn_family_intervals.md), the
progression of possible divisors has four times the spacing.
Compared with the [prior fourth powers](gfn_family_fourth.md)
the plain suffix has 4,194,303 steps instead of at least
33,554,431, and the axes have fewer seed primes. The opportunity
is about two percent at equal prices per screening window and
per arithmetic step. The [compiled comparison](gfn_fourth_link.md)
had 1.967854% extra encoded spacing on the analogous arithmetic.
The sign of two in the strike condition and the missing aligned
fields could remove the gain.

* Verify the divisor progression and the change of sign. Check
  the full 32-bit screen by two implementations with direct
  powering controls, including the discarded progression. Count
  distinct primitive z, valid heights and all first survivors.
  Test the earlier sign rule omitting the twist as a control.
* Conditional on the actual signs and independent uniform
  higher coordinates, estimate stock at 85 bits. Use two
  independent harmonic samples of 2^20 proposals with seeds
  20261223911 and 20261223912. Pick bands 8 through 60 uniformly,
  then t uniform in the chosen band, accept with probability
  2^band/t. On a probable prime 1+2^24 t pick one live z
  uniformly. Use compatibility via the quadratic character
  and the fourth-power test of two, and check by direct powers.
  Bound each mean with a Chernoff exponent of 27. Require both
  floors above 1,670,000, and at most 500 jobs of expected
  shortfall after allowing for dependence via all two-row minors.
  Price the ceiling of the larger shortfall. If the gates fail,
  report the capacity at the permitted debit and stop the positive
  comparison. A model of stock is separate from observed inventory.
* Price a common 442,688,211,600 windows and the first whole
  window reaching every sixteenth of a bit from 82 through 85.
  Each covers 2^22 t values. Use the incumbent incident and
  checkpoint model, including a conservative tail debit from
  the minors. Match .500089126765061 nominal delivery or the
  larger existing score, with .99 and .95 yield sensitivity.
  Keep the actual verification and independent replay allowances,
  proof of primality, setup, reserves, worst eligible primary
  list and full retries. Cross-check costs and adjacent quotas.
  Price late work at 1, 1.5 and 2 times the incumbent charge and
  test the loss of 1% yield on this family alone. Find the mixed
  rate to tie and challenge using the compiled spacing premium.
  Accept a device-time reduction only after matched measurements
  and validation of the supply, proof and yield assumptions.

## Screen check before any new benchmark

The nominal cost replay gave 91,493.534 conditional T4-years.
At the [compiled spacing ratio](gfn_fourth_link.md) on eligible
mixed steps, the late screen and batch charges at the same depth
can rise by 21.42555% before eliminating the modeled gain.

Build a split product graph for both axes. Use one batch inverse
of the left powers checked by multiplication. For q = 1 + 2^24 t
the inverse of a product of 4N-th powers equals its (2t−1)-st
power when q is prime. Require every seed below the small-prime
mask cutoff and reject any inconsistency. Scale the right axis
by (4m)^N with m=5 for synthetic controls. Use the existing
six-product comparison and require explicit full confirmation
of every candidate match. Include the cost of reporting all
presentations, even duplicates, with no favorable ownership mask.

Compare to the incumbent on all 16 windows per panel from
windows(0) and windows(1), in the prescribed order then the
reverse on each input. Use the same t for both algorithms, four
times the physical divisor range on the new side. Include mask,
Euler, seed generation, lookup, confirmation and sorting on one
low-priority CPU thread. Precede timing by an untimed correctness
check with undefined-behavior instrumentation and one warmup
per arm. Verify all gate digests and a complete sampled key vector
per window. Include an extra shallow synthetic panel at t=2^20,
with a full exact hit comparison. Keep all new high positions on
the synthetic multiplier. Reject on a missed positive or a false
reported hit. Report both clocks per panel, the worse panel and
worst width CPU ratios. Price the worse panel only as a relative
cost sensitivity against both mixed rates. A direct device test
needs a parallel schedule and independent timing.

## Decision

The new family saves 36,194 full candidate tests in the equal-rate
projection. The two cost checks together erase that gain. Retain
**93,490.705158 conditional T4-years** at 0.500089126765061
modeled discovery and proof probability. The observed host ratio
is for screening only. Device costs and prime yields still need
matched measurements.

## Why the divisor progression works

An odd prime divisor q gives C order \(2N\), so 8 divides
\(q-1\) and two has a square root. In that field
\(C=(\sqrt2 z)^4\), whence \(8N\mid q-1\). Conversely
multiplication by that square root permutes the residues, so
at each such q there are \(4N\) roots in z. The candidates
are odd. For \(d=4N\), let ζ be a primitive \(2d\)-th root of
unity and \(\alpha=\zeta/\sqrt2\). Then \(2\alpha^2=\zeta^2\)
generates a field containing √2 since \(8\mid d\). Thus α
generates the whole field of ζ and has degree d. This proves
irreducibility of \(2^{2N}X^{4N}+1\). The exponent of two in
C also rules out a common odd power in C.

Raising the required congruence to \(t=(q-1)/(8N)\) yields
\[
 (z/q)\,2^{(q-1)/4}=(-1)^t\pmod q.
\]
Dropping the power of two misses 544,713 of the 908,173
distinct (z,q) strikes at the first cut. One z may have several
divisors. All 72 excluded primes among the 96 old progression
primes below \(2^{32}\) gave zero hits, as predicted.

## Inventory and independence checks

The [ordered product scan](gfn_family_four_twist.py) and the
[heap merge](gfn_family_four_twist_check.py) agreed on all
5,916,207 distinct products from 6,250,000 presentations.
Of these, 45 exceed the rotated-field bound \(5450C^2\le Q\),
and 100 further perfect powers fall outside the stock model.
The 24 admitted primes remove 850,463 of the remaining
5,916,062, leaving **5,065,599**. The two sorted little-endian
64-bit lists have SHA-256
350ee6f0f8bfd4e5960e7efb10056f13fd7e057531ba0b071b7063b4a43ef79a.
The second implementation used a reversed join and direct
powering for all 959,544 original pair hits plus 240,000 probes.
Live z range from 589,417,561,579 to 640,079,221,691. Interval
logs give 100,000,077 through 100,300,479 decimal digits.

At each higher q fix the two-part and quadratic signs.
Model the remaining generator coordinates of odd input primes
as uniform modulo t, independently across primes and q. For a
compatible z this gives an affine equation modulo t with
coefficient vector the valuations of z. Primitivity gives
probability \(1/t\). For separate primitive vectors the gcd
Δ of their two-row minors is positive and at most \(16^2\).
Indeed the entries are nonnegative and at most 16, and proportional
primitive vectors would coincide. The two Smith factors are 1
and Δ. A pair's excess joint survival is therefore at most
\((\gcd(t,\Delta)-1)/t^2\). Sum across q by telescoping products.

For \(e\mid\Delta,\ e>1\), a Bézout combination of the first
row v giving one shows that the second row is \(jv\bmod e\)
with j a unit. At most \(\min(\varphi(e),16)\) multipliers
occur. Take a coordinate a nonzero mod e and put \(g=\gcd(a,e)\).
Its image is a positive multiple of g at most 16, each allowing
at most g preimages. For each j, z′ has fixed e-free part, hence
is that part times \(m^e\) with m coprime to six. The script
bounds m by both the absolute upper limit and the length of the
allowed root interval, subtracting the original z once overall.
Expand the gcd excess in totients. Sum reciprocal squares
over admitted t divisible by e from 256 to 32,767, rounding up
to units of \(10^{-18}\), then add \(1/[e(32768-e)]\).
The ordered excess per live cell is at most 2.575323, with
another 1/4 on the diagonal.

| Seed | Probable primes | Compatible H | Upper U | Mean floor at 85 bits | Expected shortage bound |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20261223911 | 38,192 | 19,087 | 20,121 | 1,824,805 | 23.113 |
| 20261223912 | 38,216 | 19,201 | 20,238 | 1,814,003 | 24.847 |

Every t has proposal and acceptance mass \(1/(53t)\).
Each U is the first integer above H with
\(U-H-H\log(U/H)\ge27\). The two error bounds total at most
\(2e^{-27}\) within the sampling debit. Probable prime false
positives only increase the exposure bound. Jensen gives the
mean floor from live count times
\(\exp(-53U\cdot256/(2^{20}\cdot255))\). For demand J up to
1,670,000, expected shortage is at most variance divided by
\(4(\mu-J)\). Charge 25. The second sign check also found
9,388 missed and 9,486 false compatibilities with the old sign.
These are **conditional** stock computations. The [field estimate](gfn_family_square_sign.md)
at \(D=4N,\ U=\sqrt2 z\) gives an 84.82006 ppm log-product
error bound at common windows under field GRH. A primitive z
has some odd valuation at an odd prime, supplying the quadratic
extension. None of these arguments measures actual deep yield.

## Proof and pricing

Use the [order proof](gfn_order_remainders.md) for \(M=C^N\).
Take the least power \(w_p\ge2^{37}\) for each distinct odd
prime dividing z, and \(W=\prod w_p\). At most nine occur,
\(W\mid z^{16}\), \(W<2^{373}\), and \(\prod(w_p/p)<2^{333}\).
Require \(H=3^{M/(2W)}\) to satisfy \(H^W=-1\bmod(M+1)\)
and \(H^{W/w_p}\ne-1\) for every p. The sign forces the full
two-part \(2^{2N}\) in the order at each prime divisor, and
the sides bound the global order index by the displayed product.
It is below both the square of the two-part and the square
root of M+1. At a prime the sign follows from \(M+1=5\bmod12\).
A side failure after a sign pass is inconclusive. Reduced tests
using stricter full order rejected 1,870 composites, accepted
111 primes and left 17 primes inconclusive. Seventeen real
radices passed 272 connected short-ring squares and 306
checkpoint pairs.

The [price replay](gfn_family_four_twist_cost.py) uses the
[square tariff](gfn_family_square_cost.md), with 1,239 terminal
squares and products, 17 calls of each type, 32.214769 seconds
per copy and three copies. Charge 164 independent replays of
2,916,162.414918 seconds each, 41 protected recoveries, 12,000
terminal retries and 100 audit years. Retain eight setup days,
the 5,675-key early reserve, 1.05 retry premium, 13 recovery
checkpoints and .0030142203 debit. The residual dependence
debit becomes \(256/(2^{22}w-1)\) for w screening windows.
The assumed per-job rate is \(5.345470278820122\cdot10^{-9}\)
times depth in bits times relative yield.

The 1,237 sorted groups of at most 4,096 live z give 62 classes.
Round each upper length up in units of 16,384 and clip at the
global maximum. The full range is 332,192,689 to 333,190,937
steps, with the last 4,194,303 plain. For b guaranteed whole
spans charge the lower rates only on \((b-4)1,047,024\) mixed
and \(3\cdot1,048,234\) plain steps. The respective rates are
5.269105334318 and 5.350468649520 ms, with 5.451383687508 and
5.423939039535 ms elsewhere. Reorder by worst feasible cost,
check by removing the cheapest classes and verify the adjacent
delivery scores. An independent decimal and rational replay
agreed at 84 and 84.625 bits.

| Relative late charge | Mixed multiplier | Bits | Jobs | Conditional T4-years |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 84.625 | 1,546,119 | 91,493.534 |
| 1.5 | 1 | 84.0625 | 1,556,465 | 92,118.039 |
| 2 | 1 | 83.625 | 1,564,608 | 92,566.024 |
| 1 | 1.01967854 | 84.625 | 1,546,119 | 93,158.363 |
| 1.6056234 | 1 | 83.9375 | 1,558,783 | 92,223.469 |
| 1.6056234 | 1.01967854 | 84 | 1,557,623 | 93,901.862 |

At equal rates the selected point has 423,919,683,755 windows,
3,080,109 retry grants and adjacent scores .5000889806161317
and .5000892053812054. Against 1,582,313 incumbent jobs, that
is a **2.1362% modeled saving**, or 1.02183×. Common windows
cost 91,496.017. The same menu at relative yields .99 and .95
costs 92,399.638 and 96,213.885. At .95, eight depths exceed
the job cap. A 1% yield loss on this family alone together
with the static arithmetic premium gives 94,081.284 at the
original nominal depth, even at incumbent screening prices.

## Measured host screen

The [driver](gfn_family_four_twist_host.py) built a 72,424-byte
graph from 214 seed primes, 1,209 internal products and 474
transformed operands. The [serial benchmark](gfn_family_four_twist_host.cpp)
raises each seed's eighth power by 20 squares, inverts the first
195 in one batch and tests \(x^{-4N}=-(20)^N y^{4N}\) on synthetic
5C. It checks the inverse, uses general Euler arithmetic above
84 bits, and confirms every tag match. A failed batch inverse
stops the check. A parallel implementation would need replay
before accepting its output.

The shallow test had 552 passes, 419 confirmations and 407
verified pair hits. Across 32 high windows of 8,192 positions
the incumbent and new graph had 9,814 and 9,542 passes and 136
and 170 confirmations, all negative. All sampled keys, digests
and direct powers agreed. Instrumented checks passed.

| Panel | Incumbent CPU s | New CPU s | CPU ratio | Wall ratio |
| --- | ---: | ---: | ---: | ---: |
| First | .402795 | .636903 | 1.58121 | 1.58126 |
| Second | .405488 | .651061 | 1.60562 | 1.60509 |
| Pooled | .808283 | 1.287964 | 1.59346 | 1.59322 |

The new screen covers four times the physical divisor range per
window. The worst width ratio was 1.72979 at 76 incumbent bits.
The worse panel ratio reprices both late charges as a sensitivity.
At that ratio a mixed arithmetic penalty of 1.48572% exhausts
the saving after reselection. Conversely the [static spacing](gfn_fourth_link.md)
premium allows a late ratio of only 1.23682 at the best depth.
Neither proxy measures device elapsed time. The next useful
test is to cut seed or correction work enough to cross these
thresholds before a matched device trial.

## Reproduction

In the [offline environment](gfn_discovery_prefix42.md#reproduction)
with Python 3.12, gmpy2 2.3.2, python-flint 0.9.0, NumPy 2.5.5
and clang++, run these checks separately with assertions enabled.

~~~sh
python -B gfn_family_four_twist.py
python -B gfn_family_four_twist_check.py
python -B gfn_family_four_twist_host.py
python -B gfn_family_four_twist_cost.py
~~~

On one low-priority M4 thread the respective CPU times were
2.75, 8.28, 8.62 including compilation, and 6.60 seconds.
Wall times were 2.79, 8.37, 9.34 and 6.77 seconds. Peak resident
sizes were 234,340,352, 91,619,328, 162,545,664 and 240,959,488
bytes. The independent price spot check used another 2.55 CPU
seconds. Pilots and repeats were additional. No GPU, Colab or
reserved labels were used.
