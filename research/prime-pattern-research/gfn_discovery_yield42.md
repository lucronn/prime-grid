# Absolute prime yield on the five-prime grid at reduced powers

## Protocol before labels · December 22, 2026

The [current budget](gfn_discovery_prefix42.md) moves by 951 T4-years
for a 1% reduction in prime probability. The [historical check](gfn_discovery_history.md#calibrating-the-expected-count)
has 2,533 positive reports. The normal approximation for two-sided
5% size and 80% power at rare independent probabilities requires
(1.960 + .842)² / δ² expected positives, about 3,141 for a 5% effect
and 78,500 for 1%. Those reports can resolve about 5.6%. Reusing a
positive at two screening depths counts once.

* Reconstruct the [previous core](gfn_core_rank.md#reduced-powers-with-exact-labels)
  and [shifted](gfn_tail_grid.md#two-held-out-tests-on-the-physical-bases-at-reduced-powers)
  panels from their generators. Use their archived certified counts
  and recompute survivor counts and expectations at 11 and 12 bits.
  Keep panels separate. Use no reserved powers or new axes from them.
* For fresh observations, use the 5,801,814 distinct canonical cells
  in the current 2,675 by 2,675 grid before the large-power sieve.
  Let C be the actual product of the row and column keys. Assign
  every occurrence of one five-set to the same split. In increasing
  combinatorial rank sum(binomial(a_j,j)), j=1 to 5 for ascending
  zero-based indices, generate a uint8 array of length binomial(58,5)
  using NumPy Generator(PCG64(202612220421)).integers(0,16).
  Take tags 0 and 1 for C²+1, tag 2 for C⁴+1. Keep all later tags
  and higher powers for independent hypotheses. Preserve the
  43-bit target outcomes. Estimate power before evaluating labels.
* Common screen depths 11, 12 and 14 bits. Use the 12-bit screen
  for the primary comparison. Report E = sum(exp(γ) b / log₂ N)
  and the finite progression control in each panel. For degree D
  the control replaces exp(γ) b ln 2 by K_D divided by the product
  of 1−D/q over q ≡ 1 mod 2D through 2^b, with K_D the Bateman–Horn
  constant for even bases. Bound the effect of replacing uniform
  bases by units at subsequent primes. Check the constants with
  an independent computation. No fitted parameters.
* Use observed / expected for both predictions and report the
  expected change between screens against actual survivor counts.
  On the new panels estimate finite-grid uncertainty by the
  linearized ratio variance for independent Bernoulli sampling of
  whole five-sets. Include an independent-label sensitivity and
  delete-one-multiplier checks. Flag a common discrepancy for
  replication only if both powers differ from the primary prediction
  and the finite control in the same direction by at least 5% with
  both 97.5% intervals excluding one. The other cuts are diagnostics.
  Compare the exact 14-bit survivor list to uniform subsampling
  of the 12-bit list at the same quota. Count missed primes and
  the observed lossless gain. All measured primes need certificates.
* Pin the panels and survival masks before classifying them. Use
  little-endian uint32 row-major cell indices in ascending order
  for each digest. Check every remaining candidate by a necessary
  Euler congruence or full predecessor certificate. Require a separate
  implementation to agree on each positive digest and screen.
  Report elapsed and CPU time and peak memory. Low-priority local
  single-threaded calculations only. Any result applies to reduced
  powers. Keep the full target price pending evidence of transfer.

### Before classification

Both implementations agreed on all eight [frozen masks](gfn_discovery_yield42.py).
The two 12-bit samples have 134,349 and 130,671 survivors, giving
9,059.13 and 4,405.55 expected positives. The approximate detectable
changes under independent labels are 2.84% and 4.15% at 5% size,
or 3.13% and 4.57% at 2.5% size per panel. These are planning
figures for each test in isolation. The chance that both pass the
entire discrepancy rule can be lower. Proceed with both panels.

## Results

The independent implementations agreed on **13,634 primes** in
1,091,061 small integers formed from the actual 159-bit bases.
At the 12-bit cut, the quadratic count was .033% above the
finite-progression prediction and the quartic count was 2.42%
above it. Both intervals include one. The preregistered 5%
discrepancy failed. The results leave the target prime probability
and the 95,750.49 T4-year projection conditional.

| Power | Raw cells | 11-bit survivors | 12-bit survivors | 14-bit survivors | Proved primes | 12-bit prediction | Finite control |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 726,813 | 146,665 | 134,349 | 115,275 | 9,093 | 9,059.13 | 9,089.96 |
| 4 | 364,248 | 142,722 | 130,671 | 112,416 | 4,541 | 4,405.55 | 4,433.73 |

| Power | Bits | Observed / simple | Observed / finite | 97.5% interval, finite |
| --- | ---: | ---: | ---: | ---: |
| 2 | 11 | 1.00304 | .99962 | .97834–1.02090 |
| 2 | 12 | 1.00374 | 1.00033 | .97910–1.02156 |
| 2 | 14 | 1.00271 | 1.00115 | .98002–1.02227 |
| 4 | 11 | 1.02951 | 1.02426 | .99149–1.05704 |
| 4 | 12 | 1.03075 | 1.02419 | .99148–1.05691 |
| 4 | 14 | 1.02697 | 1.02369 | .99110–1.05628 |

For a fixed finite grid and an independently included five-set g,
let Xg count its primes and Eg its total predicted count. For
R = sum Xg / sum Eg the estimated linearized variance is
(1−f) sum (Xg−R Eg)² / (sum Eg)² over sampled groups. This follows
from the Bernoulli inclusion variance f(1−f) and the 1/f expansion
of each sampled total. The two inclusion fractions are 1/8 and 1/16.
There were 70,283 and 44,990 groups with survivors at 12 bits.
The intervals use the normal quantile at .9875. They measure
uncertainty in estimating the corresponding reduced-power grid
totals from whole-group samples. Transferring across degrees
would require further assumptions.

At 12 bits the simple ratios had group intervals [.98244, 1.02504]
and [.99782, 1.06367]. The independent-label sensitivity uses
sqrt(sum p(1−p)) / sum p and gives [.98100, 1.02648] and
[.99755, 1.06394]. Deleting any one of the 61 multipliers gives
simple ratios in [1.00084, 1.00709] and [1.02637, 1.03628].

### Exact effect of deeper screening

Both extra screens retained every proved prime. The 12→14-bit
extensions removed 19,074 and 18,255 jobs. The measured per-job
prime yield rose by 16.5465% and 16.2388%. Complete-period
predictions for uniform bases are 16.4521% and 16.2958%.
Uniform subsampling at the same quotas would retain 7,802.03
and 3,906.61 primes in expectation, missing 1,290.97 and 634.39.
This motivates a [fixed-queue cost comparison](gfn_discovery_compact42.md)
that preserves every prime through the screen. A ratio of counts
does not price the screen.

### Independent proof

The [main pass](gfn_discovery_yield42.py) joined row powers against
negative inverse column powers. For the 227,691 survivors of the
deepest cut it used the [full predecessor proof](gfn_core_rank.md#reduced-powers-with-exact-labels).
Every N is 5 mod 12. Each failure of the base-three Euler check
certifies compositeness. For every prime r in C, the proof for
a positive verifies a witness with a^(N−1) ≡ 1 mod N and
gcd(a^((N−1)/r)−1, N) = 1.

The [independent audit](gfn_discovery_yield42_check.py) rebuilt the
combinatorial indices by insertion ranks. It used a whole-number
gcd with each band product, Euler at base two and Pocklington with
the three column primes. For their product x it checked x^(2D) > N
on every positive. The witnesses imply x^D divides p−1 for every
prime divisor p of N, forcing p > sqrt(N). Both sets of positive
indices matched byte for byte by their SHA-256 digests, in degree
order.

~~~text
2ce73edb1ec030ecdf3c79bf4883467c8016173e0ac8de4d82e184b3021fb596
961f498effa6142a9807947d231c807a7922f5deef4b09018e4380b137fcdc01
~~~

### Previously verified panels

These are reconstructed denominators with the original certified
positive totals. Each pair of columns uses the same positives.

| Grid | Power | Primes | Expected at 11 / 12 | Ratio at 11 / 12 | Finite ratio at 11 / 12 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Core | 4 | 29,986 | 30,132.95 / 30,088.33 | .99512 / .99660 | .99006 / .99026 |
| Core | 8 | 12,649 | 12,481.11 / 12,517.00 | 1.01345 / 1.01055 | 1.00518 / 1.00429 |
| Shifted | 4 | 5,235 | 5,233.26 / 5,237.75 | 1.00033 / .99947 | .99524 / .99312 |
| Shifted | 8 | 5,507 | 5,424.04 / 5,430.38 | 1.01529 / 1.01411 | 1.00701 / 1.00783 |
| Shifted | 16 | 4,399 | 4,332.02 / 4,346.34 | 1.01546 / 1.01212 | 1.01318 / 1.01235 |

## Finite progression control

Put m = 2D. For an odd prime q there are D roots precisely when
q ≡ 1 mod m and zero otherwise. Even bases remove the local
obstruction at 2. Divide the even-base Bateman–Horn prediction
K_D / ln N by the product of the local survival fractions through
the screen. This is a calibration for complete periods under
the conjectured asymptotic. The five-prime grid is sparse. At
each cut the calculation uses each observed survivor's own log
height D log₂ C. The omitted log₂(1+C^(−D)) is below 2⁻³¹⁵ on
the fresh panels and below 2⁻¹⁵⁷ on the historical panels.

For the odd units modulo m let L be the product of L(1,χ) over
nonprincipal characters. If f is the order of q modulo m, the
Euler product over all characters at q equals (1−q^(−f))^(−D/f).
Thus K_D is 2/L times the product over odd q of

    (1 − D/q × 1[f=1]) × (1 − q^(−f))^(−D/f).

For w(a) = −digamma(a/m)/m, the matrix with entries w(a/b)
on the units has nonprincipal eigenvalues L(1,χ), up to
permutation. Subtracting the mean of w and adding 1/D to
every entry sets its principal eigenvalue to one. The resulting
determinant gives L. A separate character sum agreed with all
four computed partial constants to better than 10⁻¹¹.

With P = 2²⁰, bound the absolute omitted log per prime by
D²/[2q(q−D)] for f=1 and D/[2q(q−D)] for f≥2 by expanding
the logarithms. Sum over integers 1 mod 2D for the first,
all odds for the second, using the first term plus an integral
of q⁻². The omitted log is bounded by

    [D²(1+P/(2D)) + D(1+P/2)] / [2P(P−D)].

| D | K through P | Log tail in ppm, upper | Correction to simple at 12 bits | Unit sensitivity |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 2.745626926 | .954 | 1.0034033 | 1.0033772 |
| 4 | 5.357927758 | 1.908 | 1.0063969 | 1.0063709 |
| 8 | 4.185588800 | 3.815 | 1.0062320 | 1.0062060 |
| 16 | 7.342867084 | 7.630 | .9997695 | .9997435 |

Replacing uniform bases by uniform nonzero residues beyond the
cut multiplies the prediction by the product of
1−D/[(q−1)(q−D)] over later progression primes. The remaining
log after P is at most −log(1−D/P)/(2D) < .477 ppm by the
integral bound on D/[2Dk(2Dk−D)] for q = 2Dk+1, starting at
P/(2D) since P+1 is divisible by 17. On a fresh
base its five known large prime components can change this
unit comparison by at most 5D/(810024961−1−D) in log.

For D = 2²¹ use the [cyclotomic tail](polynomial.md#conditional-bound)
with discriminant D^D and no exceptional odd primes, and the
rational Mertens remainder up to infinity. Under GRH for the
rational and cyclotomic fields the absolute log difference
from the simple normalization at 82 bits is at most
1.868223 × 10⁻⁵. The envelope decreases beyond that cutoff.
The corresponding complete-period correction has magnitude
below 18.683 parts per million at the intended depth. This
bound concerns the normalization only. The prime count law,
the individual rows and the price-ordered selection require
separate evidence.

## Reproduction

Use the [offline Python environment](gfn_discovery_prefix42.md#reproduction).
The first mask and historical run used 4.13 M4 CPU seconds. The
first fresh label pass including preparation used 14.55 CPU
seconds. The final replay of both modes took 14.35 wall seconds,
14.28 CPU seconds and 251,002,880 peak bytes. The independent
mask run used 4.18 CPU seconds. Its full replay took 12.81 wall
seconds, 12.52 CPU seconds and 134,266,880 peak bytes. The
character calculation used .15 CPU seconds. Zero GPU or Colab use.

~~~sh
python -B gfn_discovery_yield42.py --historical --labels
python -B gfn_discovery_yield42_check.py --labels
~~~
