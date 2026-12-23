# Direction counts and angular observations

## Protocol · 2026-12-19

Fix three tests before running the arithmetic. The target
is the exact count of positive points of \(Q=4x^2+3y^2\)
for a supplied label or collection of labels. A collision
means two distinct positive points with the same key,
including two on the same label. Keep multiplicities.
No fitted predictor, training or holdout selection.

1. Test the [edge subtraction](prime_norm_fan.md)
   against direct lattice enumeration for all odd slopes
   modulo \(S=2^s,\ 2\le s\le10\). Check the determinant,
   content, signed slope count by layer, uniqueness and
   the inclusive endpoint test. Test the projection with
   both signs on every \(Z=31\bmod96,\ 0<Z<2^{15}\)
   for \(4\le s\le10\). Include \(Z=1183,7423\)
   separately. Compare the multiset with a direct positive
   coordinate loop and, at 31 modulo 96, the signed
   character count. Require counterexamples to retaining
   every ray, dropping even content, keeping just one
   sign and doubling the zero linear projection.
2. Test the [shared projection](prime_norm_fan_batch.md)
   on whole batches \(Z_0+4S^2h<S^3/16\) at
   \(s=6,8,10,12\). Use \(Z_0=31,127\) and reductions
   of \(Q(13,13),Q(43,3),Q(B+1,3B-1)\) for
   \(B=\sqrt S\). Check all indices against direct
   positive enumeration. Compare the lexicographic and
   edge assignments. For anonymous counts clip the
   progression at the lower, middle and upper index
   cuts and verify the canonical decision is constant.
   Exercise both signs, zero \(L\), even content and
   actual multi-output progressions. Charge every outer
   trial, projection and attempted reconstruction before
   rejection. Compare with the proven operation counts
   and original wheel supply.
3. On every [toy wheel](prime_norm_wheel.py) and slot
   join the first two full blocks. Check the character
   counts, two guard decisions and original coordinates.
   For \(T=4,16,64\) group by the raw anchor modulo
   \(8T\) and \(x/y\bmod T\). Count collisions before
   and after guards. Check the joint sign, the complete
   displacement identity and the effect of forbidding
   reflection or dropping the quadratic term. Check
   local displacement probabilities on all dyadic
   conics for \(w=5,7,9\) with target 31 or 127 and
   \(|u|,|v|<9\). At \(z=1,5,7,35,55,385\) test
   odd displacement averages and short box bounds by
   direct convolution of the conic with itself, using
   the same targets, \(T=4,16\), and side parameters
   \(U=2,8,32,128,512\).

Reject a count on one discrepancy. Give no physical
speed credit for merely reducing constants at cube-root
cost. Price a predictor allowed to specify angular classes
from the observed low bits, including adaptive empty
tests and possible large contents. Treat this as a
restriction on that class of predictors. A complete
algorithm has access to the full label. Preserve the
original guard and slope law and include proof and replay.

### Additional control after the first run

The initial 20 batches agreed on all 425 labels but
missed the required multiple-output control. Plant a
primitive positive direction \((1,1)\) with first point
\((S-3,1)\) at \(s=10,12\). Adding \((S,4S)\) gives
a second positive point on the same progression with
index 15 and norm \(64S^2-24S+39<X\). Check both
points and every other output by the original tests.
This is an exercise of an untested branch.

### Mixed cohort extension before its replay

In the [mixed batch](prime_norm_fan_mixed.md), choose a
shortest sup-norm direction for each affine lift. Use
the Gauss basis and both sums and differences. Check
against the complete small square for \(D\le128\).
Include axes, nonunit derivatives, negative offsets,
two clips on one line and empty rows. Compare the
entire point multiset with direct positive substitution
and the count at each label with the independent character
formula. Count row visits before clipping. On every toy
wheel with \(G\le110\), take the first passing anchor of
two joined blocks, all slots, \(h=\lceil w/2\rceil\)
and one higher. Verify every index in the batch and the
incompatibility of distinct slots at any included guard.
For extra boundary coverage take \(W=3,15,21,105\),
\(h=4,6\), starts 31 and 127 and 48 positions. Include
a shell starting near its upper radius by adding
\(192F^2\) to each start when \(W\le21\).

Check the bounds on classes, rows and points and price
two uses of the aggregate. First count every emitted
index in a single packed pass. Then give a selector a
free choice of a passing cohort and a contiguous interval
inside it, sampling a uniform label or uniform positive
point. Use the interval Brun–Titchmarsh bound, charge
the actual length and give point sampling a denominator
only where the discrepancy bound supplies one. Include
the number of paid primary and replay tests even with
free selection. No claim about a selector that ranks
individual positions inside the chosen set.

### A direction with an odd quotient in every class

Before a further replay, choose the shorter of the
two reduced basis vectors with odd quotient
\((ax_0+3by_1)/D\), even if the sup minimum has even
quotient. Test the conjecture that this works for every
class and makes the emitted index a permutation in the
row parameter modulo every power of two. Check all
mixed panels above. For every occupied clip, including
negative parameter endpoints, test all suffixes of
length 1, 3 and 5, rank counts, and the real indices of
the recovered points by direct substitution. Test the
unchanged shortest vector as a failure control. Compare
the number of visited rows. At physical scale bound the
total cost of longer directions and the change in the
distribution of row and clip identities after prescribing
any one suffix of up to 254,700 bits at minimum spacing.
Price the remaining address information and check
whether a uniform draw after this change can meet the
annual benchmark.

The first odd-quotient run matched all 55,440 suffix
checks but had no clip with two points of one prescribed
suffix. Add \(F=24,D=3,Z_0=31\), length 256. The point
\((1,3)\) has the vertical direction \((0,1)\) and
\(j(t)=48t^2+3t\), so \(t=0,2\) give distinct points
with even indices 0 and 198. Require a multiple hit
in this additional batch and replay the full panel.

### Stronger selection control before pricing

Allow arbitrary weighting of the new clipped rows after
choosing a suffix of length \(e\). Within each clip permit
one arbitrary subinterval of its matching progression,
sampled uniformly. Bound the mass assigned to any single
point by \(2^b/C_e\), where \(C_e\) counts all matching
points before selection. Transfer the split-prime sieve
to all rows, including zero projection and nonprimitive
directions. Test the per-draw ceilings for \(e+b\) at
most 0, 250,000 and 253,900, using sieve exponents
126,900, 2,400 and 500. Check whether even perfect
implementation and free selection can reach half odds
within five primaries. Charge the previous two proof
prices and compare with uniform interval selection.

## Results and reproduction

* The [signed and shared replay](prime_norm_fan.py)
  checked all 1,022 odd slopes. There were 254 double
  vertices, 454 wins for an even vector and 467 wins
  for the negative sign. The 2,408 single-label checks
  gave 2,233 point incidences, with 88 zero linear
  projections and 1,101 even winners. The projected
  loop made 6,288 square trials. In the 22 batches
  the two assignments agreed with direct enumeration
  at all 505 labels, with 250 positive points. There
  were 21,576 signed pair trials, 8,423 projections,
  518 reconstruction attempts, 301 occupied progressions
  before canonical choice, three with multiple outputs
  and 95 exact anonymous interval checks.
* The [angular replay](prime_norm_fan_angles.py)
  checked 44 slot panels with 49,936 labels and 57,044
  points, of which 28,200 passed the guards. At
  \(T=4,16,64\) the raw unordered collision counts were
  1,472,186, 92,276 and 5,956. After guards these were
  325,164, 20,936 and 1,538. Among 1,570,418 raw pairs
  across the overlapping observations, 38,213 were on
  the same label and 788,383 required simultaneous
  reflection. Changing only one sign or dropping the
  quadratic term failed on every pair. The small
  conics gave 1,056 positive and 2,400 impossible dyadic
  displacements, 386,354 ordered odd pairs, 120 box
  comparisons and 150,416 explicit odd congruence
  checks. These small collision rates are not estimates
  of the [physical bound](prime_norm_fan_angles.md).
* The [mixed replay and calendar](prime_norm_fan_mixed.py)
  gave 36 original, 28 additional and one planted
  panel. Both choices of direction matched every one
  of 1,557 points on 1,674 labels. The original 36
  panels contributed 76 points on 74 labels. Across
  137,328 coarse pairs, 45,120 shortest vectors had
  even quotient. The minimum and odd-quotient scans
  needed 15,717 and 22,992 row visits. The latter
  passed 60,648 suffix checks including 12 multiple
  hits and 183 clips starting at negative parameters.
  Both handled three rows with two clips. The
  [selection bounds](prime_norm_fan_permutation.md)
  use physical integer inequalities and the earlier
  outward rational price functions.

On Apple M4 run each script with this prefix, replacing
SCRIPT by its filename.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B SCRIPT
~~~

| Timed invocation in sequence | CPU seconds | Wall seconds |
| --- | ---: | ---: |
| Direction and dyadic batches, first coverage check | 1.02 | 1.08 |
| With two planted batches | 1.10 | 1.12 |
| Angular keys and displacement bounds | 2.61 | 2.72 |
| Mixed batch, minimum direction | 1.42 | 1.45 |
| First odd-quotient coverage check | 1.70 | 1.72 |
| With the vertical progression | 1.76 | 1.78 |
| Extended physical prices alone | .32 | .34 |
| Weight decomposition and refined prices | .33 | .40 |

The final two invocations used the same prefix with

~~~sh
-c 'from prime_norm_fan_mixed import physical; physical()'
-c 'from prime_norm_fan_mixed import weight_checks; weight_checks()'
~~~

in place of SCRIPT. Eight runs including the two
incomplete coverage checks used 10.26 CPU seconds,
10.61 summed wall seconds and 59,621,376 bytes peak
RSS. No GPU or cloud runs. None of these checks
uses a sampled prime rate to predict a physical one.

### Extension after independent review

Test an arbitrary nonnegative weighting on each clip by
decomposing its superlevel sets into intervals. Compare
the integrated number of intervals with the sum of
positive weight increments on every length-seven string
over \(0,1,2,3\), including both boundary jumps. Require
the weighted count on each of the seven singleton events
to agree with the interval decomposition. Check the
analytic prime ceiling at sieve exponent 452 for total
positive variation at most \(2^{-934}\). This level was
chosen after a floating-point comparison of exponents
449 through 459. Use outward rational arithmetic for
the final check. Also test the bounds for arbitrary
point weights with 17 bits of concentration on the
usual suffix range, and 14 bits at 254,963 prescribed
bits.

Also price the independent reviewer's smaller Mertens
cutoff \(2^{29}\), with at most \(2^{29}/29\) larger
prime divisors. Test loss 1.44, exponent 420 and total
positive variation \(2^{-870}\) after comparing the
seven nearby exponents 418 to 424 on the same formula.

All 16,384 strings and 86,016 integrated intervals
agreed exactly. The two outward prime caps were below
.129363 and .129379 respectively. Both arbitrary
point-weight comparisons passed. See the
[selection proof](prime_norm_fan_permutation.md).


