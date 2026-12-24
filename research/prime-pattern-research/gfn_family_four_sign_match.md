# Does the quadratic family beat a scalar fourth power?

## Protocol · December 23, 2026

The first [connected test](gfn_family_four_sign_resident.md)
reduced isolated M4 step time by about 60% by keeping
field images between steps. Apply the same implementation
to the [scalar fourth powers](gfn_family_four_even.md)
before pricing a family change. Use $C=4z^4$, $N=2^{21}$
and the same eleven fields, degree-eight terminals,
midpoints and carry. Specialize the scalar arm to remove
both W products, the second dot row, weighted parity
and deferred scaling. Require exact agreement with a
full two-row reference at small lengths.

* Freeze three signed cases, one of each k. For k = 0
  take the first sign from the two fixed unweighted
  examples that reaches 38 bits. Use the two
  [target inputs](gfn_family_four_sign_packed.md)
  for k = 1,2. For each H use the old even axes. From
  the two adjacent right-axis choices per left coordinate
  around $H/\sqrt2$, select the admissible 38-bit
  survivor with smallest $|2z^2-H^2|$, breaking ties by
  z. Check size, field guard, primitive odd part and
  direct powers. Keep subsequent outcomes closed.
* Check all short cases independently. At lengths 32,768
  and 2,097,152 compare isolated connected pairs of steps
  on known fractions with bits 1 then 0. Warm and verify
  both states of each path before timing. Compare six
  alternating pairs at reduced length and two at target
  length. Check each timed final state against the warm
  result, including parity. Exclude setup, entry and
  exit for this long-chain sensitivity. Reverse the order
  for confirmation. Use one low-priority M4 thread.
* In the [existing sensitivity](gfn_family_four_sign_rotate.md)
  model, mix the three ratios with weights proportional
  to 573,944, 767,536 and 181,232. The same modeled
  probability advantage allows 1.17645% relative premium
  before extra costs. Require both CPU and elapsed prices
  to fit this threshold on both runs to retain this
  specific host family substitution. Also report the
  per-test yield multiple required against the control.
  Do not replace the GPU campaign estimate with host timings.

## Initial result

The older scalar family benefits from the same
[field representation](gfn_family_four_sign_resident.md).
The first full-length comparison priced the signed family
.3993% above the scalar control on CPU and .5031% above
it on elapsed time. Under the assumed depth benefit,
that would save .7681% and .6655% of modeled step work.
The sign of such small differences needs a reversed run.

### Matching and checks

Compare the leading size $(H^2)^m$ with $(2z^2)^m$ at
$m=2^{22}$. For each left coordinate the two neighboring
right coordinates bracket the target when both exist.
Check only those choices against the published bounds,
the odd-part exponent condition and the 1,247 progression
primes below $2^{38}$. The error column is
$|2z^2-H^2|/H^2$. The search is restricted to the frozen
neighbors, even when they fail a check.

| k | (x,y), $S/W$ | Scalar axes | z | Scalar digits | Error |
| ---: | --- | --- | ---: | ---: | ---: |
| 0 | (928746,8019), −1 | 813428 × 749713 | 609837546164 | 100,124,154 | 1.12134e−8 |
| 1 | (916592,57287), −1 | 805012 × 732199 | 589428981388 | 100,000,148 | 2.79712e−6 |
| 2 | (922270,92227), +1 | 805003 × 732199 | 589422391597 | 100,000,107 | 2.81603e−6 |

The [C++ comparison](gfn_family_four_sign_match.cpp)
sets the scalar radix to $4z^4$ with zero radical
coefficient. At each of 64, 128 and 256 words it runs
the direct convolution and midpoint checks on both
families. The general two-row code and its scalar
specialization also agree on the scalar field images
and parity after each step. All nine cases passed in
each build. Each longer arm starts with a verified
two-step walk from the same rational value in its own
quotient. Timed outputs must match that arm's verified
final images and parity. The moduli differ between arms.

### Step prices

The target times are totals over two timed visits,
each of two steps. At 32,768 words there were six visits.
Each visit gets a fresh plan. Setup, entry, exit and
certificates are outside the clock for both arms.

| k | Scalar CPU s | Signed CPU s | CPU ratio | Wall ratio |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1.384273 | 1.399097 | 1.010709 | 1.010904 |
| 1 | 1.452427 | 1.450089 | .998390 | 1.000436 |
| 2 | 1.392930 | 1.401918 | 1.006453 | 1.005889 |

Use the [38-bit stock](gfn_family_four_sign_window.md)
of 1,298,928, 1,737,056 and 1,736,728 at the three
weights. Projecting $38/86$ retention per group and
rounding down gives 573,944, 767,536 and 767,391.
Taking the lowest k first leaves 181,232 jobs at k = 2.
For a common scalar price take the quota-weighted mean
r of the three matched ratios. For each clock the
proxy work ratio is $1522712r/1540626$.

| Words | r CPU | r wall | Work CPU | Work wall |
| ---: | ---: | ---: | ---: | ---: |
| 32,768 | 1.010443 | 1.010627 | .998694 | .998875 |
| 2,097,152 | 1.003993 | 1.005031 | .992319 | .993345 |

Two sensitivities use the target rows. Dividing the
quota-weighted time sums gives 1.003859 CPU and 1.004895
wall. Using the proportions of the entire 38-bit stock
as weights on the ratios gives 1.004677 and 1.005269.
These alternatives are descriptive. The protocol uses
the common price and lowest k first.

Under independent trials put $p(B)=1-2^{-1/B}$.
The yield needed to break even, relative to the assumed
86-bit yield, is

$$
\frac{p(\lfloor1540626/r\rfloor)}
{(86/85)p(1540626)}.
$$

The first target run requires .992319 CPU and .993345
wall of that assumed yield. The driver prints $85r/86$,
the continuous approximation. A small drop in actual
yield could erase this margin. There is one geometry
per weight, a single bit pattern and no price here for
the deeper screen, proof, checkpointing, recovery or
independent verification. A reliable device estimate
would need all of them.

Use the [one-thread host environment](gfn_family_four_sign_host.md#reproduction)
with the [Python driver](gfn_family_four_sign_match.py).

~~~sh
probe gfn_family_four_sign_match.py
probe gfn_family_four_sign_match.py --reverse
~~~

The first run used 37.44 CPU / 38.14 wall seconds with
664,551,424 bytes peak RSS, including builds and checks.

## Reversed comparison

Both builds passed all nine short cases again. All
longer repeats agreed with their verified endpoints.
At target length the signed / scalar CPU ratios were
.991379, .992585 and 1.004836 for k = 0, 1 and 2.
The elapsed ratios were .982650, .993423 and 1.020057.

| Words | r CPU | r wall | Work CPU | Work wall |
| ---: | ---: | ---: | ---: | ---: |
| 32,768 | 1.012675 | 1.012380 | 1.000900 | 1.000608 |
| 2,097,152 | .993589 | .992533 | .982035 | .980992 |

At target length the ratio of quota-weighted time
sums was .993595 CPU and .992527 wall. Weighting by
the entire 38-bit stock gives .996715 and 1.000183.
Relative to the assumed deeper yield, the discrete
break-even multiples are .982035 and .980992 for the
predeclared mix. The target price passed the 1.17645%
allowance in both orders. The measured CPU premium
moved from +.39930% to −.64114% and elapsed from
+.50308% to −.74674%. At 32,768 the reversed run
exceeded the price allowance on both clocks.

**Decision.** The family substitution missed the
two-length repeatability criterion. Keep the common
field optimization. A family advantage needs stable
prices on longer walks and evidence for the yield
assumption. The modeled 85-to-86-bit exercise uses a
different depth and job count from the
[conditional GPU campaign](gfn_family_intervals.md).

The reversed run used 43.12 CPU / 43.97 wall seconds
and 666,566,656 bytes peak RSS.
