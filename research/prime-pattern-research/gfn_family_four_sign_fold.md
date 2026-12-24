# Absorbing the unit into the inverse transform

## Protocol · December 23, 2026

The [weighted grid](gfn_family_four_sign_units.md) needs
the raw square multiplied by $(S-1)^k$, with the two
choices of S and $k=1,2$. In a degree-eight terminal
this is one known scalar per channel. Test whether the
inverse butterfly can absorb that scalar into its existing
multiplication. Pass the unscaled sum on until the last
four constant subtrees. This predicts **32 extra field
multiplications** per inverse, independent of length,
in exchange for different constants and data access.

* Check both signs and both weights on all eleven fields.
  Use powers of two from 64 through 16,384 words and a
  target-size input of 2,097,152 words. Use arbitrary
  terminal data. Independently check the unweighted inverse
  by the transform formula at short lengths. Verify every
  weighted output against signed rotations after the
  ordinary inverse. Count the remaining multiplications
  and the bytes of precomputed constants. Check bounds
  under undefined-behavior instrumentation on short cases.
* Compare the deferred version, a fused first-stage
  scaling that already absorbs the high child, and the
  ordinary inverse. Use the first and last fields in the
  host list with both weights and orientations. Warm all
  arms. At target length time all six orders in each
  case, excluding setup, copying and output checks.
  Include normalization. Compare pooled CPU and wall
  clocks and individual cases. Require both clocks to
  favor deferral over first-stage scaling for timing
  credit on the inverse. Compare the premium over the
  ordinary inverse to the 1.17645% full-job margin,
  reporting the implied maximum fraction of the price
  spent on the inverse if all other costs were equal.
* One low-priority M4 thread, no accelerator. This tests
  one transform in isolation. No target primality powers,
  additional screens or forecast credit.

## Control refinement before the second timing

The first program gave CPU ratio .878149 relative to
immediate scaling, and 1.013456 relative to plain.
It indexed the weight by a division per first-stage
group and computed the low product in a second loop.
Challenge this comparison by using the same specialized
first stage for all three arms, hoisting the weight over
each quarter and computing both outputs in one loop.
Rerun the full check. Use the strengthened control for
the decision.

## Result

The [strengthened comparison](gfn_family_four_sign_fold.py)
gave **3.9471% less CPU time** for the weighted inverse
with a deferred scale, a 1.04109× speedup over applying
the scale at the first stage. The same inverse cost
**1.1135% more** than the ordinary unweighted one.
The optimization pays for much of the arithmetic needed
to extend the candidate grid. The experiment prices one
inverse alone.

## Why only 32 extra multiplications remain

Let $n=2^{21}$, $d=8$ and $m=n/d$ in this note. Here m
counts terminals. Put $Y=J^d$, so $Y^m=-1$. The weights
in the two projections are $(\pm W-1)^k$ where
$W=Y^{m/4}-Y^{3m/4}$. The sign in the [C++ code](gfn_family_four_sign_fold.cpp)
is the coefficient of W, equal to $-\sigma$ in the
[sign convention](gfn_family_four_sign_units.md).
Each field supports a root g of order $2m$. At the
terminals $Y=g^{2t+1}$ in bit-reversed t order,
the odd exponents modulo eight are 1, 5, 3, 7 in
four consecutive quarters. For $z=g^{m/4}$ the values
of W are $h,-h,-h,h$ with $h=z-z^3$ and $h^2=2$.

Within each quarter the same weight u applies to
every lane. A butterfly with signed mirror constant w
would send two scaled inputs to

$$
u(a+b),\qquad (uw)(b-a).
$$

Put $uw$ in the multiplication already used for the
difference. Leave the sum unscaled. Initially all
eight lanes of each terminal need u. Inductively,
after combining any two adjacent subtrees of the
same quarter, only the first eight lanes of their
sum child still need u. All other lanes already
have their scale. When four subtrees remain, pay
four times eight products on those lanes before
the quarters mix. After that use the ordinary
butterflies and normalization.

The immediate arm also folds the high product into
w. It scales every first-stage sum, adding 1,048,576
products. Deferral reduces that count by a factor
of **32,768**. The ordinary inverse still has 18
stages with 1,048,576 butterfly products per stage
and 2,097,152 normalization products. The deferred
table has $m-4$ adjusted mirror constants and four
weights, at eight bytes each. This adds **2 MiB per
field and weight plan** over the ordinary table.
Common normalization can also be absorbed elsewhere
in an integrated pipeline. These times include the
same explicit normalization in all arms.

## Verification

The optimized check covered 440 input cases and
187,427,328 weighted output words. Both arms matched
signed rotations applied after the ordinary inverse.
Direct polynomial evaluation checked that the ordinary
inverse returns the input terminals at lengths through
512. The short instrumented run covered 396 cases
and 2,877,952 weighted words. A separate inverse-matrix
calculation on one-lane basis vectors agreed on 239,360
coefficient comparisons at 8, 16, 32 and 64 terminals,
with 4,576 checks of subtree boundaries through the
target length. The target comparison covers all
eleven fields and both weights at both signs.

## Timing at 2,097,152 words

Each row pools six execution orders on one low-priority
M4 thread. All outputs were checked after timing.
P denotes the ordinary inverse, I the immediate
scale and D the deferred scale.

| Prime field | Sign of W | k | CPU D/I | CPU D/P | Wall D/I | Wall D/P |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1085276161 | + | 1 | .963134 | 1.017717 | .963598 | 1.018353 |
| 1085276161 | + | 2 | .958055 | 1.010867 | .958099 | 1.010919 |
| 1085276161 | − | 1 | .956636 | 1.017208 | .956694 | 1.017271 |
| 1085276161 | − | 2 | .963961 | 1.010735 | .964004 | 1.010064 |
| 1091043329 | + | 1 | .959050 | 1.006631 | .958988 | 1.006653 |
| 1091043329 | + | 2 | .963543 | 1.015086 | .963412 | 1.015082 |
| 1091043329 | − | 1 | .960220 | 1.008136 | .960084 | 1.008059 |
| 1091043329 | − | 2 | .959716 | 1.003137 | .959900 | 1.003467 |
| Pooled | | | .960529 | 1.011135 | .960587 | 1.011179 |

Total timed CPU seconds were .377539 ordinary, .397430
immediate and .381743 deferred. Deferral won 47 of 48
paired comparisons on each clock. The six permutations
balance order on this machine and input. Independent
hardware and integrated costs remain open.

Let f be the fraction of the old all-in price spent
on an inverse of the same cost as P, and temporarily
grant equality elsewhere. The relative charge would be
$1+.011135f$ using CPU or $1+.011179f$ using elapsed
time. Both premiums fit the **1.17645%** break-even
margin in the [equal-height scenario](gfn_family_four_sign_units.md)
even at $f=1$ in this run. Keeping a 1% gross saving
permits only .16469% total premium, or $f\le .1479$
at the measured CPU ratio. Table preparation, traffic,
forward transforms, the carry, selection, proof and
independent verification can all change that comparison.
No whole-job or GPU speedup is assigned.

## Reproduction

Use the [host environment](gfn_family_four_sign_host.md#reproduction).

~~~sh
probe gfn_family_four_sign_fold.py
~~~

The strengthened run including builds and all checks
used 4.42 CPU / 4.79 wall seconds on one low-priority
M4 thread with 129,286,144 bytes peak RSS.

A replay in the publication checkout gave D/I .958133
on CPU and .958142 on the wall clock, with 48 of 48
wins on both clocks. D/P was 1.010124 and 1.009801.
The entire second replay used 4.41 CPU / 4.69 wall
seconds. Both comparisons use the strengthened control
on the same M4. The [project price reference](gfn_family_intervals.md)
models a different campaign with 1,582,313 primary tests.
The 1,522,712-job sensitivity here compares two round
depths starting from a different 1,540,626-job proxy.
