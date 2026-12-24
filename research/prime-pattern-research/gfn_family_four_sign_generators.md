# Sharing signed screen powers through quadratic integer factors

## Protocol before counting the shared factors · December 24, 2026

The [grouped screen](gfn_family_four_sign_margin.md) takes 44
squares per direction and 22 per scale before matching. Try
a smaller set of powered factors in the ring of integers of
$\mathbb Q(\sqrt2)$. Factor only the small primitive directions
and scales from the published grid. Screen the same signed
expressions, with exact modular confirmation of matches.

* Rebuild the [38-bit population](gfn_family_four_sign_window.md)
  and check totals and all three first-weight counts. Give the
  signed family the same modeled yield per bit as the scalar
  control, then .99 times that yield. Use 38/85.375 projected
  retention, with the higher job demand for planning. Hold back
  one additional percent of the required jobs as supply margin.
  Measure remaining stock in each weight, rounding down. This
  is a projection, with no measured deep or terminal yield.
* For each cap on the common integer scale s from 2,048 to
  131,072 in powers of two and 1.5 times each power through
  98,304, plus the maximum observed scale, choose the smallest
  bound on the largest odd prime of the primitive norm that
  meets this pooled demand. Allow two extra units for rounding
  across the three weights. Also report the unrestricted graph.
  Count only vertices incident to the selected survivors.
* When a is even strip a factor of $\sqrt2$ to the scale
  side. Represent each other direction by split-prime
  generators, conjugations and units. Reconstruct the exact
  integer pair up to sign. Share prefixes of the factors,
  conjugate prefixes and all repeated rational factors of s.
  Include both embeddings, batch inversion, scale keys and
  the second quarter-turn key in the modular product count.
  Freeze the smallest such count, breaking ties by scale cap
  then prime bound, before testing its modular evaluations.
* Compare every powered direction and every scale key against
  direct powers at the first four and last four progression
  primes through 38 bits. Check the actual joint sign labels
  on raw geometries inside the chosen caps, including those
  removed by early screens, against direct quadratic arithmetic.
  Check all matches and a deterministic subsample of misses.
  Time the powered lists in both orders against individual
  powers, excluding the independent tests. Distinguish the
  modular count from machine costs. Assess how much room is
  left for the joins, verification, movement and setup under
  the earlier service scenario. No late outcomes, accelerators
  or cloud runs. Use a single low-priority CPU thread.

## Result

Repeated small factors in the quadratic grid make it possible
to compute the two powered lists with **382,446 modular
operations** per progression prime under the accounting below.
Powering the selected directions and scales separately takes
3,204,102 squarings plus setup. On the eight control primes,
the [Python implementation](gfn_family_four_sign_generators.py)
spent 2.046928 elapsed seconds on the direct lists and .405454
on the shared lists, a 5.05× improvement. The [selection by
graph cut](gfn_family_four_sign_closure.md) improves this again.
The [native replay](gfn_family_four_sign_joint.md) measures
what remains after including the work of matching the lists.

### Factor the small coordinates once

Write $\gamma=a+b\sqrt2$ with positive relatively prime
coordinates, and let $m=2^{22}$. For even $a$ first replace
the direction by $b+(a/2)\sqrt2$, keeping one factor of
$\sqrt2$ for the scale side. The new coefficient of one is
odd. Every odd prime $p$ dividing the absolute norm splits
since $p\nmid b$ in the resulting primitive pair and 2 is
a square modulo $p$. Thus $p\equiv\pm1\bmod8$.

The ring $\mathbb Z[\sqrt2]$ is norm Euclidean. Rounding
the two coordinates of a quotient gives an error $u+v\sqrt2$
with $|u^2-2v^2|\le1/2$. The kernel of evaluation at a
root of 2 modulo $p$ is then principal of index $p$, so a
generator has norm $\pm p$. Multiply by a power of the unit
$\eta=1+\sqrt2$ to put its first absolute embedding in
$[\sqrt{p/\eta},\sqrt{p\eta}]$. The other has absolute
value $p$ divided by the first. The radical coefficient has
absolute value at most

$$
\frac{\sqrt\eta+1/\sqrt\eta}{2\sqrt2}\sqrt p <\sqrt p .
$$

Sign and conjugation allow positive coefficients. Searching
$1\le y\le\lfloor\sqrt p\rfloor$ for $x^2=2y^2\pm p$ finds
a suitable generator. The code tries the two orientations
by exact division at each factor. For a remaining unit
$x+y\sqrt2$ with $y\ne0$, multiplication by a signed unit
changes the absolute radical coefficient to
$\big||x|-|y|\big|<|y|$. This follows from $x^2=2y^2\pm1$.
Keep removing units until the constant is $\pm1$. The
replay reconstructs all **92,951** stripped directions over
the integers up to an overall sign, which vanishes at power m.

Encode each ordered factor prefix once. A conjugate reference
swaps its two outputs, so normalize the first factor of each
word to the positive orientation. Raising the factors then
multiplying along this graph gives the same two outputs as
raising the entire word. Use a separate ordinary product
graph for the prime factors of the scales. A prefix-product
batch with one inversion returns all inverse basis powers.

### Recover each sign

For prime $q\equiv1\bmod 8m$ take a primitive eighth root
$\zeta$, $i=\zeta^2$ and $\rho=\zeta-\zeta^3$, so
$\rho^2=2$. For an unstripped direction compare
$(a\pm b\rho)^m$ with $v,iv,-v,-iv$, where
$v=\zeta s^{-m}$. For a stripped direction multiply v by
$2^{-m/2}$ since $(\pm\rho)^m=2^{m/2}$. A tag records
both the scale and whether the direction was stripped.
The [defining quadratic](gfn_family_four_dual_norm.md#the-integer-and-its-progression)
selects the index of the hit as the exclusive OR of three
bits, the conjugate side, the quarter turn, and negation.
Indices 0 and 1 denote minus and plus.

Index both targets by the strip flag and $\min(v,q-v)$
using the actual rotated or ordinary v. Preserve every
collision and its orientation. Each direction uses an
interval in the sorted tags of its flag, even when the
inventory omits scales. Intersect the list of matches with
this interval by two binary searches. An initial eager
version reached 5,512,724,480 resident bytes before it was
stopped after 22.52 CPU / 23.14 wall seconds. Restricting
the lookup to the row avoids materializing the cross product.

### Selection and checks

The 36- and 38-bit counts come from the [window study](gfn_family_four_sign_window.md).
At 38 bits there are 4,772,712 surviving signs. The adverse
[quota model](gfn_family_four_sign_margin.md) gives 1,545,853
jobs. With the buffer require 1,561,312, and use
$\lceil(1561312+2)683/304\rceil=3507821$ signs to cover
the projected demand after three floors. The scan minimized
unweighted modular calls. Some representative rows follow.

| Scale cap | Largest allowed prime | Powered directions | Scales | Calls |
| ---: | ---: | ---: | ---: | ---: |
| 2,048 | Insufficient stock | | | |
| 4,096 | 517,927 | 76,858 | 3,421 | 638,976 |
| 8,192 | 173,249 | 69,089 | 7,517 | 425,375 |
| 12,288 | 116,927 | 66,519 | 11,613 | 388,773 |
| 16,384 | 99,223 | 64,971 | 15,699 | 382,446 |
| 24,576 | 84,239 | 63,579 | 23,724 | 404,603 |
| 65,536 | 66,569 | 61,841 | 52,778 | 529,066 |
| All active | All | 92,862 | 70,246 | 1,303,027 |

At the selected caps, the inventory by first weight was
971,341, 1,270,902 and 1,265,732. The projected counts were
432,339, 565,672 and 563,371. The selected endpoints induce
2,597,094 original unsigned geometries, including edges
struck before 38 bits. At the first four and last four primes
the checked numbers of signed hits were 506,241, 184,692,
78,437, 50,856, 294, 293, 304 and 317. Every direction,
scale key and hit matched the direct path. The separate
integer norm test checked every geometry hit and a grid of
4,096 geometries per prime. Zero earlier survivors were struck.

### Price of a power list

Let A and L count the split bases and paired products, B and
U the ordinary bases and products, and T the tags. The price
in modular calls is

$$
45A+2L+25B-3+168+U+2T+3 .
$$

Each split basis costs one radical product and 44 squares.
Each ordinary basis costs 22 squares, with $3(B-1)$ products
for batch inversion. Keep the half power of two until the
inverse is available, then square it. Charge the turn, the
radical and the stripped offset as three products and two
products per tag. For the [last full window](gfn_family_four_sign_margin.md#comparison-at-the-same-number-of-divisor-positions)
the largest exponent $q-2$ is below $2^{85}+2^{84}-1$,
the smallest 86-bit integer with at least 85 ones. Shorter
exponents of at most 85 bits can take at most 84 squares
and 84 products. In this progression $q-2$ cannot be
$2^{85}-1$ for a prime q, since $2^{85}+1$ is composite.
Thus 85 squares and 83 products cover the binary inverse.

Here $(A,L,B,U,T)=(4638,32535,1896,14288,23405)$.
Charging 18 units per square and 21 per general product
gives 245,869 squares and 136,577 products, or 7,293,759
units. The [conditional cost scenario](gfn_family_four_sign_margin.md#conditional-service-floor)
uses the GRH-based minimum prime count, 5.12 trillion units
per second and the existing two reserves. At that count the
allowance costs 3,534.24 conditional T4-years. With equal
per-job prices and nominal yield, the total exceeds the
scalar budget by 923.93 years before charging matching,
conversions, finding roots or memory traffic. Actual work
depends on the number of positions and the device cost.
This price is a scenario for the stated schedule.

## Reproduction

Run in the [one-thread environment](gfn_family_four_flags.md#reproduction).
The command without arguments includes rebuilding the inventory.

~~~sh
probe gfn_family_four_sign_generators.py
~~~

For repeated runs an optional file can be passed to any of
the graph drivers with the argument pair shown below. The
driver checks the SHA-256 of the complete boolean array.
Create it once in the same Python environment.

~~~python
import numpy as np
import gfn_family_four_sign_recount as census

a, b, _, _, index, scale = census.census()
np.save("signs.npy", census.screen(a, b, index, scale, 25, 38))
~~~

~~~sh
probe gfn_family_four_sign_generators.py --live signs.npy
~~~

The initial array took 26.17 CPU / 26.22 elapsed seconds,
peak resident 130,351,104 bytes. The successful scan and
eight-prime controls with the array took 10.82 CPU / 10.85
elapsed seconds, peak resident 959,725,568 bytes. The
paired list times in CPU seconds were 2.040692 and .405059.
These list timings exclude the joins and comparisons.
