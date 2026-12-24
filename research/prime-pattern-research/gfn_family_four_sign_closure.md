# Selecting a cheaper signed screen by a minimum cut

## Protocol before the first flow calculation · December 24, 2026

The [shared powers](gfn_family_four_sign_generators.md) reduce the
cost of building two lists, but the first selection by smoothness
and size still charges 7,293,759 word products per progression
prime. Can we choose a cheaper inventory **and** give a lower
bound over all selections using the same multiplication rules?

* Reuse the same 38-bit survivors. Allow every subset of the
  directions and scale tags with all its incident pairs. Share
  both embeddings and recombine their product when the rational
  scale also needs that norm prime. Include both quarter-turn
  keys. Charge 18 units per ladder square, 21 per product, the
  same fixed binary inversion allowance and both reserves.
* At integer multiples of 1/64 word product per surviving sign
  find the boundary between missing and reaching 3,507,821
  signs. Use a graph cut and verify flow feasibility, capacity,
  cut, arithmetic bill and inventory counts independently.
  Test small graphs against exhaustive subsets. Use the best
  dual bound seen for the original demand, and show what the
  same cuts imply at 3,438,353 and 3,473,085. For speed, use
  a bracketed chord between the last two distinct inventories.
* Rebuild the actual product graphs from the first sufficient
  selection at that boundary. Check all powered lists and
  signs as for the original eight primes. Compare operation
  counts, wall and CPU costs, availability by weight and the
  modeled extra fees affordable at equal job cost against both
  spending limits. Report any failed assumptions. Keep the
  later inventory closed. Run on one low-priority M4 thread
  without a device session.

## Result

For the 3,507,821-sign demand the cut gave a feasible
**6,136,677** word-product units per progression prime and
a certified lower bound of **6,127,869** within the specified
graph. The difference of 8,808 is below .144% of the lower
bound. This limits improvements from changing only which
endpoints to keep. Changing the arithmetic can move both
numbers, as the [exact starting powers](gfn_family_four_sign_heads.md)
demonstrate.

### Sharing a prime across the two lists

For a split generator $x+y\sqrt2$ with norm $\pm p$,
multiply its two outputs to get

$$
(x+y\rho)^m(x-y\rho)^m=(\pm p)^m=p^m\bmod q.
$$

Thus the scale graph can take that value into its batch
inverse. Replace 22 squares by one product, saving
$22\cdot18-21=375$ units. The 585 shared primes of the
selected inventory save 219,375 units between them.
This rule works for either sign of the generator norm.

### Why the flow bounds all selections

Use a vertex per unique powered node of each list and per
scale tag. A conjugate output uses the same vertex with the
two coordinates exchanged. For each live geometry let
$n_{ij}$ be its count of remaining signs, one or two,
between direction output i and tag j. Sum parallel rewards.
Write $T=\sum n_{ij}$ and H for the sum whose two ends
are selected on the source side.

* A vertex with cost c has an arc of capacity $64c$ to
  the sink. A split basis costs 813, each paired product
  42, a rational basis 459, a rational product 21 and a tag
  42. Every product forces both parents, every tag forces
  its scale output and the source forces the base two.
  The fixed allowance $F=18\cdot85+21\cdot83=3273$
  covers the binary inversion. The three extra common
  products cancel the batch adjustment of minus three.
* For a rational basis y with a potential split counterpart x,
  put 84 units on y and an arc of capacity $64\cdot375$
  from y to x. The arc crosses exactly when y is selected
  without x. This makes the discount conditional on **both**
  endpoints being paid for.
* At integer price tick t add arcs from the source to i
  with capacity $t\sum_j n_{ij}$ and from i to j with
  capacity $tn_{ij}$. Each missing i charges every incident
  reward. With i present only the missing j terms are charged.
  The cost of selecting all vertices bounds a minimum cut
  strictly below the forcing capacity 2,000,000,000.

The cut value is $64(C-F)+t(T-H)$, where C includes the
fixed allowance. If H is at least G, any feasible flow f
therefore gives the following lower bound using divisibility
of C and F by three.

$$
 C\ge F+3\left\lceil\frac{f-t(T-G)}{192}\right\rceil .
$$

As t increases, an optimal coverage cannot decrease. Add
the two optimality inequalities at distinct ticks to see
this. The [driver](gfn_family_four_sign_closure.py) uses
the slope between the bounding inventory prices to choose
interior ticks, then retains the sufficient selection at
the final adjacent ticks. The lower bound
applies even to feasible selections skipped by that search.

The [flow solver](gfn_family_four_sign_closure.cpp) checks
capacities, conservation, the residual source side and
equality of cut and flow. All 4,609 tiny checks against
exhaustive enumeration passed, including parallel arcs and
a flow above the 32-bit range. Python recomputes the cut
from the returned mask, counts covered signs, and reconstructs
the two graphs from the selected actual directions and tags.
The separately counted arithmetic bill matched the cut bill.

### Arithmetic and inventory

The 38-bit graph had 222,529 nodes and 3,747,774 arcs,
3,172,008 live geometries and 4,772,712 signs. Ten solves
gave the following boundary. The strongest lower bounds at
3,438,353 and 3,473,085 signs were 5,732,919 and 5,929,914.

| Tick | Covered signs | Bill | Flow | Best buffered lower bound so far |
| ---: | ---: | ---: | ---: | ---: |
| 368 | 3,507,013 | 6,123,222 | 857,453,968 | 6,127,869 |
| 369 | 3,509,353 | 6,136,677 | 858,717,327 | 6,127,869 |

At tick 369 the graph contains 62,071 primitive directions,
14,979 scales and 22,404 tags. The two lists use 4,159 split
bases with 30,587 paired products, and 962 rational bases
with 14,492 products. The [modular count](gfn_family_four_sign_generators.md#price-of-a-power-list)
after reusing common norms is 191,375 squares and 128,187
other products, **319,562 calls** against 3,060,662 squares
alone for separate ladders. The actual direct path also
requires setup. Relative to the cap selection the weighted
bill falls from 7,293,759 to 6,136,677.

| First weight | Shallow survivors | Projected at 304/683 |
| ---: | ---: | ---: |
| 0 | 977,391 | 435,032 |
| 1 | 1,277,680 | 568,689 |
| 2 | 1,254,282 | 558,274 |
| All | 3,509,353 | 1,561,995 |

The raw endpoints induce 2,594,046 unsigned geometries.
At the eight control primes the count of signed hits was
504,355, 183,767, 78,124, 50,589, 292, 294, 304 and 321.
Every power and hit matched the direct path and the
[quadratic checks](gfn_family_four_sign_generators.md#selection-and-checks)
passed. The [compiled screen](gfn_family_four_sign_joint.md)
extends that comparison over all 628 primes.

### Implications for a full search

At the [conditional minimum count](gfn_family_four_sign_margin.md#conditional-service-floor)
of 50,107,017,384,964,055 progression primes, the price
allowance converts to 2,973.568279 conditional T4-years.
Grant equal job costs and apply the earlier model to every
other charge. The following amounts in modeled T4-years
would be available to pay all extra costs, including
finding roots, conversions, joining and verification.

| Relative yield | Versus 92,111.947095 scalar | Versus 93,490.705158 working |
| ---: | ---: | ---: |
| 1 | −363.26 | +1,015.50 |
| .99 | −1,267.35 | +111.41 |

At nominal yield the per-job signed/scalar ratio would have
to fall below .9959413 to match the scalar price before
extra costs. The [measured host visits](gfn_family_four_sign_visits.md)
still cost more for each of the three signed cases with
both optimizations. The weights in this cut also differ
from the original mix. The [36-bit selection](gfn_family_four_sign_cutwindow.md)
checks retention in two published windows. Actual deep
survival, prime density and device prices remain open.

## Reproduction

Run in the [one-thread environment](gfn_family_four_flags.md#reproduction).
The [optional verified array](gfn_family_four_sign_generators.md#reproduction)
avoids repeating the original census. With it the graph,
ten cuts and Python validation took 11.47 CPU / 11.69 elapsed
seconds with 519,356,416 peak resident bytes. Pooled control
list generation took 1.920135 CPU / 1.928730 wall seconds
for direct powers and .351620 CPU / .351899 wall seconds
for shared powers. These list times exclude matching.

~~~sh
probe gfn_family_four_sign_closure.py
~~~
