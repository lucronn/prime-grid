# An odd-by-odd first rectangle at both resource limits

## Protocol · December 21, 2026

On the [unweighted physical grid](gfn_theta_rectangle_arms.md)
seek a first query whose dimensions are odd and both
strictly below 2,766. Require 23 binary replies and
7,650,755 visited positions or fewer on every path,
counting repeated visits in full. No omissions. This
would put the first mandatory reply in the scope of
an odd-size interpolation test.

* First test an [interleaved](gfn_theta_nonstrip.md)
  1,743 by 2,193 query, 1,023 by 1,742, 1,743 by
  573, then 1,023 by 1,024 implicit. Require a
  certificate without the general capacity solver.
* Also check a three-arm policy with first rectangle
  a by b, second (2,766 minus a) by b, then the
  remaining horizontal strip. Try b equal to 2,047
  and odd a near 1,867, allowing slight changes to
  both. Require an explicit tree if claimed.
* Verify disjoint coverage and the maximum costs at
  every node. Exercise direct small odd supports,
  all pairs and the slice-probability recurrence on
  every physical weight. Use the same signed-gate
  model with upper mean 1.2, execution and square
  charges, bounded uniform permutations and independent
  transpose. Require .99 detection above .500087571661.
  Use no new labels, GPU or cloud budget.

## Two complete trees

Use independent uniform permutations on both axes and
a fair transpose. Geometric dimensions below are in
the resulting coordinates. Take the first odd child
of each partition, treating the last as implicit after
all previous replies are even. The first partition
interleaves two blocks of widths 1,743 and 1,023.
The second partition finishes the entire first strip
before moving into the last. Both choices use **23
calls** and **7,650,755 visits** at worst, omitting no
cells. Each first query is a proper Cartesian product
of odd sizes on both axes.

| Order | Width by height | Calls after selection | Maximum additional visits |
| --- | --- | ---: | ---: |
| Interleaved 1 | 1,743 by 2,193 | 22 | 3,822,408 |
| Interleaved 2 | 1,023 by 1,742 | 21 | 1,782,065 |
| Interleaved 3 | 1,743 by 573 | 20 | 998,748 |
| Interleaved 4 | 1,023 by 1,024 | 20 | 1,047,551 |
| Strip 1 | 1,847 by 2,069 | 22 | 3,821,766 |
| Strip 2 | 919 by 2,069 | 21 | 1,901,734 |
| Strip 3 | 2,766 by 697 | 21 | 1,927,901 |

For the interleaved wide pieces, halve the height with
the smaller part queried first until it is at most
nine. The maximum numbers of halvings are eight and
six respectively. A height of eight or less fits
ordinary binary axis search. At height nine, split
the width five times to reach at most 55 by 9 with
nine calls left. Use the [explicit short tree](gfn_theta_nonstrip.md#all-cells-retained-at-both-lower-bounds).
The narrow pieces fit ordinary binary axis search,
width first. The interleaved walk uses no capacity
table. Its first probe contains 3,822,399 positions.

For the strip policy, the initially suggested height
2,047 would leave 2,766 by 719. With widths 1,742
and 1,024, querying at most half its area first leaves
at least 149 rows on the wider side. The third child
would have 18 calls, but \(F_{18}(1742)=144\) for
[compact cuts](gfn_theta_compact_tree.md). This rejects
that specific continuation. At height 2,069, split
each of the first two pieces by binary width cuts to
width at most 58, then by height to at most 259.
The largest remaining block fits 14 calls by the
compact table. In the 2,766 by 697 residual strip
interleave widths 1,742 and 1,024 with first heights
553 and 441. The final two heights are 144 and 256.
The same wide and narrow descendants suffice.

The [checker](gfn_theta_odd_root.py) verifies each
child's dimensions, disjointness, area coverage,
maximum reply depth and visit count. For each
selected child add the areas of all questions
through that trial, skipping the implicit last
query. The maxima use 171 cached states in the
interleaved case and 349 cumulatively. Literal
small tests on 3 by 4 and 3 by 5 found a mark
on all 18,432 odd supports. All 171 unordered
pair controls matched the geometric counts.

## Full-path detection

For the [24-part all-even path](gfn_theta_nonstrip.md#counting-the-implicit-path)
the separated-pair probability a is minimized by a
shared axis after the transpose. In each case count
all pairs in a common row or column within each tile
and divide by the total over the entire grid. Pairs
differing in both coordinates give .673018893924
and .668117199986 or better.

| First query | Shared-axis pair probability a |
| --- | ---: |
| 1,743 by 2,193 | 516935179 / 1175241130 |
| 1,847 by 2,069 | 757322852 / 1762861695 |

Put \(n=2766\). For each axis size s in these first
queries, use the [fixed-weight recurrence](gfn_theta_compact_mass.md#conditional-detection-for-a-fixed-support)
for the signed coefficients of
\((1-z)^s(1+z)^{n-s}\). At weight j the parity-one
probability is half of one minus the signed coefficient
divided by \(\binom{n}{j}\), with the division applied
to the coefficient alone. The integer test verifies
all four times 2,767 weights and cross-checks the
first eleven by direct binomial sums. Over positive
weights the minimum is \((n-s)/n\), at \(j=n-1\)
alone. Away from that weight the minimum is
\(d_s=2s(n-s)/(n(n-1))\), at \(j=2\) alone.

For first dimensions x and y, the independent slices
give an odd first answer with probability at least
\(c_0=(n-x)(n-y)/n^2\) on any fixed nonzero support.
First use a nonzero row to get a nonzero vector,
then apply the independent other slice. When the
total mark count is below \(n-1\), the same argument
gives \(c=d_xd_y\), since neither vector weight can
reach \(n-1\). Odd total always succeeds by descent.

Use the [previous conditional G and P](gfn_theta_rectangle_arms.md#matched-thresholds)
and [third moment bound](gfn_theta_compact_mass.md#charging-the-missing-mass)
\(H_3\), including the 1.2 upper mean assumption.
Start at \(P+a(G-P)\) and subtract the same execution,
square and bounded sampling losses as the balanced
path. Three valid additional penalties are

* \((a-c_0)H_3/24\) using all nonzero supports equally
  above two marks.
* \((a-c)H_3/24+cH_3/120\) using c only at four.
* \((a-c)H_3/24+(c-c_0)H_3/((n-1)(n-2)(n-3))\)
  using c through \(n-2\) marks. The last penalty
  follows by charging the third factorial moment on
  the event of at least \(n-1\) marks.

| First width | Density | Generic | Four only | Through 2,764 |
| ---: | ---: | ---: | ---: | ---: |
| 1,743 | 1 | .519930343778 | .523241753361 | .525449565271 |
| 1,743 | .99 | .517656876725 | .520968286307 | .523176098218 |
| 1,847 | 1 | .518807204850 | .522423310915 | .524835278534 |
| 1,847 | .99 | .516559248651 | .520175354716 | .522587322335 |

All floors round down. The same 6,664,809 survivors
through 32 bits, .0040042001 execution debit, square
penalty \(6664809\cdot1.919270195\cdot10^{-11}\),
and sampling loss below \(2.3\cdot10^{-32}\) apply.
The previous slower budget leaves 1,133,684.234
seconds per reply after setup, proof, retries and
independent replay. The aggregate evaluator remains
open. Credit 0% savings and 1.0000× against the
[matched 124,636.58-year projection](gfn_rectangle.md#matched-cost-results).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_odd_root.py
~~~

The final single-thread Apple M4 check used .11
CPU / .12 elapsed seconds, peak RSS 19,496,960 bytes.
Including planning and prior checks, .47 CPU / .57
elapsed seconds, same peak. No GPU, cloud or physical
prime testing. The next test concerns actual first
replies on nearby ordinary powers.
