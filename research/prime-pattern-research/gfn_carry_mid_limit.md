# A lower cost certificate from neighboring dependencies

## Protocol · December 21, 2026

The [stable merge](gfn_carry_mid_interleave.md) initially
misses the adjacency goal by 748,096. At a four-unit
producer delay the starting order in the mixed regions
costs another 3,647,328, so adjacency alone can no longer
decide the question. Reprice every original region
with the full four-unit rule. For alternatives drop all
producer delay constraints except when two instructions
are consecutive. Keep both stream orders and all register
conflicts. This gives a lower bound on reordered cost
and hence an upper bound on the saving.

Require agreement with exhaustive legal orders on short
sequences, the previous adjacency optimum at unit delay,
and equal totals on both shifts and both multipliers.
Reject this scheduling space if even the optimistic
saving fails to reach 13,818,560. If necessary strengthen
the bound with producer edges two issue positions apart.
This test uses the same actual arithmetic windows and
visit multiplicities. No candidate ranking, device or
cloud work.

## Certificate

The [lower-bound script](gfn_carry_mid_limit.py) certifies
that stable merging cannot reach the required saving in
the stipulated four-unit model. Keeping just producer
edges of range at most two in the merged order gives a
ceiling of **12,504,352**, short by 1,314,208.
A weaker certificate that stores no issue times still
falls short by 211,680.

Take the original chains of multiplies and separators
inside each of the [physical regions](gfn_carry_mid_free.md).
Every write must follow all earlier reads and writes
of that register. Each read must follow its last writer.
These conditions fix the value of every read. For each
site find the latest conflicting instruction of the
opposite chain preceding it in the original listing.
Once that prefix of the opposite chain has issued, the
site is available when it is next on its own chain.
These prerequisites enforce every cross-chain conflict
because earlier instructions on a chain stay earlier.

Write \(g(x,y)=4\) if x supplies y. Otherwise it is
four or two if x and y are both multiplies and x is
high or low respectively, and one elsewhere. The first
site costs one. Keeping just this charge on each edge
of the prefix grid corresponds to retaining the most
recent producer delay alone. One distance per prefix
pair and last chain suffices. This initial bound allows
14,372,832 recovered units and therefore fails to rule
out the target.

### Half the mandatory deficit

Consider successive sites \(x,y,z\). Define
\[
 b(x,y,z) =
 \mathbf{1}_{x\text{ supplies }z}
 \max(0,4-g(x,y)-g(y,z)).
\]
Any feasible issue spacing is the immediate-edge minimum
g plus nonnegative slack. The two slacks bracketing y
must sum to at least b. Each adjacent spacing belongs
to at most two such triples. Consequently half the
sum of the deficits is a lower bound on total slack,
even when several producer requirements overlap.

For a grid vertex ending in y, retain the possible
predecessor sites x from **all** incoming paths. There
are at most two. On the transition to z, charge
\[
  2g(y,z)+\min_x b(x,y,z)
\]
in doubled units, using zero deficit at the beginning.
This cannot overcharge a legal path. The minimum over
incoming x may use a different predecessor from the
one attaining the shortest prefix. Divide the shortest
path by two and round upward for each region. This
uses integral prices and constant work per grid edge.
It removes 765,952 from the optimistic saving ceiling.

### Two preceding instructions

For a tighter check store the penultimate site x and
the achieved spacing d from x to y. When appending z
require \(g(y,z)\) and, if x supplies z, at least
\(4-d\). The larger gap suffices under the restricted
constraints. For a fixed order these earliest issue
times solve the forward longest-path recurrence.
Earlier issue of any predecessor can only advance its
successors. Keep the least total for each identical
state. Discarding all longer producer edges can only
understate the minimum new cost. Both bounds use the
full original-order delay costs for the comparison.
Unmixed regions have zero saving exactly.

| Role | Unit-delay gain | Mixed old extra | Adjacent ceiling | Half-deficit ceiling | Two-site ceiling |
| --- | ---: | ---: | ---: | ---: | ---: |
| Carry | 1,573,120 | 393,344 | 1,376,352 | 1,310,816 | 1,245,280 |
| Forward | 2,854,368 | 1,132,736 | 3,578,432 | 3,486,560 | 3,302,464 |
| Inverse | 2,548,128 | 716,320 | 2,950,464 | 2,726,944 | 2,324,608 |
| Middle | 6,094,848 | 1,404,928 | 6,467,584 | 6,082,560 | 5,632,000 |
| Total | 13,070,464 | 3,647,328 | 14,372,832 | 13,606,880 | 12,504,352 |

### Controls and interpretation

Direct position enumeration on 432 small register
examples considered 1,738 legal orders and rejected
10,310 for conflicts. The exact one- and two-neighbor
optima both agreed with enumeration. The half-deficit
test improved the adjacent bound in 191 cases. In
73 cases the two-neighbor optimum omitted an effective
longer delay. Both timing inputs and both multipliers
agree on all physical counts. The extraction uses the
[existing native reader](gfn_carry_mid_cost.py) and
the [register convention](gfn_carry_mid_order.py).
All bounds concern the specified arithmetic regions
with other schedule costs held fixed. Relaxing stream
order or changing the instruction forms needs another
test. The next direction is a delay-aware order with
independent separators able to exchange places.

Use the [same build trees](gfn_carry_mid.md#reproduction).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_limit.py "$one_root" "$four_root"
~~~

The M4 replay took .18 CPU and .20 elapsed seconds,
peak 32,063,488 bytes. Including the five pilots totals
.62 CPU and .70 elapsed seconds at the same peak.
These checks use no new compilation or device time.
With zero credited elapsed savings, the [full price](gfn_skip_weave.md#campaign-sensitivity)
remains 112,524.879600 / 113,642.206628 T4-years for
the same modeled 50% lists, including proof and replay.
