# Interleaving independent integer operations

## Protocol · December 21, 2026

Within each straight-line stretch of the [centered native
build](gfn_carry_mid.md#compiler-sensitivity), retain the
multiply order and the order of the nonmultiply separators.
Allow crossing the two streams, first freely and then
preserving every explicit register conflict. A third test
limits displacement to one instruction. Include only
IMAD, IMAD.HI and unpredicated single-destination IADD3,
LEA and SHF.L.U32 and SHF.R.S32.HI. Split at entry points,
other opcodes, predicate operations and any multiplicity
change. Count a multiply followed by another multiply
even if the second one is outside a movable stretch.
Check whether a fixed barrier creates an external boundary
charge. No motion across memory operations, predicate
operations or branches.

Minimize the [observed adjacency charge](gfn_carry_mid_cost.md)
by an exact two-stream recurrence. Compare against
all legal interleavings of short sequences with seeded
dependencies. Require a negative control on a real register
hazard, and rerun both shifts and both multipliers. Charge
the existing visit and residual totals. A reduction
exceeding 13,818,560 is needed to close the extra distance
in the full step. If the ordered relaxation fails, determine
whether reordering both streams freely inside those same
regions could suffice. A passed model would call for
recompilation and fresh control checks. No editing of
binaries or hardware-time extrapolation.

## Additional test after stable merges

Preserving both stream orders falls short by 748,096.
Relax only separator order, preserving all explicit
register hazards and the entire multiply order. Keep
the same movable stretches and prices. Represent each
separator by the interval of gaps it can reach. Close
these bounds under all directed separator conflicts.
Test whether ordering the occupied gaps along the
conflict order can be achieved by exchanges without
losing any reward. If so, optimize the set of distinct
occupied gaps by weighted matching. Check the method
against all feasible assignments on tiny random cases,
including transitive chains and deliberately ignoring
conflicts as a negative control. Verify a constructed
legal witness for each physical stretch. Require more
than 13,818,560 to close the modeled gap.

## Delay sensitivity after matching

The maximum-weight construction passes the simple
adjacency threshold by 2,094,304. Reprice its actual
witness, sorting occupants of each slot by original
index. Include explicit register data dependencies. In
each region issue the next operation at least one plus
the multiply adjacency charge later and require a gap
of at least L from each most recent true register
producer to its consumer. Use L from one through six
uniformly. Recompute earliest finish on the original
and proposed orders and add their difference to the
measured centered distance. At L=1 require exact recovery
of the adjacency calculation. Also check which L the
existing listing itself meets on every internal edge.
Keep costs outside each region fixed. Use this only as
a sensitivity calculation. No timing inference from L.

## Result

The centered square has 13,818,560 extra encoded
distance units per internal step. With the original
multiply order, interleaving the other operations in
their existing order can recover at most 13,070,464
in the adjacency model. Allowing other orders for
the separators gives **15,912,864** while preserving
explicit register conflicts. That improvement depends
on how long it takes to read a newly written register.
Repricing the constructed order with a four-unit
producer delay yields only **5,279,072** recovered.

### What the partitions permit

The [independent permutation calculation](gfn_carry_mid_free.md)
finds 348 active arithmetic stretches, including 102
with both types of work. Across generated listings
every stretch has constant visit multiplicity per role.
Each end faces an immovable separator or an endpoint.
No charge leaks across an edge. The total adjacency
charge over the stretches equals the full-path charge
of 75,780,096. Ignoring every precedence would allow
26,028,896 to be saved, requiring work in both middle
and pipeline to clear the target.

### Stable merges

Number the m multiplies from one. Give the interior
gap after j reward \(w_j\), one after a low multiply
and three after a high one. The exterior gaps zero and
m pay nothing. Occupying a gap once or more avoids
that multiply's adjacency charge. Number the other
operations in order and let \(s_i\) count the multiplies
preceding separator i. Placing it after k multiplies
is legal exactly when the crossed multiplies have no
explicit register conflict with i. Thus the nearest
conflict on each side gives bounds \(l_i\le k\le u_i\).
The [checker](gfn_carry_mid_interleave.py) preserves
read-after-write, write-after-read and write-after-write
order. The high addend uses a conservative pair of
registers when register-valued.

Let \(F_i(k)\) be the best reward through separator i
ending at k. Start with a fictitious entry in gap zero.
Then on each legal interval take
\[
 F_i(k)=\max\left(F_{i-1}(k),
       w_k+\max_{j<k} F_{i-1}(j)\right).
\]
The first option repeats a gap and the second opens it.
Use a running prefix maximum for linear work per
separator. To limit each operation to displacement one,
intersect also with \([s_i-1,s_i+1]\) and
\([s_{i-1},s_{i+1}]\), with missing neighbors replaced
by zero or m. The latter interval prevents any multiply
from crossing more than one separator net. For example
if \(k_i<s_{i-1}\), the multiply after gap \(k_i\)
has at least i separators before it where previously
it had at most \(i-2\). The other direction and the
converse follow by counting the separators before
each multiply. Enumeration of all possible interleavings
on 1,080 seeded small problems agrees.

### Free separator order with precedence constraints

Keep the multiply order fixed. For each conflicting
pair of separators in original order \(i<j\), require
\(k_i\le k_j\). Propagate lower endpoints forward and
upper endpoints backward in this directed acyclic graph.
Every edge then has \(l_i\le l_j\) and \(u_i\le u_j\).
Any inverted edge can exchange the two assigned gaps
and remain feasible in both intervals. This strictly
decreases the inversion count of the ordered list of
gaps, even on a nonadjacent exchange. Repetition gives
a feasible assignment with the **same set of occupied
gaps**. Ties inside a gap execute in original order.

Consequently the optimum is a maximum-weight matching
of distinct interior gaps to separators whose closed
interval contains them. Any legal assignment gives a
matching by choosing one operation from each occupied
interior gap. Conversely, put every unmatched operation
in any allowed gap and apply the exchanges. This
preserves every matched reward. The matchable subsets
of gaps form a transversal matroid. In particular the
symmetric difference of matchings of unequal sizes
has an augmenting path from the larger set that adds
a gap to the smaller one. The [constructive checker](gfn_carry_mid_match.py)
therefore accepts gaps in decreasing reward whenever
an alternating path can keep all previously accepted
gaps matched. The gap assignment and every crossing
are checked on the resulting witness. Brute force on
10,920 assignments over 480 problems agreed, and
dropping the separator edges overestimated the optimum
in 20 cases.

| Role | One slot of motion | Stable order | Reordered separators |
| --- | ---: | ---: | ---: |
| Carry | 983,296 | 1,573,120 | 1,573,120 |
| Forward | 1,401,664 | 2,854,368 | 3,448,896 |
| Inverse | 1,162,304 | 2,548,128 | 3,173,984 |
| Middle | 3,076,096 | 6,094,848 | 7,716,864 |
| Total | 6,623,360 | 13,070,464 | 15,912,864 |

Without register restrictions, stable merges alone
would have saved 23,604,704. Both timing shifts and
both multipliers agree on every count.

### Repricing producer spacing

The [delay replay](gfn_carry_mid_delay.py) checks each
operation's last register producers and the last writer
to each register after reordering. It keeps all of them.
In each stretch require the next issue to be at least
one plus the adjacency charge after the previous issue,
and at least L after every in-stretch producer. Compute
the earliest issue of each successive instruction by
taking the maximum of those lower bounds. Compare the
makespans on the old and constructed orders using the
same L. Apply the difference to the measured centered
penalty. The minimum observed accumulated spacing on
74,162,560 weighted internal producer edges is four.
The last two rows are sensitivity tests beyond that
minimum. The encoded spacing includes compiler choices.

| L | Measured edges below L | Recovered | Remaining premium |
| ---: | ---: | ---: | ---: |
| 1 | 0 | 15,912,864 | −2,094,304 |
| 2 | 0 | 12,816,224 | 1,002,336 |
| 3 | 0 | 9,351,648 | 4,466,912 |
| 4 | 0 | 5,279,072 | 8,539,488 |
| 5 | 2,370,144 | 1,115,328 | 12,703,232 |
| 6 | 6,215,040 | −2,852,448 | 16,671,008 |

Reject this particular ordering as a robust way to
recover the measured premium. The matching optimum
is exact for adjacency. Other assignments with equal
or lower reward may have better delays. Next optimize
the producer delay directly, initially on the smaller
two-stream space and under an explicit bound on
search states. A new source schedule would require
fresh emitted controls, occupancy, correctness and
elapsed checks. The [campaign price](gfn_skip_weave.md#campaign-sensitivity)
receives zero change. No new prime candidates tested.

### Reproduction

Use the [native build trees](gfn_carry_mid.md#reproduction)
for both_one and both_four, or give the parent of the
combined tree twice.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_interleave.py "$one_root" "$four_root"
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_match.py "$one_root" "$four_root"
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_carry_mid_delay.py "$one_root" "$four_root"
~~~

The three final replays used .54 M4 CPU seconds in
total with peak 34,865,152 bytes. The probes and
earlier checks bring this to 1.30 CPU seconds. The
independent free permutation checker used another
.29 CPU seconds. No guest or device runs.
