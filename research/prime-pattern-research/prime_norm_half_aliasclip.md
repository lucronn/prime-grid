# Clipped alias schedules on the fixed TF25 rows

## Protocol · 2026-12-19

Keep the [three fixed rows](prime_norm_half_mix.md) and
their actual residues, including **three at seven**.
At \(X=2^{332192840}=2^{2k}\), use physical periods
\(U=X/2^h\), i.e. \(Q=U/32\) on the signed norm
\(E=G+H\). Retain both independent projections of
the true local conic at every odd wheel prime.
Use the [large-prime difference theorem](prime_cache_unary.md),
without assigning new residues as in the [earlier
cover](prime_cache_period.md).

* Compute every formal surviving lag through \(2X\) at
  \(0\le h\le16\) by a single fine sieve and dyadic
  restriction. Check all small prime differences directly,
  including the zero coordinates. Use the exact sampled
  envelope margins to test one real rectangle and the
  optimal [continuous-band cover](prime_cache_rect.md)
  at arbitrary rectangle counts. Demonstrate failure
  beyond a claimed optimum by an admissible displacement
  persisting at every finer dyadic period.
* On the same fixed units allow equality of a color of
  one local coordinate on each side of the product.
  For odd primes through 109 and at most four colors,
  optimize the dyadic precision with a full rectangle
  and the broad envelope. Test exact local colorability
  by an independent edge or coloring check. Seek an
  obstruction covering more general two-product reads.
  Compare the strongest small-color construction with
  the one-product optimum after charging all products.
* Verify integer counts, parities and mixed masks on
  small signed boxes using independent positive counts.
  Include deliberately shortened periods, removed
  coordinate filters, lost signs and false matches at
  a prime label. Reject an identity on any mismatch.
  Separate a surviving formal lag from a false output
  on actual integer squares. Charge filter construction
  and dense or unary work. No inference of prime rates
  from these small examples.

### Follow-up after the first sweep

The first sieve found two colors at 61 and depth eight,
and three at 109 and depth nine. Look for a directed
triangle in the surviving shifts at depth nine.
For a single local color prime, test the entire wheel
by looking for a local triangle at every prime. Use
the quadratic-character bound on six roots when these
are distinct. Also check which triangles can occur in
every local coordinate simultaneously. Try combining
two small wheel factors for a bipartite graph instead.
At depth ten test whether any small prime supports
three or four colors after tightening the row endpoints.
Account separately for products at shorter periods and
for those relying on a partition of the real band.

### Product-color test after the triangle calculation

At depth nine, every small prime admitted at least one
candidate triangle, but none of the twelve triangles
occurred at all small primes. Test the graph on the
**combined** coordinate residues, joining two vertices
when their difference is any surviving signed shift.
Try to prove bipartiteness without listing the vertices
by extending every feasible simple walk one edge at a
time. Track the allowed endpoint residues at each prime.
Stop on an odd cycle, a length-eight simple path or
100,000 visited paths per depth. Compare complete graphs
on small products, omitted factors, zero-length walks,
and the rank-two construction from a local root chosen
as the minimum vertex in its component. For a negative
result require an actual odd cycle at all primes used
by the claim.

The small-prime graph had no path of length two through
depth twelve and no path of length three at depth thirteen.
Extend the exact same test through the preregistered
sieve limit of sixteen. To avoid a quadratic traversal
of the entire shift list, intersect bitsets of locally
permitted pairs of outgoing steps at a vertex before
extending a walk. Test whether adding primes through
251 and 509 removes all forks. Compare the direct and
bitset counts on the overlapping depths. A matching
threshold here refers to the chosen graph certificate.

### Exact end margin and large-prime obstruction

The first depth-sixteen triangle through 509 was
\((0,495,131031)\) in fine index units. Its largest
offset exceeds the actual maximum. Retest all forks
using the true endpoint inequality. For every remaining
triangle, test its translate intersections literally
through 16,641 and use the six-character inequality
above that cutoff, with separate checks when two roots
coincide. If the last depth passes, double to 17 and
then 18, retaining intermediate witnesses. Seek the
exact maximum depth with two unrestricted CRT-residue
products on the common real envelope of A. A surviving
triangle of increasing offsets is sufficient for a
triangular rank-three minor even at positive shifts
too large to occur with the opposite sign.

For a final check use the entire \(|F-N|<2X\)
band. Include the prime 2579 that excluded the
outlying triangle. On this fixed prime list test
bipartite components at depth sixteen. At depths
seventeen and eighteen try three colors if every
component is a star or a triangle. Count all the
explicit color masks needed by a unary evaluator,
including the negative directions. For small signed
controls use \(k=8,9,10\), toy wheel through seven,
all physical residues, and the deepest valid star
or triangle level through five. At width four, two,
two test all \(4^3\) anchor triples and four strides
on each box. Use direct positive counts for the
comparison. Check false answers on prime labels
when the color is removed.

## Result

A single bit on each unary suffices at **sixteen bits
below the exact normalized period**. At eighteen bits,
three colors suffice. Both return the integer count
on every label before taking parity. The proofs keep
the [actual fixed wheel](prime_norm_half_mix.md) and
cover the entire band \(|F-N|<2X\). They require no
prime-density assumption or allowance for false marks.

Sixteen is the exact maximum saving in the following
two-product model. Use one common dyadic period,
arbitrary separable weights on the allowed wheel
residues, and termwise exclusion of every formal
alias in the real envelope. A triangular minor at
depth seventeen uses displacements smaller than
\(X/3\). It therefore still applies to the smaller
B-row envelope. It is a bound on residue-only weights.
Changing the real windows by target, exploiting actual
integer-square gaps, or allowing cancellation between
unrelated periods changes the model.

### Fixed local filters

Write \(F=4x^2+3y^2=31+32E,\ x=4r+1,\ y=16s+3\)
in the [signed box](prime_norm_half_quotient.md).
Set \(2k=332192840,\ X=2^{2k},\ M=X/32\).
Keep \(G(r),H(s)<M\), equivalently \(4x^2,3y^2<X\)
where \(H(s)=24s^2+9s\). Every true point is included.
At depth \(h\), wrap the two unary exponents at
\(Q=M/2^h\). A modular match satisfies
\(F-N=jU,\ U=32Q=X/2^h,\ |j|<2^{h+1}\).

For every odd wheel prime \(p\le2^{25}\), let \(n_p\)
be two at five, three at seven and one elsewhere.
Put
\[
 A_p=\{4x^2\bmod p\}\cap\{n_p-3y^2\bmod p\}.
\]
Retain \(4x^2\in A_p\) and \(n_p-3y^2\in A_p\)
independently. Thus a nonzero lag requires
\(jU\in A_p-A_p\) everywhere. Test the full sets
through 109. By the [difference theorem](prime_cache_unary.md)
at larger primes the only exclusions here are
\(\pm1\) at \(p=5\bmod12\). At the finest depth
eliminate the two progressions \(\pm U^{-1}\bmod p\).
A coarser lag survives precisely when its doubled
index survives at the next depth. This gives one sieve
for all depths. Only 2,722 primes removed a previously
unexcluded lag. The corresponding unary filters suffice
together with the color primes below.

The first positive survivors at depths three through
eight are \(15,30,45,90,135,105\). Depth two is
alias-free. Using just the independent images and
the [continuous rectangle test](prime_cache_rect.md),
the best dense cost for the full A band is \(3M/64\).
Indeed with lower and upper fractions \(a,b\), its
width \(w=b-a\) differs from \(255/256\) by less
than \(2^{-21}\) and \(0<a<2^{-26}\). At depth six
the available gap is \(90/64\) and three clips of
width at most \(90/64-w\) suffice. At seven the
gap is \(135/128\). From eight onward the gap
never exceeds \(105/256<w\). At budget \(5M/128\)
the maximum top coverage is no more than
\(2(90/64-w)+(135/128-w)<b\), even mixing periods.
Depth five is dominated by six. This optimality
uses the gap certificate alone.

### Coloring the joint residue graph

Let \(J\) consist of the surviving positive lags and
their negatives. Use the odd primes through 509 and
also 1511 and 2579 as a palette \(\mathcal P\).
Define a vertex by its normalized coordinates in
\[
                 \prod_{p\in\mathcal P} U^{-1} A_p .
\]
Join vertices if they differ by the same \(j\in J\)
at all coordinates. Each side of a true pair gives
the same vertex. Each false match gives an edge.
There is no loop because the product of the palette
primes exceeds all the offsets. A proper coloring
therefore recovers exactly the desired count by summing
one cyclic product per color, with both inputs in that
color. This works for all three masks and every slot
without recovering the list of edges.

Here is the complete walk test. At each prime store
the local vertex set as a bitset. For a proposed walk,
translate the current possible endpoints by the next
step and intersect with the same local set. This gives
exactly the possible new endpoints by induction.
Every prime must pass and their witnesses combine by
CRT. Cumulative offsets of a short path can be compared
as integers since the product exceeds eight times the
largest step magnitude.

For efficiency, at a vertex and prime, collect the
bitset of steps to any other allowed local value,
including steps zero at that prime. For each possible
first step take the union of these bitsets over local
vertices allowing that step. Intersect over primes
and remove the first step itself. This finds precisely
the possible pairs of distinct outgoing steps. Use the
negative of the preceding step as one of them when
extending a walk. Check the accumulated endpoint sets
as well. This pruning and direct traversal agreed at
depth twelve. Counts are ordered step patterns, with
the initial vertex left unspecified.

| Depth | Positive lags | Length one | Length two | Triangle closures | Simple length three |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 1,792 | 3,584 | 26 | 0 | 0 |
| 17 | 3,518 | 7,036 | 186 | 90 | 0 |
| 18 | 7,175 | 14,350 | 828 | 390 | 0 |

A graph with no simple three-edge path has components
that are isolated vertices, stars or triangles. A
cycle would have to be a triangle, and an extra vertex
adjacent to a triangle creates the forbidden path.
Every tree of diameter at most two is a star.
Give isolated vertices and star centers color zero,
and the leaves color one. Distinguish the two ends
of an isolated edge by lexicographic order. At a
triangle use lexicographic rank. A vertex needs its
own neighbors and, if it has just one, the degree
of that neighbor. A degree-two vertex checks whether
its two neighbors differ by an allowed step. There
is no search over the entire product graph.

A packed table has 6,734 local rows, one step mask
per admitted residue per palette prime. The raw masks
use 3,016,832, 5,925,920 and 12,080,796 bytes in the
three cases, before lookup indices and work space.
They can be prepared with at most 6,734 times \(|J|\)
local membership tests. An input still needs projection
tests at the selected wheel primes, CRT coordinates,
and up to two intersections over the palette masks.
Changing just one local color prime through 109 gives
two colors at 61 through depth eight and three at 109
through nine. At ten no such prime supports four or
fewer colors.

### A lower witness valid at every wheel prime

At depth seventeen consider the offsets \(0,45,43662\)
in units of \(U\). The three positive differences are
all survivors. In fact their **three-way** translate
has a witness in \(A_p\) simultaneously at every
wheel prime. The replay verifies this literally at
all 1,923 odd primes through \(129^2=16641\).

For a larger prime the target is one. Write the three
offsets modulo \(p\) as \(d_i\). The local requirements
on a translation \(z\) are that \(z+d_i\) and
\(3(1-z-d_i)\) be squares, allowing zero.
In terms of monic linear factors these prescribe
signs \(+1,\chi(-3)\). Collapse duplicate factors
with equal signs. A conflicting pair requires an
inert prime and a difference \(\pm1\). The sieve
rules that out for \(p=5\bmod12\). Among all
515,583 larger primes \(11\bmod12\) the replay
found no such overlap for this triple.

For \(m\le6\) remaining distinct roots, sum the product
of the \(m\) factors \(1+\sigma_j\chi(z-r_j)\).
It is nonnegative and positive exactly at a witness.
The character bound for a squarefree degree-\(b\)
polynomial is \((b-1)\sqrt p\). On expansion the
total error is at most
\[
 \sum_{b=1}^m {m\choose b}(b-1)\sqrt p
   = ((m-2)2^{m-1}+1)\sqrt p\le129\sqrt p<p .
\]
Thus a common translate exists. Choose compatible
roots on the two axes at each residue and combine
by CRT. The dyadic local data can be held fixed since
the physical displacement is divisible by the common
dyadic step. This witness concerns the formal local
model, with no assertion that the three translated
norms have simultaneous integer representations.

Any sum of two separable residue products has rank
at most two. On the three ordered first coordinates
and corresponding complemented second coordinates,
correct weights require ones on the diagonal and
zeros below by the three positive differences.
This matrix has rank three, over the binary field
as well as over the integers. Doubling the indices
preserves the witness at every finer period.
Therefore the two-color construction at sixteen is
sharp in the stated model. Three products are also
necessary at eighteen. The maximum possible depth
with three products remains open.

### Checks and price

Run [prime_norm_half_aliasclip.py](prime_norm_half_aliasclip.py)
with the [single-thread settings](prime_norm_half_jump.md).
The final run printed the following counters.

~~~text
toy 8 3 2
toy 9 3 2
toy 10 3 2
controls {'targets': 409, 'bare errors': 195, 'short errors': 15, 'sign errors': 153, 'color errors': 21, 'prime errors': 7, 'words': 768}
sieve {'primes': 516012} 2722 7176 survivors
one prime 8 (2, 61)
one prime 9 (3, 109)
one prime 10 None
first lags 3 to 8 [15, 30, 45, 90, 135, 105]
triangle {'literal primes': 1923, 'inert': 515583}
colors 16 1792 {0: 1, 1: 3584, 2: 26} table bytes 3016832
colors 17 3518 {0: 1, 1: 7036, 2: 186, 'triangles': 90} table bytes 5925920
colors 18 7175 {0: 1, 1: 14350, 2: 828, 'triangles': 390} table bytes 12080796
~~~

All 409 signed count comparisons against independent
positive enumeration and 768 mixed words passed.
Dropping color changed 21 parities including seven
at prime labels. These controls do not estimate a
physical error rate. Ten low-priority M4 runs used
21.08 CPU seconds, 21.77 summed wall seconds and
119,472,128 bytes peak RSS. The final replay used
3.82 CPU seconds and 3.97 wall seconds. No GPU,
cloud, training or full-size prime tests.

The two dense products at sixteen cost \(2^{332192820}\)
positions. The three at eighteen cost
\(3\cdot2^{332192817}\) positions, over \(2^{332192751}\)
years to stream at one bit each and 320 GB/s. The
[fixed model](prime_norm_half_quotient.md) has a
.5024741660 conditional floor under Dirichlet GRH
and zero prior exclusions, with over \(2^{k+377}\)
eligible prime anchors per position and slope.
The computation for \(2^{23}\) positions must fit
16,196,707–17,719,841 seconds after input, setup,
per-slot charges, 75 reserve days, a T4 primary
and independent signed replay, including the
.002002 execution allowance. Only an implicit
evaluation could meet that budget here. The
[direct extrapolation](prime_near_precision.md)
remains 139,017–159,354 years for 50% on one M4
thread and one T4.
