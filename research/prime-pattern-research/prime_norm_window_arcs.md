# Counting both curvatures on a signed norm arc

## Protocol · 2026-12-20

Keep the [original TF25 draw](prime_norm_window_projection.md)
and both exact axes in the [clipped sum experiment](prime_norm_window_floors.md).
Try to count tangent corrections collectively.
The test must return the actual integer coefficient
at each target, including multiplicity and the first
nonzero parity in the window. Compare with a strategy
that enumerates all changed terms in two consecutive
cumulative counts. Charge the real arc traversal,
all line queries and the entire proof schedule.

* Partition the axes into monotone signed branches.
  Use the smaller energy as the free coordinate
  with a fixed choice at ties. Within a block of
  consecutive indices approximate the other axis by
  an integer tangent. Measure exact tangent hits,
  both prefix corrections and their signed difference
  against direct integer counts on the same rectangles.
  Use clipped quadratic floors with a general odd
  step as an independent baseline. Check equality
  on both boundaries and a tangent hit removed
  by curvature. Test exact norm parities, endpoints
  and slot selection against positive representations.
* A joint linearization leaves a lattice of potential
  corrections in a rectangle of width cubic-root
  scale and height quadratic in that width. For
  \(f(x)=ax^2+cx\) the free quadratic and
  \(g(y)=Ay^2+Cy\) the larger one, try lengths
  \(1+\lfloor((\lfloor\sqrt{2AT}\rfloor-1)/(3a))^{1/3}\rfloor\).
  Check that all strip candidates are on a single
  lattice line and charge for locating it. Recover
  both cumulative errors, each equality and every
  empty block with affine floors and discriminants.
  Require failure on an enlarged noncollinear box
  and with the wrong strict boundary. Compare the
  total exponent with the [mixed-modulus scan](prime_norm_window_blocks.md).
* A prime-researcher suggested bounding the cost
  of explicit correction lists by counts of near
  misses on the real arc. Try an elementary uniform
  bound with \(M=2^{k-18}\), \(M^2/4\le T<M^2/2\)
  and \(M/32\le t<M/16\). Use rational approximations
  to the slope of \(G^{-1}(T-F(t))\) with denominator
  through \(B=\lfloor M^{1/3}\rfloor\). Remove
  small denominators by separation of the slopes.
  On many blocks the remaining progression should
  approach an integer from below. Account for the
  Taylor error, tangent block boundaries and every
  repeated count. Seek at least order \(M^{2/3}\)
  blocks or explicit corrections for each target.
  Check the argument on scaled arcs and both signs.
  Distinguish the signed difference where interior
  corrections can cancel. Test an adaptive choice
  of block lengths if the proof permits.
* Use all small targets through at least 4,096,
  planted larger targets and small scaled TF25-type
  windows. Test translated starts, both orientations,
  odd steps, multiple hits, empty clips, shortened
  ends and intentionally wrong approximations.
  Require exact agreement. No training or large
  labels. Use one low-priority offline M4 thread
  and integer or rational arithmetic for inequalities.

### Refinement before the first run

Test both choices of tangent on the same
rectangles. With the free axis replaced,
the ordinary step is its derivative at the
left endpoint. With the normal axis replaced,
take its derivative at the upper endpoint
of the normal range. Test each by four
general-modulus clipped sums. A zero quadratic
coefficient along the line requires a linear
clip. For the lower estimate take
\(B=2^{\lfloor(k-18)/3\rfloor}\) so
\(B^3\le M<8B^3\). Bound the number of
origins served by one arbitrary real line
using strict convexity of the gap between
that line and the arc. Test the enlarged
constant on a prime-researcher's explicit
family of triangles. Distinguish the two
tangent conventions in the lower result.

### After the first replay

The two tangent choices and all integer
comparisons passed. Test a stronger distinction
between raw records and equality endpoints.
Use free-axis blocks of fixed dyadic length
\(U=2^{55365465}\), retaining the original
block origin at a clip. Count on the entire
signed plane before applying the angular cut.
For each free orientation take one tile of
\(L\) normal indices and \(\Omega\) consecutive
blocks, where \(L=2^h\Omega\). Use the
local density proposed by a prime-researcher.
For genuine equality test the nonsingular
binary conic. For each tangent count condition
on whether its derivative vanishes at a prime.
Check exact local factors through odd prime
squares and full tiles with a truncated final
period in the block coordinate. Price even
the coincidences at displacement zero.
Challenge the use of a freely rotating origin
by forcing every tangent start into one
inadmissible residue, at five for the
\(F\)-tangent and three for the \(G\)-tangent.
Compare to true prime inputs by positive norm
counts. Verify the uniform near-miss estimate
on scaled arcs and track the costs of looking
for the surviving records.

Also bound the probability that any genuine
witness lies in a short list of spatial blocks
per position. Include an encoder of the raw
words followed by queries that can change
course on a hit. Use \(2^{67}\) blocks per
position, then test the bit allowance for a
joint message. Count small blocks against
every origin, including translated ones.

## Result

Both curvatures and both tangent errors can
be counted on **one lattice line per block**.
The whole signed norm takes \(O(M^{2/3})\)
blocks per label, with polynomial bit cost
per block for \(M=2^{166096402}\). The procedure
returns the integer multiplicity including
the cases with no hit. It is slower at the
leading exponent than the [earlier shared
mixed-modulus scan](prime_norm_window_blocks.md).

Two size estimates explain the obstacle.

* Even with adaptive block lengths on a fixed
  positive arc, either the block count or the
  number of straight lines needed to cover
  all changed prefix records is of order at
  least \(M^{2/3}\). This holds for every
  physical target. Consecutive prefix counts
  erase the interior records identically.
* After taking the difference, the true
  representation count and each fixed-grid
  tangent count average **less than 9.39**
  apiece per label on the original wheel.
  This counts full-plane endpoints before
  parity cancellation. Even a large collection
  of preselected angular blocks has negligible
  probability of containing a true hit. A
  shortcut would have to locate hits from
  the input or sum them implicitly.

### Law

Use the [original repeated wheel](prime_norm_window_projection.md).
Set
\[
 \begin{aligned}
 k&=166096420,\quad m=k-18,\quad M=2^m,\quad H=2k,\\
 L&=2^h\Omega,\quad B_0=2^{k+378}=2^{396}M,\quad Q=LB_0,\\
 T_{ij}&=A_*+L a_i+Qj,\quad N_{ij}=32T_{ij}+31 .
 \end{aligned}
\]
There are 15 independent uniform \(a_i<B_0\)
and \(2^{22}\) high slots per word. With
\(w_\Omega\) the bit length of the odd
wheel, the [definition of the proof depth](prime_norm_cyclic_guards.md)
gives \(h+w_\Omega\in\{k-462,k-461\}\).
Thus \(2^{k-463}\le L<2^{k-461}\) and
\(Q\ge2^{H-85}\). Also \(h\ge110944625\)
and \(\Omega<2^{55151334}\). All targets
satisfy \(M^2/4\le T<M^2/2\) by integrality
and the shortened label interval. Count
\[
     G(r)+F(t)=T,\qquad G(r)=2r^2+r,\quad F(t)=24t^2+9t .
\]
The [signed norm identity](prime_norm_window_batch.md)
counts every positive representation once
in the centered rectangle of lengths \(M,M/2\)
at these targets. Read the parities in the
fixed order and retain the first set position.

## Computing the joint line

For \(G(r)\le T/2\) use \(G\) as the free
coordinate, otherwise use \(F(t)<T/2\).
For each axis split at zero into indices
\(z\ge0\) and negative indices \(-z,\ z\ge1\).
In either orientation write the free polynomial
as \(f(z)=az^2+cz\) and the other as
\(g(v)=Av^2+Cv\), with signs included in
the linear coefficients. They are increasing
on these branches. The inverse giving the last
nonnegative index below a level uses an
integer square root and a directed division.
Lower bounds on negative branches are imposed
separately.

Use \(n\) consecutive free indices starting
at \(z_0\). Restrict \(v\) to the integers
on its branch with
\[
       T-f(z_0+n-1)\le g(v)\le T-f(z_0).
\]
Skip empty ranges. Write the upper end as
\(v_0\), the lower as \(v_0-J\). Use
\(x=z-z_0,\ y=v_0-v,\ c_1=f'(z_0),\quad
D=g'(v_0),\ K=T-f(z_0)-g(v_0)\).
Both slopes are positive odd integers.
The exact condition is
\[
           p=K-c_1x+Dy=ax^2+Ay^2 .
\]
For a free-axis tangent omit \(ax^2\), for
the other tangent omit \(Ay^2\). All equalities
and every changed prefix at \(T,T-1\) are in
the **same** strip
\[
          0\le p\le W=a(n-1)^2+AJ^2 .
\]
For example at level \(T-e,\ e=0,1\), the
range counted by the free tangent but lost
upon restoring curvature has
\(Ay^2+e\le p< ax^2+Ay^2+e\). The upper
endpoint is strict. The common interior of
the two error sets cancels when subtracting
the prefix counts. Their signed difference
is the tangent equality count less the
true equality count. The fixed rectangles
were constructed for equality at \(T\).
All four prefixes in the comparison use
those same rectangles.

### Diameter and line recovery

We have \(D\ge\sqrt{2AT}\) because \(g(v)\ge
T/2\) throughout the rectangle. The free
derivative is at most \(\sqrt{2aT+c^2}\).
The mean value theorem gives
\[
       AJ^2 \le (a+c^2/(2T))(n-1)^2\le2a(n-1)^2
\]
for \(T\ge2\). For \(T=0,1\) take the direct
single hit. At the registered length
\[
  n\le1+\left\lfloor
       \left(\frac{\lfloor\sqrt{2AT}\rfloor-1}{3a}\right)^{1/3}
       \right\rfloor
\]
we obtain \((n-1)W<D\). For \(n=1\) the
nonempty normal range is a singleton and \(W=0\).
The common physical length \(U=2^{55365465}\)
also works since \(3a\le72\), \(128U^3=M\)
and \(D\ge M\).

For each column, \(p=(K-c_1 x)\bmod D\)
is the only possible residue. Intersect
\(0\le x<n\) with
\[
                  -D<c_1x-K\le DJ
\]
to enforce \(0\le y=\lceil(c_1x-K)/D\rceil\le J\).
On this interval count the residues below
\(W+1\) by two [affine floors](pell.py).
All points in the \((x,p)\) rectangle are on
a lattice of determinant \(D\). Twice the
area of any inscribed triangle is at most
\((n-1)W<D\), so all are collinear. The
[strip selector](prime_norm_window_floors.py)
bisects the prefix counts twice to get the
first point and step, allowing an empty
or singleton result. Consecutive points
generate the lattice on the line by convexity.
Recover \(y=(p-K+c_1x)/D\) at the first
point and use its induced increment.

Along the resulting arithmetic progression,
\(ax^2+Ay^2-p+e\le0\) is one integer quadratic
clip. A missing curvature can make the
leading coefficient zero, requiring a linear
or constant test. Evaluate with \(e=0,1\)
and take the difference. For an independent
check of either tangent the substituted axis
is a finite progression of length \(l\),
start \(s_0\), positive step \(d\) after
orientation. The other polynomial \(f_1\)
on its signed interval gives a prefix at \(R\)
of
\[
       C_{f_1,d}(R-s_0)-C_{f_1,d}(R-s_0-ld),
\]
using the [clipped floor sum](prime_norm_window_floors.md).
Its affine tangent and line correction work
for arbitrary positive moduli. The joint
line computes the same differences without
a separate quadratic sum.

### Real work and a failed larger block

Per rectangle use a constant number of
integer square roots plus \(O(1+\log n)\)
affine sums on \(O(k)\)-bit arguments. The
line need never be written out. Scanning
both free lengths and the two normal signs
gives at most \(3M/U+8<2^{110730939}\)
rectangles per position at the common width.
The positive \(F\) arc below by itself forces
at least \(M/(32U)=2^{110730932}\) block
visits per position for this full traversal.
Even writing one bit per such block for
one position at 320 GB/s takes more than
\(2^{110730865}\) years. Computing all
62,914,560 addresses separately multiplies
the traversal accordingly.

A prime-researcher constructed noncollinear
**equality errors** in enlarged blocks. Here
are four rows with increasing free coordinate,
using the native signed coordinates for the
normal. Write \(a_0\) for the normal coefficient,
\(b_0\) for the other, and \(\sigma\) for the
normal derivative sign.

| \(a_0\) | \(\sigma\) | \(p_0\) | \(l\) |
|---:|---:|---:|---:|
| 2 | 1 | 17 | 99 |
| 2 | −1 | 17 | 97 |
| 24 | 1 | 1 | 177 |
| 24 | −1 | 1 | 159 |

Put \(p=p_0+576j,\ q=2p+1,\ S=pq(p+1)/6\).
Choose free origin \(u\) and normal origin
\(v\) by the derivatives
\[
 f'(u)=S,\qquad g'(v)=\sigma(lS+a_0(p+q(p+1))).
\]
The table gives integral origins by substitution
modulo \(2b_0,2a_0\). Take
\(T=f(u)+g(v)+6S\). Three normal/free offsets are
\[
 (0,6),\quad (-\sigma p,6+lp+6a_0),\quad
 (-\sigma q,6+lq+12a_0).
\]
Their determinant has magnitude \(6a_0\).
Substitution gives \(g(v+x)+f(u)+Sy=T\)
at all three. Restoring \(b_0y^2\) removes
every one. The normal energy dominates since
\(l^2 b_0>a_0\) and the endpoint displacements
are \(O(p)\) while \(u,|v|\) grow as \(p^3\).
They occur in a block of length \(O(T^{1/6})\)
with a larger constant. These examples have
\(T=3\bmod6\). They test unrestricted merging
on the signed charts, with no TF25 wheel
requirement.

## Lower bound for listing prefix corrections

For every physical \(T\) consider
\(I=[M/32,M/16)\) on the positive free
\(F\) branch, and write
\(R(t)=(\sqrt{1+8(T-F(t))}-1)/4\) on
the positive \(G\) branch. All of this arc
uses \(F(t)<T/2\). Let
\(B=2^{\lfloor m/3\rfloor}=2^{55365467}\),
so \(B^3\le M<8B^3\). Substitution gives
\[
 \begin{aligned}
 .27M&<R<.49M,\qquad .74<|R'|<3,\\
 R'&=-(48t+9)/(4R+1),\qquad
 20/M<-R''=(48+4R'^2)/(4R+1)<84/M .
 \end{aligned}
\]

For an integer origin \(t\in I\) use a
reduced Dirichlet approximation \(p/q\) to
\(R'(t)\), \(1\le q\le B,\ |qR'-p|\le1/B\).
For \(q<B/4096\) there are at most \(5q\)
possible numerators. Each interval of slopes
pulls back to at most \(M/(10qB)+1\) integer
origins by the lower bound on \(-R''\). Thus
fewer than \(M/8000\) origins admit any
such small denominator. At every remaining
origin the \(q\) fractions
\(\{R(t)+jp/q\}\), \(0\le j<q\), are a
rotated mesh of step at most \(4096/B\).
Choose one between \(1-4098/B\) and \(1-2/B\).
Provided \(t+j\in I\), the slope error is
at most \(1/B\), and concavity contributes
between \(-42B^2/M\) and zero. With
\(t'=t+j,\ r=\lceil R(t')\rceil\) this gives
\[
  1/B\le r-R(t')\le4141/B,\qquad
  0<G(r)+F(t')-T<8300M/B<66400B^2 .
\]
The excess is an integer. This construction
uses real analysis to count sites, with no
algorithmic need to compute the derivative
on the full arc.

Allow an arbitrary partition of the free
indices into consecutive blocks, even chosen
from the full target. For a free-axis tangent
if fewer than \(M/(8192B)\) blocks meet \(I\),
discard the first \(64B\) and last \(B\)
origins in each intersection. For a normal
tangent use \(M/(65536B)\) blocks and
\(512B,B\) instead. In either case at least
\(M/64\) good origins survive, after charging
the short denominators and endpoints. Now
\(t'\) is in the same block. The rounded
\(r\) fits its true normal range because
the root decreased by more than one from
the start and remains at least the terminal
root.

* In the first case the tangent loss at the
  constructed point is at least
  \(24(64B)^2>66400B^2\).
* In the second case the normal upper end is
  greater than \(r+370B\) by the lower bound
  on \(|R'|\) over the preceding \(512B\)
  sites. Thus the loss exceeds
  \(2(370B)^2>66400B^2\).

For both conventions each point is counted
by the tangent and missed by the true curve
at **both** prefix levels. At most \(B\)
origins give the same site, so there are at
least \(M/(64B)\) distinct such records.

There is a stronger cost for covering the
records by whole real lines in the original
\((t,r)\) plane. For a nonvertical line
\(\ell\), the difference \(\ell-R\) has
second derivative at least \(20/M\).
The set where it lies between zero and
\(4141/B\) splits into at most two monotone
pieces. On each, integrating the derivative
from the end of smaller absolute slope gives
length at most
\(\sqrt{2(4141/B)M/20}<58B\).
Widen each piece by \(B\) to count possible
origins and round outwards. Fewer than
\(120B\) origins are served per line. A
vertical line serves at most \(B\). Thus
at least \(M/(8192B)\) lines are necessary
in the case of few blocks. For the free
and normal conventions the smaller of the
respective block and line thresholds is
\(2^{110730922}\) and \(2^{110730919}\).
All the chosen records **cancel** before the
final parity. The lower bound applies to
representations retaining the prefix errors.

## Mean number of surviving endpoints

The next count uses only the arithmetic
progression law of a single TF25 label. Use
the entire integer plane. In the tangent
case use blocks aligned independently of
the target on the free axis, width \(U\).
Signs can have different offsets and run
outward starting at 0 and \(-1\), respectively.
At a shortened end retain the original tangent.
The full-plane count bounds any angular
restriction with the same tangent. The
other-axis tangent with a target-dependent
origin in the preceding algorithm needs a
separate count.

Let \(N_0=32A_*+31\), and \(\chi_p\) be
the Legendre symbol. For each column in
the table let \(C\) denote the product of
its factors over the **distinct** odd wheel
primes. An endpoint is a true or tangent
equality counted with multiplicity before
collapsing parities.

| Prime | True | Free \(F\) tangent | Free \(G\) tangent |
|---|---:|---:|---:|
| 3 | 2 | 2 | \(2/3\) |
| \(p>3\) | \(1-\chi_p(-3)/p\) | \(1+\chi_p(N_0)/p\) | \(1+\chi_p(3N_0)/p\) |

To see the true factor, complete the squares
to \(4(4r+1)^2+3(16t+3)^2=N_0\) modulo
each odd prime power. For \(p>3\) the
unit conic has \(p-\chi_p(-3)\) points
modulo \(p\). This follows from the quadratic
character sum \(\sum_x\chi_p(x^2-c)=-1\)
for \(c\ne0\), obtained by counting pairs
of product \(c\). Every lift step multiplies
the count by \(p\) since the gradient is
nonzero. At three there are two simple
normal choices in \(r\) for each \(t\).

For either tangent average the starting
index over one complete residue system,
and the displacement over one complete
cycle. With probability \(1-1/p\) at
\(p>3\) the free derivative is a unit.
Then every normal value permits exactly
one displacement modulo the prime power.
Otherwise the free square vanishes modulo
\(p\) and the tangent is constant there.
The normal has \(1+\chi_p(N_0)\) or
\(1+\chi_p(3N_0)\) choices, respectively,
each lifting uniquely for every displacement
since \(N_0\) is a unit. At three the \(F\)
tangent leaves two simple \(G\) roots. For
the \(G\) tangent the exceptional third of
starts gives \(G=1\bmod3\) with zero slope
and no solution, whereas the other slopes
are units. CRT multiplies the averages. For
a fixed free index and the low target bits
there is exactly one normal residue modulo
\(2^h\) by the odd difference quotient.

### From local factors to the actual interval

Tile the plane by \(L\) consecutive normal
indices and \(\Omega\) consecutive free blocks.
Use disjoint half-open unit cells for area
accounting. Block starts permute the odd
residues since \(U\) is a power of two.
The number of sites satisfying the target
congruence modulo \(L\) in one tile is exactly
\(U\Omega C\) for the true conic and within
relative \(\Omega/U\) of \(U\Omega C\)
for the tangent. For the latter, decompose
the displacement into complete odd periods
and at most one partial period. All counts
are nonnegative. At displacement zero the
two laws coincide at exactly \(\Omega C_{\rm true}\)
sites per tile by the complete cycle of starts.

The whole true annulus for one high slot
is given by \(T_0\le G+F<T_0+Q\) where
\(T_0=A_*+Qj\). Its real area is
\(\pi Q/\sqrt{48}\) by completing the two
squares. On congruent integer sites membership
in this band picks exactly one low word.
For a tangent replace \(G+F\) in that test
by the tangent energy. Its difference from
the true value is at most \(24U^2\). A tile
side is at most \(L\) because \(U\Omega<L\).
A tile meeting the band under either rule
lies inside \([-2M,2M]^2\) from the positive
quadratic coefficients, \(L<M/2^{443}\)
and the tangent error. The true energy
variation is at most \(128ML\) by the
derivative bounds there. Thus
\(128ML+24U^2<2^{-300}Q\).

The union of tiles contributing any site
is inside the annulus expanded at both ends
by \(\epsilon Q,\ \epsilon=2^{-290}\).
Every tile meeting the correspondingly
contracted real annulus is wholly valid for
the band test. Divide the two areas by
\(LU\Omega\), multiply by the tile counts
and divide by \(B_0\). Consequently the mean
for each law is
\[
           \frac{\pi C}{\sqrt{48}}(1+\theta),
                \qquad |\theta|\le2^{-280}.
\]
Use \(C_{\rm true}/U\) in place of \(C\)
for the common zero-displacement sites.
At any other displacement the energies differ
strictly. The mean symmetric difference in
site records is the sum of both means less
twice the common mean. Different sites at
the same label can still cancel in parity.

Since \(C\le2\prod_{p>3,\ p\mid\Omega}
(1+1/p)<2\cdot31/3\) by the [wheel bound](prime_norm_prefix.md),
all three means are below **9.39**.
This result uses no hypothesis on primes
at the target size.

### Why alignment and selection matter

Deliberately choose starts congruent to two
modulo five for \(F\), with lengths divisible
by five. Both the free derivative and
\(16t_0+3\) vanish there. Tangent equality
would require \(N=4(4r+1)^2\bmod5\),
impossible for \(N=2\bmod5\). Likewise
starts at two modulo three for \(G\) give
constant tangent energy one there while
\(F\) and \(T\) vanish modulo three. Clip
any first or last block after fixing its
origin. These grids have no tangent hits.
Restoring curvature then contains the
whole true equality answer.

For a single prechosen interval of at most
\(U\) free indices, the total number of
normal solutions modulo \(\Omega\), summed
over the free indices, is at most
\((U+\Omega)C_{\rm true}\) by complete
periods. At a fixed free index each such root
lifts to one normal class modulo \(L\).
Even using the entire normal axis of length
at most \(M\), division by \(B_0\) gives
a hit probability at most
\[
        (U+\Omega)C_{\rm true}(M/L+1)/B_0
             < 2^{-110730883}.
\]
For the actual angular split, at each eligible
normal point \(|g'|\ge\sqrt{2AT}\ge M\).
The intersection of each monotone branch
with the band and the angular restriction
is an interval of length at most \(Q/M\)
because the eligible energy has a fixed
lower bound. Thus replace \(M/L+1\) by
\(2(Q/(ML)+1)\). The resulting upper is
below \(42U/M<2^{-110730931}\).

Even with \(2^{67}\) blocks per address,
at fewer than \(2^{26}\) addresses, the
probability of obtaining any true angular
witness is below \(2^{-110730838}\).
For a joint input message of \(d\) bits
before selection multiply by \(2^d\) by
union over possible messages. This applies
to a policy that changes subsequent blocks
using only feedback about true hits. Until
the first one its path is the all-miss path.
The bound concerns locating witnesses with
these queries. It leaves policies reading
the full input, richer feedback, aggregate
identities and prime predictions that require
no witness open.

## Search cost and checks

The original TF25 law has zero prior exclusions
and no added sieve. Under Dirichlet GRH
each slot has more than \(2^{k+355}\)
proof-eligible prime words. The [fourth-moment
calculation](prime_norm_window_batch.md)
gives .50252594 conditional on a timely true
bitmap after false marks, distance and .002002
execution loss, or .50052594 with a further
.002 joint reader loss. The arc traversal
exceeds the budget. With one M4 thread,
one T4, 75 reserve days, three setup hours,
311,431,497 streamed input bytes, 20 seconds
per input, two seconds per handoff and four
.001-second actions per position, a reusable
524,288-byte bitmap suffices. Each [trace-three
proof and independent signed replay](prime_cube_compact.md)
uses at most 553,440,983 squares at .0066899224
seconds and 774,689,161 linear steps at zero
to .001 seconds. The remaining acquisition
budget is 15,838,878–17,388,257 seconds.
The arithmetic results give no new measured
prime enrichment.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_arcs.py
~~~

The [replay](prime_norm_window_arcs.py)
uses seeds 229, 2291 and 2292. These exact
identity checks have no trained model,
holdout tuning or prize-size label tests.

* All 4,097 integer targets, including 506
  with multiple representations, and 48
  planted cases agreed. The independent
  positive chart checked 1,366 labels.
  Across 54 miniature windows all 432
  parities and first selections agreed,
  including one blank window.
* The audit used 59,336 finite progression
  comparisons, 642 lines with multiple hits,
  222 linear clips and 4,916 cumulative losses.
  In the free case 2,073 interior errors
  canceled. The two uncorrected tangent
  equalities were wrong in 237 and 59
  rectangles respectively. Using the strict
  inequality at the upper level lost a hit
  in 229 rectangles. Enlarging the width
  gave 16 triangles with 48 removed hits.
  A prime-researcher independently verified
  72 shifted hits across eight sign and
  coefficient combinations.
* The 72 scaled slope tests found strict
  interior corrections for both conventions
  and both signs. The local products matched
  728 tests including prime squares, with
  364 independent checks by a second
  prime-researcher. The first full-tile test
  also paired an axis with itself, outside
  the conic formula. After correcting the
  pairing all 40 tiles and 648 shifted blocks
  passed. Partial periods changed 20 tangent
  totals. The two forced alignments blanked
  334 labels each, including 119 primes by
  FLINT and 131 odd true counts.
* Four offline M4 runs and the previous
  floor replay used 5.94 CPU seconds, 6.30
  summed wall seconds and 159,629,312 bytes
  peak RSS. Replacing large powers in a
  bound check by the sufficient 60-bit
  inequality reduced the final arc run to
  55,181,312 bytes. After sharing the strip
  selector every previous floor replay metric
  agreed exactly. Agent controls are separate.
  No GPU or cloud use.
