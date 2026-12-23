# Shifted norm levels and parity on the boundary

## Protocol · 2026-12-19

Extend the [common-argument path test](prime_norm_half_flow.md)
to arbitrarily shifted norm arguments. Include shifts
whose coordinates are multiples of very large powers
of two. Permit arbitrary Boolean combinations of
integral rational residues and access to both low
coordinate words. Count the total degrees across
the whole menu. Test every bit of the mixed answer
under a single draw, including cancellations and
coincident labels. Use no model fitting or estimates
of prime frequencies from reduced labels.

* For a nonzero **summed** bit, compare the edge
  equation with a vertical translate. Count seam
  crossings after projecting to the dyadic torus.
  Try to force a path of the full modulus length
  without a probabilistic separation hypothesis.
  Check an even sum and a point too close to the
  boundary as controls. On a toy grid use every
  subset of eight interior positions, including
  positions on top of one another after translation.
  Add a square circulation or two, and check the
  projection by independently removing cycles.
* At any origin of a changed edge some shifted
  norm must occupy a residue where a polynomial
  has nonzero local degree. Compare the adjacent
  intersection argument with short repeated visits
  to the **same** shifted level. Test a fully aligned
  pair, an enormous offset and a linear level as
  adverse cases. Check all torus levels through
  side 64, all nonzero displacements via ordered
  pairs and the short-pair estimate at each eligible
  power-of-two block size. Aim for a deterministic
  total degree above \(2^{55000000}\) when the
  pointwise equality is needed only modulo two.
* Price the four endpoint sums themselves. Try
  finding the only pairs that can fail to cancel
  by local degree splitting and inverse permutation,
  without expanding the complete sides. Use both
  coordinate directions, lengths 8 through 128,
  shifted scalar equality masks, the regular
  quadratic formula, nonlinear Boolean gates,
  signed endpoints and modular wrapping. Include
  controls dropping a side-pair member or giving
  the aggregate one extra high coordinate bit.
  Verify the physical constants without constructing
  any large index. A symbolic degree lower bound
  by itself prices only explicit representations.

## Result

**Every odd rectangle sum needs total degree above
\(2^{55365467}\)** in the shifted-menu model below.
The statement holds deterministically, including
when a single level can carry two consecutive edges,
when shifts agree modulo enormous powers of two and
when different terms cancel. It does not assume
spatial isolation of the true points, GRH or any
independence of prime flags.

There is a complementary constructive result. For
a given menu of total degree \(D\), at most **\(8D\)
endpoint evaluations** suffice to obtain the entire
boundary parity. Finding them takes local polynomial
splits and at most \(4D\) scalar inversions by precision
doubling. The obstruction is producing small potentials
whose divergence has the desired parity.

### Model

Use the [finite signed grid](prime_norm_half_quotient.md)
at \(k=166096420\), with
\[
 \begin{aligned}
 -2^{k-3}\le r<2^{k-3},\qquad &-2^{k-4}\le s<2^{k-4},\\
 E(r,s)=G(r)+H(s),\qquad
 &G(r)=2r^2+r,\quad H(s)=24s^2+9s .
 \end{aligned}
\]
Take any binary sum \(f\) of true slot indicators
\([E(r,s)=(N_i-31)/32]\). The labels satisfy
\(N_i<511\cdot 2^{2k}/512\). Set
\[
                  L=2^{k-13}.
\]
Look for two edge bits \(P,Q\) satisfying on this grid
\[
 f(p)=P(p)+P(p+e_1)+Q(p)+Q(p+e_2)\pmod2.                 \tag{1}
\]
Each edge bit may be an arbitrary Boolean function of
both coordinates modulo \(L\) and of a list of tests
\[
               R_j(E(p+a_j))\pmod2 .
\]
Allow arbitrary shifts \(a_j\in\mathbb Z^2\) and rational
functions \(R_j\) with defined, integral 2-adic values
at the evaluated arguments. Count the sum \(D\) of all
numerator and denominator degrees across the menu, with
a common test available to both functions. The shifts,
coefficients and Boolean functions may be selected after
seeing the complete input. This also permits adaptive
use of a fixed menu, charging every available test once.
A change of shift is a separate test. The only dependence
on the evaluation point beyond the named tests is via
the two low coordinate words. The bound does not address
an arbitrary rational function of \(r,s\) directly.

Constant tests can be absorbed in the Boolean functions.
For a nonzero polynomial, the [local degree lemma](prime_norm_half_quotient.md)
bounds the number of residues modulo any power of two
where the valuation can vary by its degree. A zero
local degree means the polynomial has constant valuation
on that ball. Thus each test has at most its total degree
in exceptional scalar residues modulo \(L\). Where both
polynomial valuations are constant an integral quotient
has constant parity. In particular, whenever an edge bit
changes after translating by \((0,L)\), its origin \(p\)
has at least one label
\[
         (a_j,c),\qquad E(p+a_j)=c\bmod L,                 \tag{2}
\]
where \(c\) is exceptional. There are at most \(D\) such
labels for the entire calculation. If \(D=0\), all edges
are periodic and the boundary pairs cancel directly.

## Why an odd answer forces a long path

Assume the full sum of \(f\) is odd. Write \(S\) for its
support, after cancellations. All members of \(S\) have
horizontal distance greater than \(L\) and vertical
distance greater than \(2L\) from the grid boundaries.
Indeed \(x=1+4r,\ y=3+16s\) obey
\(4x^2+3y^2=N_i\), so
\[
 |x|<(1-2^{-10}-2^{-22})2^{k-1},\qquad
 |y|<3\cdot2^k/4 .
\]
The first estimate follows by squaring the coefficient
and comparing to \(511/512\). These margins include
the one-unit endpoint rounding.

Add (1) to its translate by \((0,L)\) on the intersection
of the two grids. As in the [original path proof](prime_norm_half_flow.md),
draw a horizontal edge from \(p\) to \(p-e_1\) for a
changed \(P\) bit and a vertical one to \(p-e_2\)
for changed \(Q\). Include the exterior endpoints
needed to supply all boundary edges. Within the
intersection the odd vertices are precisely
\(S\mathbin{\triangle}(S-(0,L))\). All these vertices
are at least \(L\) steps from any exterior endpoint.

Retain all components touching an odd vertex of the
intersection. If one reaches an exterior endpoint,
a simple path of at least \(L\) edges joins such a
vertex to the exterior. The first \(L-1\) edges have
distinct vertices modulo \(L\) in the two coordinates
together, since every nonzero coordinate difference
has magnitude below \(L\).

Otherwise project the retained graph to the torus
\((\mathbb Z/L)^2\), canceling duplicated edges in
pairs. Every degree is even, because \(S\) and
\(S-(0,L)\) have the same projection. The parity of
vertical edges crossing the seam between residues
\(L-1\) and zero is
\[
 \begin{aligned}
 \sum_{\text{odd vertices }(r,s)}
               \lfloor s/L\rfloor
  &\equiv \sum_{(r,s)\in S}
       \left(\lfloor s/L\rfloor-\lfloor(s-L)/L\rfloor\right)\\
  &\equiv |S|\equiv1\pmod2 .
 \end{aligned}
\]
For the first equality, sum the floor differences
over the original edges. Each interior value appears
with its degree as multiplicity. The edge differences
detect exactly the seam before projection, and canceled
edges make no net contribution. Point overlaps also
cancel. This avoids any bound on the number of sources.

An even finite graph decomposes into simple cycles.
Some cycle has odd seam count. Lift it from the torus
by its unit edge directions. Its vertical displacement
is an odd multiple of \(L\), so its length is at least
\(L\). Take the first \(L-1\) edges. Each surviving
edge has at least one original lift, and its origin
modulo \(L\) is fixed by the orientation convention.
Consequently (2) holds for these origins just as it
does in the exterior case.

In either case the \(L-1\) edges have at least \(L/2\)
distinct origins, as each vertex can supply only two
edges. Two appearances of a single origin must be
consecutive by simplicity of the path. Collapse such
repetitions. Each successive origin differs from its
predecessor in either coordinate by at most one modulo
\(L\). This follows from the three possible displacements
up to sign, \((1,0),(0,1),(1,-1)\).

## Aligned levels and the short-pair count

A bound on intersections of **different** shifted levels
alone fails. For adjacent \(p,p+e_1\), the tests with
shifts \(a\) and \(a-e_1\) see exactly the same argument.
Adding multiples of \(L\) to that second shift leaves
the argument unchanged modulo \(L\). Thus even one
pair of labels can allow \(L\) consecutive-origin pairs
over the whole torus. Assigning a different shift at
every step can carry an arbitrary long prescribed route
by keeping the translated argument fixed.

Instead count nearby occurrences of the **same label**.
Set \(B=2^{55365467}\), so \(L=64B^3\), and suppose
\(D\le B\). Assign a witnessing label to each of the
first \(L/2\) distinct origins. Split this sequence into
disjoint blocks of \(2B\) origins. Each block has at
least \(B\) unordered equal-label pairs, since all but
at most \(B\) entries repeat an earlier label in that
block. In total there are at least \(L/4\) such pairs.
All have a displacement \((u,v)\) with
\(|u|,|v|<2B\) using short signed representatives.

For each label, translate both origins by the same
\(a_j\). They now lie on a single level \(E=c\bmod L\).
Both \(G,H\) preserve dyadic valuations of differences.
Thus a nonzero displacement must have
\(\nu_2(u)=\nu_2(v)=j\), and both components are
nonzero. Orient the pair by \(u>0\), and write
\(u=2^j u_0,\ v=2^j v_0\). Subtract the two norm
congruences to get
\[
 u_0(4r+1)+v_0(48s+9)+2^j(2u_0^2+24v_0^2)
                   =0\bmod L/2^j .
\]
On \(E=c\), the residue \(s\) is a unique function
of \(r\) modulo \(L\), preserving dyadic distance.
Comparing two starts in the displayed congruence,
the \(4u_0\) term has exactly two fewer factors of two
than the \(48v_0\) term whenever the first-coordinate
difference is nonzero modulo \(L\). Hence all starting
\(r\)'s agree modulo \(L/2^{j+2}\). There are at most
\(4\cdot2^j\) starts for this oriented displacement.

For \(0\le j\le\log_2 B\) there are \(B/2^j\) choices
of \(u\) and \(2B/2^j\) choices of \(v\). Thus each
label permits fewer than
\[
          \sum_{j\ge0}\frac{2B^2}{4^j}\,4\cdot2^j
                         =16B^2
\]
pairs. The strict inequality comes from the finite
cutoff. Distinct path origins are distinct modulo \(L\),
so the blocks cannot reuse an unordered pair. Over all
labels there are fewer than \(16B^3=L/4\) pairs, a
contradiction. This proves
\[
                         D>2^{55365467}.
\]
The argument allows arbitrary integer translations
without a separate high-valuation exception. The
linear level \(r+s=0\bmod L\) fails the short-pair
bound because the displacement \((1,-1)\) works at
all \(L\) starts. That control tests the role of
quadratic curvature.

## Computing the boundary if a small menu is given

After summing (1), only the two endpoint columns of
\(P\) and two endpoint rows of \(Q\) remain. On any
such side the variable coordinate ranges over \(2^h\)
consecutive integers, where \(h=k-3\) or \(k-2\).
Pair the first half with the second at gap \(T=2^{h-1}\).
The low-coordinate logic agrees on each pair since
\(L\mid T\). A pair cancels unless some test is on
an exceptional scalar residue **modulo \(T\)**.

For each polynomial of degree \(d\), begin at the
whole residue space. Split only the balls of positive
local degree, recording these balls at depths \(k-4\)
and \(k-3\). At a given depth at most \(d\) continue
by the local degree lemma. The tree inspects at most
\(1+2(k-3)d\) nodes per nonconstant polynomial.
For integer coefficients of at most \(b\) bits,
computing the normalized coefficients at an inspected
node of depth \(t\) directly uses \(O((d+1)^2)\)
integer operations by repeated Horner substitution.
The expanded coefficients have at most
\(b+d(t+1)+\lceil\log_2(d+1)\rceil+2\) bits by the
binomial expansion. Clearing rational coefficients,
coefficient generation and the supplied shifts also
have to be paid for.

For each surviving scalar residue subtract the fixed
coordinate term, invert \(G\) or \(H\) modulo \(T\),
and subtract the variable-coordinate shift. The
inverse uses the [odd derivative lift](prime_norm_half_jump.md)
from one bit by precision doubling. The resulting
class has exactly one representative in the first
half. Deduplicate the positions and XOR the two
actual endpoint values at each retained pair. This
needs at most \(4D\) inversions and \(8D\) evaluations
of the supplied Boolean functions over the four
sides, including all arithmetic for their atoms.
The exact evaluations may need more precision than
the class search, especially for huge shifts.
No score credit assumes these costs vanish.

## Scale and replay

At one bit for each degree in dense tables, the
proved minimum would cost over \(2^{55365400}\)
years at 320 decimal GB/s. This does not bound the
cost of a succinct high-degree representation or
a direct computation of the sum without potentials.
The [natural-address design](prime_norm_half_quotient.md)
retains the conditional floor .5024741660 only if
the complete answers are acquired. It has \(2^{23}\)
raw positions on the TF25 wheel, over \(2^{k+377}\)
eligible prime anchors per slot at every slope under
Dirichlet GRH and zero prior exclusions. One T4
deterministic primary and independent signed replay,
75 days reserve, input, setup and per-slot charges
leave 16,196,707–17,719,841 seconds for acquisition
and all remaining work. On an all-zero reply this
design proposes the first B slot. The chance of
that slot being prime is at most
\(.2811039304/2^{21}<1.341\cdot10^{-7}\) under
the [same single-slot bound](prime_norm_half_mix.md).
The geometric-address design aborts on an all-zero
answer. No speed improvement over the [direct
calendar](prime_near_precision.md) was established.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_align.py
~~~

The [replay](prime_norm_half_align.py) verified 768
torus panels including 192 with overlap. Independent
cycle removal found 2,304 cycles with 2,048 odd
windings. Three nonempty even cases projected to
the empty graph. A boundary source can terminate
in one edge. All 882,384 ordered pairs on translated
levels and 1,548 short-pair bounds passed. The
fully aligned offsets allowed all 124 tested
neighbors. There were 65,553 block checks and a
128-point linear counterexample.

The boundary method matched all 60 sides. Its
2,616 local polynomial tests and 180 inversions
left 180 candidate pairs, of which 132 changed.
It used 360 endpoint evaluations instead of
2,976 direct evaluations in this small check.
Dropping one member changed eight answers. One
extra free bit above the period of the paired
positions permitted a missed singleton on all
60 sides. The input checks consumed .33 M4
CPU seconds, .37 wall seconds and 34,209,792
bytes peak RSS. No physical labels, GPU or
cloud work were used. The next test would
allow the rational tests to depend jointly
on both coordinates and examine whether long
exceptional paths can still carry an odd winding.
