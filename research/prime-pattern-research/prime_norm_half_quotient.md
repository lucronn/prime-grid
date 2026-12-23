# Rational interpolation of the mixed answer on the signed box

## Protocol · 2026-12-19

Try to compute just the last [binary Newton coefficient](prime_norm_half_curve.md)
by rational summation over the complete signed rectangle.
Read the [mixed answer](prime_norm_half_mix.md) with natural
binary field addresses, using the full widths \(2^{22}\),
\(2^{21}\), \(2^{21}\). Permit address zero in each group.
Replace the scalar equality at residual \(e\) by
\(z/(e+z)\) modulo two with \(z=2^{2k-2}\). Try to
combine all slots by partial fractions and ordinary
finite differences. Give a second formula defined on
every 2-adic integer. Use coordinatewise reduction only
after rational cancellation.

* Predict one denominator per row for all required
  parity and field sums. Check the signed binomial
  identity over the rationals and the cube cross terms
  over the binary field. Include all \(4^3\) triples
  of anchors \(127+480a\), multipliers 5, 7, 9, 11
  and lengths four, two, two. Compare the scalar read
  with direct positive norms, omitting the cubic cross
  terms as a control. Check the one-bit transition at
  every positive and negative boundary of the finite
  and pole-free formulas on small grids.
* For the [long translated law](prime_norm_half_bases.md)
  hold fixed all inputs except the common block shift.
  Can the joint denominator have fewer roots, counted
  with multiplicity, than active slot addresses?
  Try to prove sharp bounds for a single rational
  vector applied pointwise on the real input grid,
  permitting numerator degree up to \(2^k\). Separate
  the requirement of regularity throughout the 2-adic
  integers. Test the proposed degree accounting down
  the two-adic tree on small integer polynomials and
  on the two exact constructions. Check a high degree
  numerator counterexample and an aliasing example.
* Charge common denominator valuation before cancellation,
  finite endpoints, deterministic primary and independent
  replay. The prime-researcher separately tests rational
  telescoping and analytic summation. Require a priced
  way of doing the full rectangle sum before treating
  the representation as a calendar improvement.

### One-axis test after the rational replay

The independent telescoping calculation treats equality
over characteristic zero. For just parity, test an arbitrary
rational antiderivative in **one** coordinate on the actual
grid. A nonzero jump is isolated on that line because
the other possible jumps agree in their low bits. Test
whether the opposite constant intervals force a denominator
or numerator to vary in every low ball. Include sums of
several quotients. Test all grid parities of reduced
polynomials of degree at most two and all integral
quotients of a small coefficient set on a finite interval.
Check repeated labels, either axis and loss of the bound
with an arbitrary permutation or a boundary jump.

## Rational read on the finite rectangle

**A single common denominator of degree 8,388,607 suffices
for the pointwise 45-bit answer.** This degree is sharp
for the scalar input model below, except on a set of slopes
and anchors of probability below \(2^{-65}\). Requiring a
denominator with no zero in the 2-adic integers doubles
the exact minimum. The small number of factors compared
with the size of the box does not establish a way of
performing its sum.

Use \(k=166096420,\ X=2^{2k}\) and
\[
 \begin{gathered}
 G(r)=2r^2+r,\quad H(s)=24s^2+9s,\quad
 A_i=(N_i-31)/32=A_0+iD,\quad e_i=G(r)+H(s)-A_i,\\
 -2^{k-3}\le r<2^{k-3},\qquad -2^{k-4}\le s<2^{k-4}.
 \end{gathered}
\]
The gap \(D\) here is the physical stride divided by 32.
Each row has its own \(A_0\). By the [signed box](prime_norm_half_curve.md)
all actual points are included and \(|e_i|<z=2^{2k-2}\).
For every integer in that range
\[
            \frac z{z+e}\equiv [e=0]\pmod 2 .               \tag{1}
\]
Indeed a nonzero \(e\) has lower valuation than \(z\).
Throughout, a rational residue means cancel the powers
of two before reduction. Reduce each component separately,
then XOR the results.

With \(u=z/2\) there is also a globally regular formula
\[
     \frac{u(e+u)}{e^2-eu+u^2}\equiv[e=0\bmod z]\pmod 2 .    \tag{2}
\]
For unequal valuations the denominator has twice
the lower valuation. For equal valuations the scaled
denominator is odd while the scaled numerator is even.
In particular the denominator never vanishes on
\(\mathbb Z_2\). Formula (2) is valid for every integer,
including those outside the box.

### Sharing the weights

Use the [binary field of dimension 22](prime_norm_half_tags.md).
In A let the address \(x\) be the ordinary bits of
\(i\) in the polynomial basis. In the two B rows use
the 21 bits of \(i\) with high bit zero and one,
respectively. Zero is a valid output address. The
[mixed decoder](prime_norm_half_mix.md) still credits
an A singleton, empty A and a B singleton, or an A
pair with empty B. In particular, empty A with the
sole B hit at zero gives the all-zero reply. In
this design decode that reply to the first B address.

For \(n=2^h,\ m=n-1,\ x_0=z+e_0,\ 0\le j\le m\)
the identity of rational functions
\[
 \begin{aligned}
 \sum_{i=0}^m(-1)^i\binom mi\binom ij\frac z{x_0-iD}
   &=\frac{(-1)^m z(m!/j!)D^{m-j}}
           {\prod_{i=j}^m(x_0-iD)}                         \tag{3}
 \end{aligned}
\]
follows by comparing residues at all simple poles,
using \(\binom mi\binom ij=\binom mj\binom{m-j}{i-j}\).
Both sides tend to zero at infinity. The full denominator
is shared by multiplying the right numerator by
\(\prod_{i<j}(x_0-iD)\). The signs matter over the
rationals. In parity every \(\binom mi\) is odd and
\(\binom ij\) selects precisely those \(i\) containing
the mask \(j\) by the binary digit rule.

The empty mask gives A parity and single bits give
the address XOR. Write \(x=\sum_a x_a b_a\). Then
\[
 x^3=\sum_a x_a b_a^3+
      \sum_{a<b} x_ax_b(b_a^2 b_b+b_a b_b^2).
\]
Thus A uses \(1+22+\binom{22}2=254\) masked values.
The B rows need 21 and 22. These 297 scalar formulas
assemble into the same 45 bits by binary linear
operations. One may instead use (1) or (2) directly
with the 45-bit vector at each slot as coordinatewise
weights. The first B slot has identically zero weight
and can be dropped before forming a common denominator.
The product over all remaining slots gives degree
\(M=2^{23}-1\) in (1) or \(2M\) in (2). This counts
the common denominator once for the whole vector.

## Lower bound even on the attained scalar inputs

Use the [long translation](prime_norm_half_bases.md).
Freeze the three individual anchors, slope, and accepted
wheel residue. Vary only the common block index
\(0\le l<Z\), \(Z=\lfloor.97X/m_0\rfloor\) with
\(m_0=2^{d+1}W,\ W\) odd. Put \(B=m_0/32\).
Each normalized label is \(c_i+Bl\), now indexing
all rows together. We require the same rational
vector \(P_j(T)/Q(T)\) to give the correct pointwise
bits on every scalar input
\[
           T=G(r)+H(s)-Bl
\]
in this family. Coefficients can use all the frozen
information. Require \(Q\ne0\) at each tested input,
integral 2-adic values there, and numerator degrees
at most \(2^k\). This model permits much larger
numerators than (1) and (2). It does not constrain
a method computing only the final sum, or using
coefficients that vary with \(l\).

With probability exceeding \(1-2^{-65}\), **all**
\(c_i\) occupy distinct residues modulo
\(2^p,\ p=d-4+112\). For rows with different
anchors the probability of equality per pair is
\(2^{-112}\) since \(B/2^{d-4}\) is odd. Within
a row the index difference has valuation at most
21, so any such equality requires that the common
slope multiplier be divisible by \(2^{91}\).
Its uniform interval length is a much larger
power of two. The total exception is at most
\(2^{46-112}+2^{-91}\).

Each active \(c_i\) occurs at some actual input.
Indeed the first \(K=2^{k+400}\) block shifts
have the strictly positive [mean count](prime_norm_half_occupied.md)
at that slot, including the endpoint error. This
argument needs no GRH. Holding the corresponding
\(r,s\) fixed, vary the successful block shift
by steps of \(2^{112}\) in the direction of the
farther endpoint. Since \(Z>2^{k+455}\), at
least \(2^k+1\) further consecutive steps fit.
All resulting scalars remain in the same ball
\(c_i+2^p\mathbb Z_2\). No other \(c_j\) is there.
Thus a coordinate active at \(i\) must give one
followed by at least \(2^k+1\) zeros on this
arithmetic progression.

### Counting degrees on disjoint balls

For a nonzero polynomial \(Q\) on \(a+2^t\mathbb Z_2\)
substitute \(a+2^t y\), divide out the smallest
coefficient valuation and take the degree of the
nonzero reduction modulo two. Call this its local
degree. The sum of the local degrees on two children
is at most the parent's local degree. Indeed if
the normalized parent reduction has a root of
multiplicity \(j\) at \(b\in\{0,1\}\), with
\(j=0\) for a nonroot, the coefficient of degree
\(j\) after substitution \(b+2y\) has valuation
\(j\). Every higher coefficient has greater
valuation. Thus the child degree is at most \(j\).
The two multiplicities sum to at most the parent
degree. Iterating gives a total at most \(\deg Q\)
on any disjoint family of such balls.

A zero local degree makes \(Q\) constant and odd
modulo two after the common scaling throughout
that ball. Divide the numerator by the same scale.
Its values on the displayed progression are integral
and have the required parities. An order
\(\deg P_j+1\) finite difference would be odd at
the first point, though that difference vanishes.
Therefore each of the \(M\) active balls has local
denominator degree at least one. If this degree
is one, the normalized reduction has a simple root
modulo two, lifting to a 2-adic zero of \(Q\)
inside the ball. Thus requiring no 2-adic zero
forces at least two. Summation proves the sharp
bounds \(M\) and \(2M\) respectively.

## Telescoping just parity in one coordinate

The [independent pole argument](prime_norm_half_poles.md)
addresses rational identities before reduction.
For a single axis a degree obstruction also holds
when requiring **just the correct differences modulo
two**. It works at any fixed input on the full
signed grid, allowing coefficients calculated
from that input.

Take one answer component with a nonzero pointwise
bit somewhere, say at \((r_*,s_*)\). Hold \(r_*\)
fixed and consider its sequence of bits as \(s\)
varies. Every slot, including across the different
rows, has the same \(A_i\bmod L\), where
\(L=2^{d-4}\). By the isometry of \(H\) every
nonzero bit along that line occurs in the same
residue class modulo \(L\). Any actual point lies
at least \(L\) steps inside the fixed signed box
since \(|3+16s_*|<2^k/\sqrt3\). For the analogous
statement along \(r\) use \(N<511X/512\), giving
margin above \(2^{k-14}>L\) in the \(r\) interval.

Suppose an integral rational potential \(U(s)\)
satisfies \(U(s+1)-U(s)\) equal to the requested
bit modulo two throughout this line. For every
\(j=s_*-L+1,\ldots,s_*\),
\[
                  U(j+L)-U(j)=1\bmod2 .
\]
Each window contains the selected bit and no
other nonzero bit. All \(L\) residue classes
are represented. Where numerator and denominator
both have local degree zero their valuations are
constant, and any integral quotient has constant
parity. Thus the sum of their degrees is at least
\(L\ge2^{117521795}\) by the disjoint-ball bound.
The same bound holds for the total degrees across
a sum of individually integral quotients by taking
the union of their varying classes. Only the
line containing the actual jump is needed. This
excludes a small rational univariate prefix even
when its equality need hold only modulo two.
Other orders of visiting the grid and cancellations
between two different directions require separate
arguments.

## Cost and checks

There are \(2^{2k-5}\) signed points per rectangle.
A direct product of the A denominators over the
rectangle has valuation at least \(2^{2k-6+22}\),
since the slot gap is even and exactly half the
points give even denominators for every A slot.
A single calculation retaining absolute precision
through that valuation would require over
\(2^{332192789}\) years just to stream the bits
at 320 GB/s. Removing content during evaluation
can avoid this particular cost. Likewise the
degree bounds by themselves price dense coefficient
lists, leaving open compressed descriptions.

Use the fixed TF25 design with \(2^{23}\) positions.
The [mixed lower bound](prime_norm_half_mix.md)
is **.5024741660** after .002002 execution allowance,
proof distance and composite debits, under Dirichlet
GRH and zero prior exclusions. Each slot has over
\(2^{k+377}\) eligible prime anchors at every slope.
The initial words take 83,048,406 bytes. With 75
reserve days, one T4 primary and independent signed
replay, input, setup and the per-slot allowance,
16,196,707–17,719,841 seconds remain. This gives
15.15–16.57 hours per masked sum if evaluated
separately. The long-translation law used in the
degree theorem adds the [sampling allowance and
generation charge](prime_norm_half_bases.md). The
exception in the degree lower bound is not needed
for correctness of either construction. There is
no working full-size summation at these rates.

Run [prime_norm_half_quotient.py](prime_norm_half_quotient.py)
with the [single-thread command](prime_norm_half_jump.md).
The replay verified 12,273 globally regular and
4,079 bounded equalities, with nine excluded poles
and 18 errors at one bit less precision. The 4,160
partial fractions agreed exactly over the rationals.
Across 98,304 toy grid points all 256 combined
answers matched positive counts. Dropping the cross
terms changed 96. All 234 physical address checks,
9,375 local degree splits and 18 sharp constructions
passed. Nine shorter moduli merged intended classes.
The finite line check covered 5,052 integral quotients
with 28 changing residues, 16 isolated jumps, both
orientations and a boundary counterexample. Two
low-priority runs used .73 M4 CPU seconds, .81 summed
wall seconds and 34,193,408 bytes peak RSS. The
overlapping inputs are arithmetic controls.
