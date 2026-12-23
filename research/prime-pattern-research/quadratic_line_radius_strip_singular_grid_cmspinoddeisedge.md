# Can the same theta term contribute twice?

## Protocol · 2026-12-19

Use the actual [banded draw](quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch.md)
and the [reflected theta product](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Treat each integer contribution as an edge from
the monomial in the second copy of \(G\) to the
monomial in the first copy. The two copies use
the same monomial indexing before reflection and
scaling. Test whether one can cancel contributions
in short paths or combine multiple hits of one
factor monomial before paying for the masks.

For the full physical grid try to show the successful
edges form a matching even after identifying the two
copies. Include a self-edge, one corner reused on
two different edges, and one reused in opposite
roles. Try replacing equality by membership in an
arbitrary prescribed neighborhood in the original
theta support. Bound simultaneous failures on 4,096
draws with up to 24 row and address bits in total.
Seek a neighborhood of size \(2^{41000000}\)
per term. Give separate allowances for reading
information about the random grid, grouping by
a pair of low exponents, and retaining only high
radius or address intervals. The result must include
integer multiplicities and must apply before
conditioning on either a prime or an odd root.

Use complete grids at \(K=7,9,11\) with
\(d=K-3,\ s=3,\ b=1\), then \(K=10,d=5,s=3,b=1\)
and a denser two-dimensional control
\(K=9,d=4,s=4,b=2\). Check direct squares against
the two series. For every ordered choice of two
incident terms, test the reduction to one difference
of squares or to one relative norm and check
the nonzero right side where needed. Verify the
claim for equal exponents in both roles whenever
the small dimensions allow the deterministic
precision condition. Count loops, opposite-role
reuse, nearby terms and distinct slot cancellations.
Reject any exact identity on one failed case.
Validate the divisor estimate with rational arithmetic
and use only low-priority small local runs.

## Endpoint equations

Write \(T=2^K,\ K=166490646,\ d=111490646,\ D=2^d\).
Use either the original banded grid or the
[wheel grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md), with actual upper height
\(T_*\le T\), row count \(B=2^b\), address parameter
\(q=2^s\), strides \(C=3T_*/(4B), R=T_*/q\) and
\(s+b\le24,\ s\ge b+2\). Put \(R_2=2^{v_2(R)}\).
Then \(R_2\mid C\) and \(R_2\ge 2\sqrt{2T}\).
Consider the entire product at all addressed outputs
before the centered cuts and binary reduction.

Take \(\pi=\sqrt2,\ \epsilon=1+\pi\) and the two
[oriented coordinates](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md) of a term
\(A=(a,t)\), with \(a=1\bmod4,\ t\) even. Write
\[
 L=a^2+t^2,\quad W=t^2+2at-a^2,\qquad
 U=a+t+\pi t,\quad V=a-t+\pi a .
\]
Then \(U^2=(2L+W)+(L+W)\pi\) and
\(V^2=(2L-W)+(L-W)\pi\). Both changes of coordinates
are invertible over the integers. Every integer
contribution is an ordered pair \(A,H\) satisfying
\[
      U_A^2+3V_H^2=2\epsilon(x+\pi y),
      \qquad y=(L_A+3L_H)/2,\quad x=(W_A-3W_H)/2.
\]
Each endpoint has \(L<2T\). Even the unrestricted
enclosing box has fewer than \(2^{K+4}\) points.
The ordered pair determines its grid by reduction
of \(y\) to the first band and of \(x\) modulo \(R\).
A self-edge would give \(x=-W,\ y=2L\), hence
\(2y^2-x^2=7\bmod16\), impossible for \(d\ge4\).

Fix two different edges on one grid. Their output
difference is
\(\Xi=2\epsilon(Rh+\pi Cj)\) with
\(|h|<2\sqrt2 q,\ |j|<B\). There are fewer than
\(16qB\) possibilities. Prescribe one vertex on each
edge, after choosing one of the four ordered role
pairs. When both roles are first, let
\(\gamma=U_A^2-U_{A'}^2\); the unknown squares have
difference \(\beta=(\Xi-\gamma)/3\). For two second
roles use \(\gamma=V_H^2-V_{H'}^2\) and
\(\beta=\Xi-3\gamma\). In the opposite-role case
exchange edges if necessary so that
\[
   \gamma=U_A^2-3V_{H'}^2,\qquad
   \beta=\gamma-\Xi=U_{A'}^2-3V_H^2 .
\]
The difference of the two integral coefficients of
either mixed expression is \(1-3=2\bmod4\), by
\(L=1\bmod4\). Thus neither vanishes.

For equal roles, a zero difference forces the other
difference of squares to be divisible by \(2R_2\).
Both roots are units at \(\pi\). The lesser of
\(v_\pi(X+Y),v_\pi(X-Y)\) is at most two since
their sum is \(2X\). The other factor is therefore
zero modulo \(R_2\). Inverting the coordinate map
shows equality up to sign in the enclosing box,
because its side is at most \(R_2\) and the bounds
are strict. Orientation fixes the sign. Thus a zero
difference would repeat the entire edge. This also
rules out two different edges sharing a vertex in
the same role on **every** production grid. For
each fixed shift and role choice the admissible
\(\gamma\mapsto\beta\) is injective.

## A uniform bound for prescribed neighbors

Take \(F=\mathbb Q(\pi)\). Each nonzero right hand
side \(z=\gamma,\beta\) has both conjugates bounded
in absolute value by \(2^{K+8}\), since every root
in either embedding has magnitude below
\((2+\sqrt2)\sqrt{2T}\). Count solutions of
\(X^2-Y^2=z\) or \(X^2-3Y^2=z\) in these physical
ranges. In the first case choose the ideal of
\(X-Y\) dividing \((z)\), and then its generator;
the second factor is determined. In the other case
use the relative norm of \(X+\sqrt3Y\) from
\(F(\sqrt3)\). Above a prime ideal with exponent
\(e\) of \((z)\) there are at most \(e+1\) choices
of ideal of that norm, by the split, ramified and
inert cases. Both problems therefore have at most
\(\tau_F((z))\) possible ideals.

All generator embeddings have absolute value below
\(16\sqrt T\), and are at least \((16\sqrt T)^{-3}\)
by the nonzero integral norm. Sort them into signed
dyadic bins. Two generators of the same ideal in
the same bins have quotient a unit with every
embedding in \((1/2,2)\). Subtracting one gives
absolute norm less than one, forcing equality.
There are at most \(16(2K+24)^4<2^{120}\) bin
tuples, giving an upper \(2^{120}\tau_F((z))\)
for either ordered representation count.

For \(\mathrm N I\le2^{2K+16}\) the
[arithmetic replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisedge.py) bounds
\(\log_2\tau_F(I)<13970000\). Charge
\(\log_2\mathrm N I/25\), then sum only positive
excesses of \(\log_2(1+1/j)\) over
\(\log_2\mathrm N\mathfrak p/25\) for each
successive prime ideal copy \(j\). For \(j\ge37\)
there is no excess. There are at most
\(t/3+9+\sqrt t\) prime ideals of norm at most
\(t\): four split classes modulo 24 each give
two places, the place at two contributes one,
and inert primes have squared norm. With
\(A_j=(1+1/j)^{25}\), integrate this counting
upper against \(dt/(25t\log2)\) from 1 to \(A_j\).
The sum of
\[
 \frac{A_j/3+9\cdot25/j+2\lceil\sqrt{A_j}\rceil}
      {25\cdot .6931}
\]
plus the original charge is below 13,966,028 bits.

Fix any directed graph on the raw terms independent
of the draw, with at most \(2^{K+4+41000000}\)
arrows. Loops are allowed. The event of interest
is an arrow between any two different endpoint
occurrences on the grid. For two edges sum the
completion bound over all arrows, shifts, role
choices and 4,096 draws. The original population has
at least \(2^{2K-d-26}=2^{221490620}\) grids.
This gives probability at most \(2^{-29808}\).
Two different endpoints of **one** edge cost at
most twice the arrow count per draw before division
by the same population. The wheel population loses
at most five bits since \(T_*>T/2,\ \delta>1/8\).
Even after adding the single-edge term the combined
failure probability for either law is below
\(2^{-29800}\). This includes the identity relation
on endpoints in either role and hence the claimed
matching. No averaging over field masks or assumption
about the prime locations is needed.

## Exhaustive small controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisedge.py
~~~

| \(K,d,s,b\) | Grids | Edges | Pair cancellations at equal slots | Matching grids | Same-role reuse | Opposite-role reuse |
|---|---:|---:|---:|---:|---:|---:|
| 7,4,3,1 | 16 | 339 | 100 | 0 | 146 | 242 |
| 9,6,3,1 | 64 | 1,414 | 502 | 4 | 0 | 264 |
| 11,8,3,1 | 256 | 5,534 | 2,093 | 173 | 0 | 210 |
| 10,5,3,1 | 512 | 11,273 | 4,165 | 194 | 0 | 1,000 |
| 9,4,4,2 | 64 | 5,609 | 1,965 | 0 | 2,802 | 3,860 |

Reuse counts are ordered incidences. Pair cancellations
sum \(\lfloor n/2\rfloor\) at slots of multiplicity \(n\).
All integer products and difference identities agreed.
Same-role reuse occurred only where the required
stride inequality failed. No self-edge occurred.
The small controls show why a deterministic opposite-role
claim at all sizes would be false. One pilot expected
three entries in a two-entry monomial record. The pilot
and corrected run cost 2.59 M4 CPU seconds, 2.62 wall,
peak RSS 26,984,448 bytes.

## Extension protocol

Replace the worst divisor bound by a moment over all
admissible nonzero differences. Test the degree
\(2^{48000000}\) target on both laws with a 20th
ideal-divisor moment. Also price a graph that keeps
intervals of one high exponent, using a second moment
over its integer level sets. Require failure below
\(2^{-197000}\) in 4,096 draws. Check all numerical
inequalities with rational arithmetic before drawing
a conclusion about this larger degree.

## Moment improvement and high intervals

Put \(M_0=2^{K+4+48000000}\). For a shift and a role
pair let \(m_\gamma\) count prescribed arrows giving
difference \(\gamma\) and admitting completions. Then
\(\sum m_\gamma\le M_0,\ m_\gamma\le2^{120}\tau_F((\gamma))\).
Hölder with respect to these multiplicities bounds the
number of completions by
\[
 2^{120}M_0^{18/19}
 \left(2^{120}\sum_\gamma
   \tau_F((\gamma))\tau_F((\beta))^{19}\right)^{1/19}.
\]
A second application with exponents \(20,20/19\)
bounds the sum by the 20th moment over the entire
physical box, by injectivity of the affine map. Each
ideal has at most \(4(2K+24)^2<2^{60}\) generators
in that box by the signed-bin argument in degree two.

For each ideal \(I\), \(\tau_F(I)^{20}\le d_{2^{20}}(I)\),
where \(d_n\) counts ordered \(n\)-factorizations of
ideals. For twenty divisors and each successive copy
of a prime ideal, record the subset of divisors using
at least this many copies. Factor counts indexed by
those subsets recover all twenty exponents at every
prime ideal. This proves the inequality. With
\(\sigma=257/256\),
\(\zeta_F(\sigma)=\zeta(\sigma)L(\sigma,\chi_8)\le257\)
by the integral upper and partial sums of \(\chi_8\)
bounded above by one. Hence the moment is at most
\[
       2^{60+(2K+16)\sigma}\,257^{2^{20}}<2^{343720000}.
\]
Using \(\log_2 257<8+1/(256\cdot.6931)\) actually
gives fewer than 342,676,594 bits. With the looser
bound the log of the joint count including draws,
roles and shifts is at most
\[
   120+(18\cdot214490650+120+343720000)/19+2+28+12
           <221293000 .
\]
There are at least \(2^{221490615}\) **grids** under
either law by direct counting. After adding the
single-edge count \(2^{214490650+1+12}\), failure is
below \(2^{-197000}\), unconditionally. This denominator
counts grid starts and needs no prime distribution
hypothesis.

Three applications delimit the kind of sharing excluded
by this argument.

* Equal low coordinate pairs modulo \(2^h\) have at
  most \(2^{K+4-2h}\) terms per class at
  \(h=59245325\), by the enclosing box. Equality of
  \(L,W\bmod2^{h+1}\) gives the same partition by
  the [square chart](quadratic_line_radius_strip_singular_grid_cmspinoddeistwist.md). Thus two distinct
  endpoint occurrences almost surely differ even at
  this precision. The earlier degree uses \(h=62745325\).
* For one high exponent take the level sets of \(L\)
  or \(W\). Their sizes \(r(n)\) are bounded by
  \(2^{60}\tau(|n|)\): use the norms \(a^2+t^2\)
  in the Gaussian ring and \((a+t)^2-2a^2\) in
  \(F\). The number of ideals is at most
  \(\tau(|n|)\) and generators are bounded by the
  four Gaussian units or the real signed bins.
  Both \(L,W\) are nonzero and \(|n|<2^{K+2}\).
  For \(Y=2^{K+2}\), summing over both signs gives
  \(\sum r(n)^2\le2^{121}Y(1+\log Y)^3\), since
  \(\tau(n)^2\le d_4(n)\) and the latter sum uses
  three harmonic bounds. For any relation on levels
  of in- and out-degree at most \(2^{47999790}\),
  apply \(2r(n)r'(m)\le r(n)^2+r'(m)^2\) on its
  arrows. Even allowing one level type on each side,
  the raw arrow count is below \(M_0\) because
  \(1+\log Y<2^{27}\). This includes equal high
  exponent bins of that many consecutive levels.
* A draw-dependent choice from at most \(2^a\) fixed
  graphs is covered if each has at most \(M_0/2^a\)
  arrows, by applying the bound to their union.
  Restricting the output window or selecting a child
  can only delete edges.

The rational check used .01 M4 CPU seconds and .03
wall, peak RSS 15,794,176 bytes. It gave 221,292,363.053
as an upper rounded up for the joint exponent. All
small grids together contained 24,169 contributions,
8,825 cancelling pairs and 3,695,210 ordered endpoint
comparisons. Of these, 96,190 shared the small low-root
class at \(h=\lfloor(K-1)/2\rfloor\).
The conclusion concerns cancellations by prescribed
endpoint proximity. Cancellations between remote terms
at a shared output are still available, as are
identities using the entire input. This gives no
evaluation cost lower bound for the scalar itself.
