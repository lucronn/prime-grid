# Curved lifts and the cost of covering a box

## Protocol · 2026-12-19

Use the [mixed wheel](prime_norm_wheel_mixed.md), its full positive
tiles of side \(C=m/2^{640}\), and its complete block of raw
indices. Prescribe the full odd component \(z=W/3\) and another
\(r\) low dyadic bits of the address at a fixed slot. Compare
three proposals.

1. Decrease the exponent \(q\) in the coordinate step \(F=2^q W\)
   so that a quadratic term survives, but its coefficient squares
   to zero after division. At \(w=111070072,\ r=14000000\) use
   \(q=\lceil(w+r-1)/3\rceil\). Require an exact graph including
   nonunit coordinates and all carries. Test whether splitting
   that graph into arithmetic progressions makes a uniformly
   chosen branch cheap to use.
2. Allow the branch to depend on the instance and permit any
   translate of an integer lattice clipped by a convex region.
   Require that **every** point returned by a piece is valid in
   the box. Bound how many pieces are necessary to recover a
   fixed fraction of the solutions. Include \(q=28030000\),
   \(r=28000000\), where the square-zero property fails. Check
   point counts by ordered collisions on a full period. A large
   mean alone gives no guarantee about a typical box.
3. Try generating a witness first, then drawing the remaining
   address bits. Require total variation below \(2^{-150}\) for
   the original accepted address law on a complete block. Price
   the probability that the witness represents the resulting
   label and the cost to answer the original parity question.
   Compare against the existing uniform point and affine
   prescription samplers. Distinguish random from fixed requests.

### Arithmetic checks before measurement

* Take \((w,r)=(10,2),(11,2),(12,3),(13,3),(14,4)\).
  Use \(W=3,15,21,105\), \(N=31,127\) when coprime to \(W\),
  \(q=\lceil(w+r-1)/3\rceil\), and tile side \(m/4\).
  At origins \((0,0),(1,3)\) in tile units use the first eight
  coarse pairs from the mixed replay and its additional
  nonunit pair when available. Compare integer substitution
  with the graph for prescriptions 0, 1 and the first two
  occupied prescriptions, without double counting. Test the
  minimum split, its predecessor, the false tangent slope, the
  missing quadratic correction, and removing the forced-low
  carry. Include empty branches and exact divisibility.
* At \(w=7,8,9\), \(q=3,4\), \(r=1,2,3\) with \(q\le w-3\)
  use \(W=3,15,21,\ N=31\). Take tiles of side \(m/2\)
  and the same origins. Generate all points from the full
  conic modulo \(m\) by an independent table of squares.
  Verify the local dyadic and odd incidence, the displacements
  of every ordered collision in the tile, the diagonal and
  factorial moment normalizations, the large-valuation tail
  bound and the midpoint restriction. Compare distributions
  even when most boxes are empty. Include a non-nilpotent
  case and guard rejection at 5. These are checks of the
  identities, not statistical fits to the physical constants.
* Check the two physical parameter choices by integer exponent
  arithmetic only. Price the remaining uniform label population,
  a uniform branch trial and explicit convex covers. Require an
  algorithm for individual counts or a quantified discovery
  advantage before revising the direct calendar projection.
  Use one low-priority thread and no production-sized norm.

### Additional check registered after the box replay

Drop the restriction to one tile and one coarse class. Consider
a finite convex region on any affine integer lattice in the
original plane. First require that all returned points have
the right norm residue. Then allow invalid proposals and
charge rejection. Compare the count of genuine points with
the size of the whole region. Test triples on lines with
arbitrary integer gaps through \(T\), since a midpoint test
alone misses nonuniform gaps. Bound the proportion of points
in any such triple, averaging over passing prescriptions in
a full block. Use \(T=2^{2500000}\) at \(r=14000000\)
and \(T=2^{5000000}\) at \(r=28000000\). Require that the
exceptional mass is below \(2^{-200}\) before drawing
conclusions about a typical passing class.

For a separate reduced replay take \(W=3,15,21,105\),
\((w,r)=(7,1),(8,2),(9,3),(10,3)\), \(N=31\), and use
the positive square through 96. Test every equally prescribed
collinear triple with primitive direction and gaps spanning
at most 16 steps. Check all three choices of the incident
point, the scaled relative norm and the required common
coordinate divisibilities. Include a wrap of an odd prime
in the gaps and try ignoring that loss. To ensure nonempty
controls also use complete congruence classes modulo \(mL\),
starting at the small positive point \((1,3)\) and at
\((5,3),(7,1)\) when their norms are units, with \(N\)
set to the starting norm. Generate directions by lifting
the linear orthogonality at each of the small moduli.
Try unequal spacings. Independently count the sums in
rectangles and clipped or sheared integer polygons for
\(T=2,3,4,8\), retaining vertices and edges. Check the
sumset bound and the cost when invalid proposals are
permitted. Use integer exponent bounds for the large cases.

The unit norm at an odd prime implies that losing divisibility
of a displacement by that prime requires its **square** in
the gap product. Add spans 25 and 49 in the constructed
controls, checking the distinction between a prime and its
square. Also test the stronger physical bounds at
\(\log_2 T=5000000,10000000\) for the same two \(r\)'s
and at 10000000 for \(r=28020530\). Test that a random
anchor drawn with a partial witness has the claimed residual
match probability by exhausting all high-bit completions
on the earlier small full blocks, including both guards.
Independently check the Fourier lift character and its
grouping by the prescribed address on \(w=7,8\), even
\(w+r\), \(r=1,2\), \(W=3,15,21\). Use all compatible
coarse pairs, all \(\tau\bmod L/2\) in the notation of
the [Fourier proof](prime_norm_curved_fourier.md), and all
prescriptions. Use exact finite sums of frequency indices.

## The exact curved graph

Use the notation of the [second moment](prime_norm_curved_variance.md).
In particular \(Q(x,y)=4x^2+3y^2,\ m=2^wW,\ z=W/3,\ L=2^rz\),
\(R=mL\), and \(c\bmod L\) is the prescribed raw block offset.
Fix one full tile and one coarse pair \(P\bmod F\) with
\(Q(P)=N\bmod 2F\). Here \(F=2^qW\) and \(2F\mid m\).
Let \(X,Y\) be the first coordinates in the tile in these
residue classes. Write \(J=C/F=2^n,\ n=w-q-640\).
The desired value is \(B=N+mc\bmod R\).

For offsets \(U,V\) in the two length-\(J\) intervals, division
by \(2F\) leaves
\[
 4XU+3YV+\lambda(4U^2+3V^2)
      =(B-Q(X,Y))/(2F)\pmod {4M},
 \quad \lambda=F/2,\quad M=2^d z,\quad d=w+r-q-3.
\]
Modulo four, \(3Y\) is odd and \(\lambda\) vanishes. Determine
the unique \(V_0\) in \([0,4)\), put \(Y'=Y+F V_0\),
and recompute the integer constant. The offsets are now
\(0\le u<J,\ 0\le v<J/4\) and
\[
 au+bv+\lambda(u^2+12v^2)=c_1\bmod M,\qquad
 (a,b)=(X,3Y'),\quad c_1=(B-Q(X,Y'))/(8F).                 \tag{1}
\]
The substitution was \(U=u,\ V=V_0+4v\). Rounding the old
right side down after division by four loses a carry.

Let \(d_u=(b,z),\ d_v=(a,z)\). The unit target at every prime
of \(z\) implies \((d_u,d_v)=1\). Equation (1) forces
\(u=u_0\bmod d_u\) and \(v=v_0\bmod d_v\) by the linear
terms there. Use least nonnegative residues and substitute
\(u=u_0+d_ui,\ v=v_0+d_vj\). Divide (1) by \(d_ud_v\) to get
\[
 A i+B_1 j+\gamma(d_u^2 i^2+12d_v^2 j^2)=c_2\bmod M',
\]
where
\[
 \begin{aligned}
 A&=(a+2\lambda u_0)/d_v,& B_1&=(b+24\lambda v_0)/d_u,\\
 M'&=M/(d_ud_v),& \gamma&=\lambda/(d_ud_v),\\
 c_2&=(c_1-au_0-bv_0-\lambda(u_0^2+12v_0^2))/(d_ud_v).
 \end{aligned}
\]
Both linear coefficients are units modulo \(M'\), since the
remaining odd primes divide neither original coefficient.
The inequality \(3q\ge w+r-1\) implies \(\gamma^2=0\bmod M'\).
Consequently the unique \(j\) modulo \(M'\) is
\[
 T(i)=(c_2-Ai)/B_1,\qquad
 P(i)=T(i)-\gamma B_1^{-1}(d_u^2 i^2+12d_v^2 T(i)^2).       \tag{2}
\]
Indeed the equation first gives \(j-T(i)\) a multiple of
\(\gamma\), after which substituting \(T(i)\) in the
quadratic term is exact.

The quadratic coefficient of (2) is divisible by the entire
odd part of \(M'\) and has valuation \(q-1\) at two when
\(d>q-1\). Its second difference at stride \(b_0\) vanishes
precisely when \(q+2v_2(b_0)\ge d\). Thus the least power of
two giving an affine graph on every branch of three or more
indices is
\[
                 S=2^e,\qquad e=\lceil(d-q)/2\rceil
\]
for \(d>q\). Use \(P(i+S)-P(i)\) as the slope. Differentiating
and multiplying by \(S\) can lose a half-period. This graph
description also handles an interval containing several
representatives of a residue by counting each such representative.

At \(r=14000000,\ q=41690024\), the calculation has
\(n=69379408,\ d=83380045,\ e=20845011\).
Write \(\mu_0=J^2/(4M)\). Since \(2^{55025889}<z<2^{55025891}\),
\[
                2^{352878}<\mu_0<2^{352880}.
\]
By the [variance proof](prime_norm_curved_variance.md) the
mean count over uniformly chosen coarse pairs and passing
prescriptions at this tile is below \(2\mu_0\). A uniform
choice of \(i\bmod S\) has a nonempty branch with probability
at most the mean count divided by \(S\), hence below
\(2^{-20492130}\) on these draws. This charges even an
ideal test of branch emptiness. A branch chosen from the
digits of the target can have a different success rate.

## Short lines anywhere in the shell

The next bound permits arbitrary selection of affine lattices
after seeing the prescription. It works across **all** the
coarse classes and tiles. Use \(k=166096420,\ w=111070072\)
and a full block of \(G=m/96\) raw indices. For each passing
\(c\bmod L\) define
\[
 \mathcal S_c=\{(x,y)>0:N\le Q(x,y)<N+mG,
                            Q(x,y)=N+mc\bmod R\}.
\]
The inequalities on coordinates are componentwise. Call a point
exceptional if it belongs to a triple of distinct points of
\(\mathcal S_c\) on an integer line \(P+jH\) with index span
at most \(T\). The vector \(H\) need not be primitive. Use
\[
 \begin{array}{c|r|r}
 r & \log_2 T & \log_2(G/L)\\ \hline
 14000000&5000000&97070067\\
 28000000&10000000&83070067\\
 28020530&10000000&83049537
 \end{array}
\]
The proportion of passing \(c\)'s for which either of the
following bounds fails is below \(2^{-190}\):
\[
 |\mathcal S_c|>1.05\,G/L,\qquad
 \#\{\text{exceptional points in }\mathcal S_c\}
                              \le 2^{-200}\mu G/L,            \tag{3}
\]
where \(1.1157479383<\mu<1.1157479967\) is the
[wheel mean](prime_norm_wheel.md). These conclusions hold at
each fixed slope, slot and complete block.

For the first bound use the [Fourier proof](prime_norm_curved_fourier.md)
at the largest \(r\). Its mean absolute deviation over
passing prescriptions, relative to the common full-tile
reference count, is below \(2^{-196}\). Summing over the
uniform high completions proves the same estimate at either
smaller \(r\), since all guard tests depend only on \(c\bmod z\).
The full tiles alone have reference mass at least
\((1-2^{-168})\mu G/L\) by the
[area calculation](prime_norm_wheel_sampler.md). A loss to
\(1.05\,G/L\) requires relative deviation above \(1/20\).
The resulting exceptional fraction is below \(20\cdot2^{-196}\).

### How many displacements can occur?

Write three points as \(P,\ P+aH,\ P+bH\), where all gaps
are nonzero and at most \(T\) in absolute value. For
\(\Delta=aH\), subtract the two norm increments after
multiplying by \(b\) and \(a\) respectively. This gives
\(R\mid ab(b-a)Q(H)\), hence
\[
              R\mid tQ(\Delta),\qquad t=|b(b-a)|\le T^2.    \tag{4}
\]
At a prime \(p\mid z\), the form is nondegenerate and \(P\)
has unit norm. If \(Q(\Delta)=0\bmod p\), the equality
of endpoint norms puts \(\Delta\) on the orthogonal line
to \(P\). That line is nondegenerate, so \(\Delta=0\bmod p\).
Consequently every prime of \(z\) missing from the common
coordinate divisor of \(\Delta\) has its **square** dividing
\(t\). Let \(g\) be the product of these missing primes.

Write \(b_2=w+r,\ \tau=v_2(t),\ s=\lfloor\tau/2\rfloor,
f=\lfloor b_2/2\rfloor-1\). All three values of \(b_2\) are
even. By (4) the norm of \(\Delta\) vanishes modulo
\(2^{b_2-\tau}\). The endpoint equation gives
\[
     4x\Delta_x+3y\Delta_y=0\bmod 2^{b_2-\tau-1}
            \quad\text{for }P=(x,y).
\]
Both \(x,y\) are odd. If \(j=v_2(\Delta_x)<b_2-\tau-3\),
then \(v_2(\Delta_y)=j+2\), and \(v_2(Q(\Delta))=2j+2\).
Thus \(j\ge f-s\). In the other case, including
\(\Delta_x=0\), both required divisibilities follow directly
from the same relation since \(b_2-\tau\) is large.
Putting \(h=2^s g\) yields
\[
 h^2\mid t,\quad h\le T,\quad F_h=2^f z/h,\qquad
                   \Delta=(F_h u,4F_h v).                   \tag{5}
\]
Only the common divisors at \(2\) and \(z\) have been used.

Put \(d=w+r-f-3,\ D=2^d,\ J=2^k/(2^f z),\ K=J/4\).
For each possible \(h\), set \(J_h=hJ,\ K_h=hK,
D_h=2^sD,\ z_h=z/g\). Coordinates in the shell lie below
\(2^k\). Therefore \(|u|<J_h,\ |v|<K_h\).
The endpoint equality divided by \(8F_h\) implies
\[
 ux+3vy=-\tfrac{F_h}{2}(u^2+12v^2)\bmod D_h z_h,
\]
where the unneeded factors \(3g^2\) were dropped.
Here \(D_hz_h\mid m,\ J_h<D_h,\ \log_2 J_h<2^{27}\).
This is exactly the local incidence calculation in the
[second moment](prime_norm_curved_variance.md), with the
odd condition imposed only at \(z_h\). The other primes
of \(m\) merely supply their base conic counts.

For clarity, a nonzero displacement must have
\(v_2(u)=v_2(v)=j\). The dyadic incidence probability on
the full base conic modulo \(m\) is \(2^{j+1}/D_h\) by
completing the square. For any fixed odd conic point the
number of allowed pairs at this valuation is at most
\(4J_hK_h/(4^j z_h)+2J_h/2^j\). Indeed the first reduced
coordinate is a nonzero multiple of \((3y,z_h)\), and
then the second lies in one class modulo \(z_h/(3y,z_h)\).
Summing the probabilities over all displacements gives
at most
\[
        16\,\frac{J_h K_h}{D_h z_h}
                     +4\cdot2^{27}\frac{J_h}{D_h}.          \tag{6}
\]
Relative to \(h=1\), the two terms grow by \(2^s g^3\le h^3\)
and \(g\le h\) respectively. A union over every \(h\le T\)
thus costs at most \(T^4\) and \(T^2\).

Every point counted as exceptional has at least one such
neighbor. A point with \(Q=N\bmod m\) determines one and only
one prescription. The base conic has \(4m\mathcal G\) points,
\(\mathcal G=2\sqrt3\mu/\pi\), and each can occur fewer than
\(2^{916}\) times in the bounding square since \(m\ge 2^{k-457}\).
The number of passing prescriptions exceeds \(.78 L\).
Dividing the total pair bound by \(.78\mu G\) and using
\(4m\mathcal G/(.78\mu G)<2^{10}\) bounds the mean exceptional
count relative to \(\mu G/L\) by
\[
 2^{926}\left(16\,T^4\frac{JK}{Dz}
                 +4\cdot2^{27}T^2\frac{J}{D}\right)<2^{-480000}.
\]
The [exponent check](prime_norm_curved_cover.py) uses only
\(z>2^{55025889}\). Markov at \(2^{-200}\) and the earlier
full-tile estimate prove (3).

### Exact pieces and proposals with rejection

Fix any \(c\) satisfying (3). Let a piece consist of every
point of a translated rank-at-most-two integer lattice inside
a bounded convex set in the plane. Denote the finite set
of proposals by \(A\). The lattice, translation and region
may depend on \(c\). Call valid points outside the exceptional
set in (3) ordinary.

* If all of \(A\) is valid, it contains at most four ordinary
  points. Two in the same parity class of the lattice basis
  would have a valid midpoint by convexity. They would belong
  to a triple of span two. There are at most four classes.
  Covering all of \(\mathcal S_c\) therefore needs more than
  \(2^{w-7-r}\) pieces, even allowing overlaps.
* If \(|A|>T^2\), two proposals agree in lattice coordinates
  modulo \(T\). The whole line segment of \(T+1\) equally
  spaced lattice points between them belongs to \(A\). Denote
  that set by \(I\). Each sum of an ordinary point of \(A\)
  and a point of \(I\) has at most two such decompositions,
  since three would produce a forbidden triple.
  In lattice coordinates \(|A+A|\le4|A|\). For a polygon,
  apply Pick's theorem to the lattice hull and its dilation
  by two. With \(i\) interior points and \(b\) boundary points
  the latter has \(4i+3b-3\) points. Convexity ensures the
  original hull contains exactly \(A\) on the lattice.
  A segment or a singleton satisfies the same bound directly.
  Thus the number of ordinary valid points in \(A\) times
  \(T+1\) is at most \(2|A+A|\). Uniform proposals from this
  piece yield an ordinary valid point with probability below
  \(8/T\).

All points count in the denominator before testing the shell
or any other nonconvex filter. At \(r=28020530\), covering
every point by exact planar pieces needs more than
\(2^{83049535}\) pieces. A uniform proposal from any piece
larger than \(2^{20000000}\) points has ordinary success below
\(2^{-9999997}\). These results allow instance-dependent
pieces, including ones crossing tile boundaries. They leave
open how cheaply a procedure could choose a useful **small**
piece directly, draw nonuniform proposals, use nonlinear maps,
or compute a count without any point cover.

## Checks and price

The [box replay](prime_norm_curved.py) verified 1,959 graphs
and 2,177 points, including 40 points with both derivatives
nonunits. Of 5,478 branches, 3,660 were empty. The predecessor
split failed in all 1,959 graphs. Using the tangent changed
1,550 branch slopes, dropping curvature changed 1,276 boxes,
and omitting the forced-low carry changed 1,119. The local
tests covered 13,230 displacements, including 36 whole-period
wraps handled separately at reduced sizes, 396,320 ordered
tile collisions, 581,384 empty boxes and 116,136 passing
points at the two guard tests modulo 25. In nine panels
the quadratic coefficient did not square to zero.
Of 130,064 tested midpoints, 28,176 were valid. A further
28,144 satisfied the necessary divisibility but failed
because the endpoint carry was odd.

The [cover and witness replay](prime_norm_curved_cover.py)
checked 48 triples from the small squares and 2,304
constructed triples, with 14,112 incident orientations.
Ignoring the lost factors failed 4,680 times, including
1,152 orientations losing an odd prime. The 36 polygon
tests charged 2,316 proposals for 123 selected examples.
The first Fourier replay tried to invert one of the two
coefficients on a mixed modulus. A replay using their
joint primitive relation covered all 576 such nonunit
cases among 3,744 coarse classes, with 6,151,680 exact
phase comparisons and 2,520 nonconstant groups.
The 122 small completion panels had 35,222 exact matches
among 77,487 weighted completions and satisfied the
per-panel uniform high-bit identity.

On the physical wheel the [co-generated witness](prime_norm_curved_fourier.md)
at \(r=28020530\) gives an anchor marginal within \(2^{-194}\)
of uniform passing anchors in a complete block. It costs one
[ordinary point sample](prime_norm_wheel_sampler.md), guard
retries, a remainder, 83,049,537 new random bits and
reconstruction. In particular charge fewer than 20 tile
proposals on average per raw draw, a large dyadic root and
CRT, up to 5,631,900 expected small root proposals before
caching, and the high-offset sampler. The point passes the
guards with probability above .779. Its exact address is one
of \(2^{83049537}\) completions. An independent uniform
completion matches it with probability exactly
\(2^{-83049537}\). The partial witness supplies no individual
parity. No enrichment or physical timing is assigned to it.

Run both replays from the project directory, substituting each
of the two filenames above for SCRIPT.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B SCRIPT
~~~

## Testing quadratic parameterizations · protocol

The graph (2) is quadratic **modulo** a large integer. Try
a quadratic map in ordinary integer coordinates, evaluating
the carries by choosing a chart that avoids modular wrap.
Allow any integer-valued quadratic, including triangular
numbers. A successful map would give many valid raw points
from a short progression of parameters. Recenter at any
one of five hits with index span at most \(T=2^{150000}\).
Test whether the tangent vector must lie on a very sparse
linear congruence. Use \(r=28000000,28020530\), estimating
mass on the whole positive shell as for the line bound.
Allow arbitrary gaps, repeated images and a vertex with
zero derivative. Require an exceptional mean below \(2^{-200}\)
for both physical cases. Test the older \(r=14000000\)
as a sensitivity control.

For every \(a,b,c,d\) with consecutive gaps among 1, 2, 3
starting at zero, verify the integer interpolation identities
on coordinate polynomials generated by \(j,j(j-1)/2\)
with coefficients in \([-2,2]\) and origin \((1,3)\).
Use every recentering, include axis-parallel maps and repeats,
and test the bounds on the coefficient sizes. Separately
test genuine persisting norm progressions at dyadic exponents
16, 21, 24, 29 and \(z=1,5,7,35\), using a truncated
norm-preserving rotation, a stationary vertex and a linear
tangent. Try a spacing that loses an odd prime and verify
the effect of the full Vandermonde product. Check every
required divisibility and include the case with a half-integral
monomial coefficient. Compare with grouping proposals by
parameter residues modulo four. Use no physical coordinates.

### A rare tangent is necessary

Use the same whole-shell population. Call a point exceptional
for this test if it occurs among five valid images at distinct
integer parameters of span at most \(T\) on a nonconstant
integer-valued quadratic map of degree at most two. Repeated
images are allowed. Near any chosen hit the map is
\[
               P+(Hj+Ej^2)/2,\qquad H,E\in\mathbb Z^2 .
\]
Indeed centered first and second differences give \(H,E\).
From two other indices \(a,b\) with increments \(\Delta_a,\Delta_b\),
\[
 H=\frac{2(b^2\Delta_a-a^2\Delta_b)}{ab(b-a)},\qquad
 E=\frac{2(a\Delta_b-b\Delta_a)}{ab(b-a)} .
\]
Since \(|b|\le|a|+|b-a|\), and similarly with the indices
reversed, the coordinate magnitudes are below \(8\cdot2^k\)
for \(H\) and \(4\cdot2^k\) for \(E\).

Write \(\langle P,V\rangle=4P_x V_x+3P_y V_y\).
Let \(V\) be the absolute product of the ten index gaps.
Multiplying the evaluations of four times the norm increment
by the adjugate of the degree-four Vandermonde matrix shows
that \(R\) divides \(V\) times **each** of
\[
 4\langle P,H\rangle,\quad 4\langle P,E\rangle+Q(H),\quad
           2\langle H,E\rangle,\quad Q(E).                  \tag{7}
\]
The determinant is a nonzero integer at most \(T^{10}\).
Put \(s=v_2(V),\ g=(z,V),\ z'=z/g,\ b=w+r-s\).
All four coefficients vanish modulo \(2^b(z')^2\).

At any prime \(p\mid z'\) the formal norm polynomial is
constant and nonzero. Over the algebraic closure it factors
as two independent linear forms in the coordinate polynomials.
Both factors are constant since their product is a unit
in the polynomial ring. Hence \(H,E\) vanish modulo \(p\).
At two, for any nonzero \(U\), use
\[
 v_2(Q(U))\le 2\min(v_2(U_x)+1,v_2(U_y))+2.
\]
In the tied case the odd squares give \(1+3=4\bmod8\).
Use infinite valuation for a zero component. From the last
coefficient of (7) both components of \(E\) are divisible by
\(2^{\lfloor b/2\rfloor-2}\). The second coefficient now
makes \(Q(H)\) divisible by \(2^{\lfloor b/2\rfloor}\).
Both components of \(H\) are therefore divisible by
\(2^f,\ f=\lfloor b/4\rfloor-2\).

Use \(H\) when nonzero and \(E\) otherwise. In the latter
case the second coefficient gives the same linear constraint
as the first did for \(H\). The selected vector is nonzero,
and the linear constraint forces an extra factor of four
in its second coordinate because \(y\) is odd. Thus one must
have a nonzero solution of
\[
 \begin{gathered}
  (2^f z'u,4\cdot2^f z'v)\quad\text{in the coordinate bounds},\\
  xu+3yv=0\bmod 2^d z',\qquad d=b-f-4,\qquad
  |u|<J=2^{k+3-f}/z',\quad |v|<K=J/4.                     \tag{8}
 \end{gathered}
\]
Crucially \(d<w,\ J<2^d\) throughout this range.
Apply (6) with zero right-hand side to (8) on the full
base conic. With subscript zero denoting \(s=0,g=1\), put
\(\delta=f_0-f\), so \(0\le\delta\le s\).
Then \(d=d_0-s+\delta\) and \(J=2^\delta gJ_0\).
The volume and linear terms grow by \(2^{s+\delta}g^3\)
and \(2^s g\), respectively. Summing over the possible
integers \(2^s g\le T^{10}\) costs at most \(T^{40}\)
and \(T^{20}\). The average exceptional count relative
to \(\mu G/L\) is at most
\[
 2^{926}\left(
  16 T^{40}\frac{J_0 K_0}{2^{d_0}z}
       +4\cdot 2^{27} T^{20}\frac{J_0}{2^{d_0}}\right).
\]
The upper exponents are \(-721476\) at \(r=28000000\)
and \(-747138\) at \(r=28020530\). At \(r=14000000\)
the volume term alone has a positive upper exponent,
so this argument gives no useful bound there.

### Consequences and controls

At either of the two larger prescriptions the same Markov
calculation as (3) bounds the exceptional count by
\(2^{-200}\mu G/L\) with the same combined failure allowance
\(2^{-190}\). Take **any** translated lattice in a bounded
convex parameter region, of rank \(a\), and map it to the
original plane by an integer-valued polynomial map of total
degree at most two. If every image is valid, there are at
most \(4^a\) distinct ordinary images. Otherwise two distinct
ordinary images have preimages equal modulo four in lattice
coordinates. The segment gives five equally spaced parameters
with valid images, and the different endpoints imply that
the restricted map is nonconstant. This contradicts the
definition of ordinary. At \(r=28020530\), a rank-two
exact cover needs more than \(2^{83049533}\) pieces.

For injective planar proposals with more than \(T^2\)
parameters in one piece, repeat the sumset argument above
in **parameter space**. Each decomposition count is at most
four, since five ordinary parameters on a translate of the
long line would force five valid hits. The restricted map
is nonconstant by injectivity. Thus a uniform parameter
returns an ordinary valid point with probability at most
\(16/(T+1)<2^{-149996}\). These bounds apply before taking
any modular remainder in the output. A varying quotient
when evaluating a modular polynomial can move between
many such pieces.

The [arc replay](prime_norm_curved_arcs.py), run by the same
command, checked 252,720 recentered examples, 13,440 with
repeated images, plus 138 parameter segments modulo four.
In 80 constructed maps all 400 recenterings passed the
determinant condition. The determinant was needed in 140,
and 60 lost an odd prime. Of these 400, 320 retained
enough dyadic precision to check the tangent, including
16 stationary vertices. The 80 half-integral examples
used deliberate gaps consuming the dyadic precision and
tested only the determinant and odd divisibilities.






