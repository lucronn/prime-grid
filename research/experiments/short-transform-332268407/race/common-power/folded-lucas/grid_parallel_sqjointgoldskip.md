# Skipping empty stretches on a short ternary progression

The [full conic sweep](grid_parallel_sqjointgoldtheta.md) visits about
\(0.08P\) coordinates for the first \(2^{22}\) addresses. Splitting
the lifted conic into affine lattices cuts this to
\(O(P^{2/3})\) arc visits, each using polynomial work in \(\log P\).
At the largest reduced size, the skip took **325 ms** versus
**1,063 ms** for the earlier sweep. Ordinary primality tests took
**0.049 ms** across the same 256 labels.
[Replay](grid_parallel_sqjointgoldskip.py)

The cost for the [prize prefix](grid_parallel_sqjointgoldhold.md)
still exceeds **\(2^{111848051}\)** in a model that covers the real
octant separately in each lifted lattice. The exponent \(2/3\) is
optimal within that model. Shared algebraic cancellation across
lattices and direct parity calculations can escape the bound.

## The short window

Write
\[
 P=3^{105852409},\quad B=3^{52926205},\quad S=P/B=B/3,
 \quad L=2^{167772089},\quad W=2^{22}.
\]
The desired labels are \(m_i=1+P(96L+4+8i)\) for \(0\le i<W\).
Set \(A=m_0,\ Z=m_{W-1}\). We have
\(P/4<\sqrt A\le\sqrt Z<P/2\), and \(Z-A=8P(W-1)\).
We seek the counts of positive odd \(x,y\) satisfying
\(x^2+4y^2=m_i\). Each prime gives one such pair. The parity can also
be odd for a composite, so any candidate still needs a proof.

For a positive pair with \(x^2+z^2=m_i\), one coordinate is odd and
the other is twice an odd integer by reduction modulo eight. Exactly
one coordinate U is divisible by three. For each of the S possible
\(U_0=U\bmod B\), set
\[
 R_0^2=1-U_0^2\bmod P,\quad R_0=1\bmod3,\qquad
 s=-BU_0/R_0\bmod P.
\]
The root is unique by simple lifting. For this branch the signed
solutions modulo P form
\[
 (U,V)=(U_0,R_0)+t(B,s)+k(0,P),\qquad t,k\in\mathbb Z,
 \qquad \Delta=BP.
\]
Indeed \(P\mid B^2,Bs,s^2\), so every lattice point satisfies the
conic. At fixed U the root \(V=1\bmod3\) is unique modulo P.
The remaining roots use \(V=-1\bmod3\). Taking the negative of
the entire first family supplies these because negating U permutes
its allowed residues. For each sign, scan the two coordinate
orders, always in the octant \(0<X<Y\). The prescribed residue
of V and the coordinate divisible by three select one unique
branch. The slope s depends only on \(U_0\bmod S\), which allows
three translations and their negatives to share one reduction.

## Three line levels suffice per arc

Split the horizontal axis into intervals of width \(2H\), shortening
the last one, where
\[
 H=\lfloor(\Delta P)^{1/3}/3\rfloor.
\]
Use integer midpoint T rounded downward, \(F=\lfloor\sqrt{Z-T^2}\rfloor\),
and horizontal displacement \(i=X-T\), \(|i|\le h\le H\), with h
the larger half-width. The last integer endpoint is
\(\lfloor\sqrt{Z/2}\rfloor+1\), so \(T\le F\).
For all points of the real annulus in that octant,
\[
 -E\le Y-F+Ti/F\le2,\qquad
 E=\left\lceil (Z-A+2h^2)/F\right\rceil .
\]
To see this put \(\lambda=F-Ti/F\). Then
\(Y+\lambda\ge X+\lambda\ge F\), using \(i\ge -T\).
The quantity \(Y^2-\lambda^2\) equals
\(X^2+Y^2-T^2-F^2-(1+T^2/F^2)i^2\), between
\(-(Z-A)-2h^2\) and \(2F\) by the integer floor defining F.

In unswapped coordinates every dual functional with integer values
on the translation lattice is given by a normal
\[
 v=(aP-bs,bB),\qquad v\cdot((X,Y)-\mathrm{origin})/\Delta=at+bk .
\]
Swap its coordinates when swapping the axes. Gauss-reduce the planar
lattice with vectors
\[
 \left(h(Fv_x-Tv_y),\ (E+2)Fv_y\right)
\]
for integer a and b. Its determinant has magnitude
\(h(E+2)F^2\Delta\). The shorter reduced vector has squared length
at most \(2/\sqrt3\) times that determinant, by the angle bound for
a reduced basis. Its primitive coefficients a and b give the
direction used to project the box.

At the prize size \(F>P/8\), \(Z-A<H^2\), and
\[
 h(E+2)\le24H^3/P+3H\le\Delta .
\]
The projected width in integer levels is at most
\[
 \frac{2h|Fv_x-Tv_y|+(E+2)F|v_y|}{F\Delta}
 \le\sqrt{10/\sqrt3}<3 .
\]
Thus at most three integer values of \(at+bk\) need consideration.
The other row of the unimodular reduction gives a unit step between
levels. A primitive step within a level is \((v_y,-v_x)\), up to
sign. The [quadratic interval routine](grid_circle_arcs.py) clips
the line by \(X<Y\) and the two norm bounds after restricting X to
its arc. Assign shared integer endpoints to the arc on the left.

Modulo P the norm is already one. Modulo eight it has period four
along a lattice line. Each clipped interval therefore contributes
at most four arithmetic runs. Summing their lengths gives the count
or parity over the whole window. Emitting individual points adds
work proportional to the output size. The classical divisor bound
gives at most \(W P^{o(1)}\) such points via the two-square formula.
This permits filtering by any existing mask on the W addresses.

There are \(4S\) oriented branches. Since \(H\ge P/(4S^{1/3})\) and
the final endpoint is below \(P/2\), there are fewer than
\(2S^{1/3}\) arcs per branch, or fewer than \(2^{111848068}\) in all.

## Limit for separate branch covers

Require coverage of the real octant at radius \(R=\sqrt A\) for
each branch separately. Count one unit per projection interval
plus one per integer level inside it, using any primitive dual
functional, direction or translate. Alternatively use compact
convex cells costing one plus the number of lattice points they
contain. The [narrow projection lemma](grid_circle_cover.md)
applied to each cell supplies a primitive dual functional of width
at most 16 times its cost in integer levels. This permits the
same lower bound for either choice and for mixtures of the two.

First, more than half the S branches with one fixed orientation
have shortest nonzero normal of length at least \(\sqrt\Delta/8\).
Divide normals by B to obtain \((aS-br,b)\) for \(r=s/B\).
The map \(U_0\mapsto r=-U_0/R_0\bmod S\) permutes multiples of
three modulo S, each occurring three times before reduction. Its
inverse is \(U_0=-r/\sqrt{1+r^2}\bmod S\) with root one modulo three.
For a short vector we can choose \(1\le b<\sqrt S/8\), and require
\(|aS-br|<\sqrt S/8\). For fixed b put \(g=\gcd(b,S)\). The first
component must be a multiple of g. Each such value allows g possible
residues r. This excludes at most \(\sqrt S/4+g\le3\sqrt S/8\)
residues per b, hence at most \(3S/64\) out of \(S/3\) slopes.

On a remaining branch, order the distinct normals used in the
cover by increasing length. The k-th has length at least
\(\sqrt{k\Delta}/32\). Indeed disks of radius \(\sqrt\Delta/16\)
around those normals have disjoint interiors. Comparing their
combined area with the enclosing disk gives the bound for
\(k\ge4\), and the shortest-vector bound handles smaller k.

Let C be the branch cost. Group physical projections by normal v
and denote the total union length for that normal by \(W_v\), in
units of \(v\cdot(X,Y)\). Then \(\sum W_v\le16\Delta C\).
The [angular inverse-image estimate](grid_circle_cover.md) bounds
the covered angle by \(2\pi\sqrt{W_v/(R\|v\|)}\) per normal.
Using at most C normals and Cauchy–Schwarz gives
\[
 \frac{\pi}{4}\le2\pi
 \sqrt{\frac{16\Delta C}{R}\cdot\frac{64\sqrt C}{\sqrt\Delta}},
 \qquad C\ge (R^2/(2^{32}\Delta))^{1/3}.
\]
With \(R>P/4\), the total cost exceeds
\(S^{4/3}/2^{13}>2^{111848051}\). This bound uses the whole real
octant per branch even where actual integer solutions are absent.

## Checks

For each \(P=3^a\) below take \(L=2^{\lfloor\log_2P\rfloor-9}\).
All times are single-thread CPU milliseconds. The two sweeps
produce full triples of address, odd coordinate and twice-odd
coordinate. FLINT tests just primality.

| a | Addresses | Points | Earlier steps | Arcs | Line levels | Skip ms | Earlier ms | FLINT ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 1 | 1 | 231 | 216 | 76 | 0.336 | 0.149 | 0.011 |
| 9 | 13 | 15 | 1,975 | 648 | 400 | 1.130 | 0.637 | 0.003 |
| 11 | 29 | 25 | 16,572 | 2,916 | 1,627 | 4.463 | 2.986 | 0.009 |
| 13 | 64 | 73 | 140,148 | 11,664 | 6,283 | 19.854 | 18.146 | 0.010 |
| 15 | 128 | 157 | 1,188,053 | 43,740 | 25,775 | 76.317 | 132.778 | 0.022 |
| 17 | 256 | 250 | 10,078,515 | 183,708 | 108,659 | 324.669 | 1,063.203 | 0.049 |

The triples agreed exactly, and independent integer factorization
checked the parity at each address. Direct circle counts agreed
through \(a=11\). An additional 128 windows tested other offsets,
single labels and endpoints with runs of up to 28 points. A
vertical branch carrying ten solutions was checked by direct
enumeration. Of the 2,187 slopes at \(a=17\), 37 had a short
exceptional normal. The large exponents use interval arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjointgoldskip.py
~~~

