# A positive binary theta series for the whole wheel word

## Protocol · 2026-12-19

Test whether a single univariate positive theta
series and its dilation by three can give the
[681-grid word](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md) including every
tail and wrap of the finite geometric polynomial.
Use \(T=2^K,\ T/2<T_*<T\), slope \(P=4T,\ Q=1\),
and the integral pencil
\[
 J=\begin{pmatrix}-1&1\\1&1\end{pmatrix},\qquad
 C_{P,Q}(v)=v^\top(PI+QJ)v .
\]
Sum the odd values modulo the two signs with
exponent \((C-1)/2\). Resolve both orientations
by the target coefficient alone. Bound the degree,
height isolation, integer support and the binary
product. Test the lower slopes \(T\) and \(2T\)
for leakage at geometric endpoints.

Can a different slope give an inexpensive unary
theta decomposition or a new integral symmetry?
For arbitrary positive primitive slopes bound the
determinant required to separate the real cone
even before selecting a representation. Try
diagonalization on a sublattice and rational
involutions of the four-variable form, including
large Pell translates. Check a constructive
alternative with discriminant proportional to
a square by multiplying the two square arguments
in the [real quadratic chart](quadratic_line_radius_strip_singular_grid_cmspinoddeisedge.md)
by \(u+\sqrt2\) for large odd \(u\). Charge the
remaining sublattice conditions explicitly.

For correctness check all outputs in the relevant
cone and their geometric tails for the two toy wheel
laws at \(k=6,s=2\) and \(k=7,s=4\), both at
\(M=7,\ d=3,\ b=1,\ T_*=7\cdot2^k\).
Use the power of two above \(T_*\) for \(T\).
Compare integer counts by an independent lattice
enumeration, then check weighted sums of 64
groups of one to four grids with seed 36127 per
width. Compare against omitting the odd-layer
test and against smaller slopes. Check the
orthogonal-column identity on primitive small
vectors and the diagonal sublattice on every
term through the small height bound. Reject any
exact identity on one discrepancy. No fitted
labels, large powers or production search.

## One series and its dilation

Write \(T=2^K,\ K=166490646,\ T/2<T_* \le T\).
The [wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md) uses \(T_*/T\) about .82622.
Take \(P=4T,\ Q=1\) for the first construction.
More generally take \(P>\sqrt2|Q|\) even, \(Q\)
odd and \((P,Q)=1\). Define the positive series
\[
 H(z)=\sum_{\substack{v\in\mathbb Z^2/\{\pm1\}\\
                         C_{P,Q}(v)\ {\rm odd}}}
             z^{(C_{P,Q}(v)-1)/2}.
\]
Write \(L(a,t)=a^2+t^2,\ W(a,t)=t^2+2at-a^2\).
Then \(C=PL+QW\). Either component of an odd-layer
pair is odd and the other is even. Thus \(L=1\bmod4\)
and \(W=-1\bmod8\) for odd first coordinate, \(+1\)
for odd second. In particular \(C=P\pm Q\bmod8\).

At an even \(y,\ x=1\bmod4\) take the coefficient
\[
                   [z^{Py+Qx-2}]\,H(z)H(z^3).                  \tag{1}
\]
The two form values must sum with weights \(1,3\)
to \(2(Py+Qx)=2Q\bmod8\). Only their residues
\(P-Q,P+Q\bmod8\), respectively, give this sum.
Thus the first pair has odd first coordinate, the
second odd second coordinate. Rotate the second
by a quarter turn to make its first coordinate
odd, reversing \(W\). The two independent signs
now give exactly the original orientation. Every
integer contribution has
\[
        2y'=L_1+3L_2,\qquad 2x'=W_1-3W_2,\qquad
        Py'+Qx'=Py+Qx ,
\]
with \(y'>0\) even, \(x'=1\bmod4,\ |x'|<\sqrt2 y'\).
The strict cone follows from irrational extreme
eigendirections of \(J\).

If \((x',y')\ne(x,y)\), then
\((x',y')=(x+Ph,y-Qh)\) for an even nonzero
integer \(h\). Thus
\[
   |h|(P-\sqrt2|Q|)< |x|+\sqrt2 y
\]
would be necessary for such a term. Every original
slot and every endpoint contribution including
its extra run at distance \(4q\) has
\(y<T_*,\ |x|<5T_*\). At \(P=4T,Q=1\) the inequality
is impossible. Hence (1) equals the **integer**
reflected coefficient on all these targets, including
the zeros outside the physical cone.

For the exact word let a run \([v,w)\) at a height
\(y\) have first rank \(l\), \(x_i=x_0+Ri\),
\(R=T_*/q,\ q=2^{14}\). With \(m=4q\), put
\(h_i=Py+x_i-2\) and \(D_*=PT_*+5T_*\). Set
\[
 E(z)=\sum_{\rm runs}\ \sum_{i=v,w}
      a^{l+i-v} z^{D_*-h_i-(m-1)R},\qquad
 W_m(z)=\prod_{j=0}^{\log_2 m-1}
           (a^{2^j}+z^{R2^j}).
\]
All degrees are nonnegative. The expansion of \(W_m\)
has coefficient \(a^{m-1-r}\) at \(z^{Rr}\), so
\[
             \boxed{[z^{D_*}]\,H(z)H(z^3)E(z)W_m(z)}
\]
is the entire 48-bit answer. This is a single
ordinary polynomial coefficient of index below
\(2^{2K+3}\) after truncation. Reversing the
geometric factor is essential for increasing
physical addresses. The two endpoint copies cancel
in characteristic two, leaving the run and its
zero tail. With the two residues \(P\mp Q\)
selected explicitly, one can use the two exponents
\((C-P\pm Q)/8\) instead. At \(Q=1\) these give
product index \((Py+x-2P-1)/4\) and step \(R/4\).
Here the minimum values in each layer are achieved
by the two coordinate vectors.

## Isolation and diagonalization

For a primitive positive slope let
\(\Delta=P^2-2Q^2\). On the line in (1) the norm is
\[
 N(h)=N-2(Px+2Qy)h-\Delta h^2,\qquad N=2y^2-x^2 .
\]
A positive value forces positive height on this
line since \(Py+Qx>0\). The displacement step on
\(y\) even, \(x=1\bmod4\) is \(c=2\) for even \(P\)
and \(c=4\) for odd \(P\). Isolation inside this
parity cone is equivalent to
\(c^2\Delta>N+2c|Px+2Qy|\) by testing both nearest
neighbors. Equality cannot occur since the norms
are odd. In particular \(\Delta>N/16\) is necessary
even if the slope was chosen for the individual
target. This statement concerns geometric isolation.
A distinct point might also have zero coefficient.

For integer columns \(v,w\) with determinant \(h\ne0\)
put \(p=v^\top w,\ j=v^\top Jw,\ z=v^\top Kw\)
where here \(K=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\)
denotes a matrix. Expansion gives
\(j^2-2p^2+z^2=2h^2\).
If the columns are \(C\)-orthogonal, then
\((p,j)=d(-Q,P)\) for some nonzero integer \(d\).
Indeed \(p=j=0\) would make \(w\) a rational
eigenvector of \(J\). Therefore
\[
                   d^2\Delta+z^2=2h^2 .
\]
For an isolated real target, diagonalizing this
way needs a sublattice of index above \(\sqrt{N/32}\).
Even allowing only competitors at displacements
that are multiples of \(12DM\), preserving the
two-part, classes at three, signed orientation
and every wheel residue, the same neighbor test
gives \(\Delta>N/(12DM)^2\). At production
\(N>2^{2K-5},\ D=2^{111490646},\ M<2^{47693}\),
so even this weaker index exceeds \(2^{54952299}\).
This does not include a further restriction to a
specific pair of high strides.

The index inequality can be sharp. Choose an odd
\(u\) just above \(4\sqrt T\), \(m_0=u^2-2\) and
\[
 P=2(u^2+2)+4u,\qquad Q=u^2+2+4u.
\]
Here \((P,Q)=1\) by \(P-2Q=-4u\).
The quantity \(P-\sqrt2 Q=(2-\sqrt2)(u-\sqrt2)^2\)
is enough for the same isolation including tails.
Putting \(r=a+t\) gives exactly
\[
 C_{P,Q}(a,t)=z^2+2v^2,\quad
    z=ur+2t,\quad v=r+ut,\qquad z=uv\bmod m_0 .
\]
All pairs in that congruence occur by
\(t=(uv-z)/m_0,\ r=v-ut\). The odd layer is
\(z\) odd. The above projection now has step
\(QR\) in the univariate coefficient. The
diagonal lattice has index \(m_0\), and pulling
back \(m_0\mathbb Z^2\) gives orthogonal columns
of index \(m_0=\sqrt{\Delta/2}\) in the original
lattice. Dropping the congruence would introduce
extra terms.

## Rational symmetries mixing the coordinates

A prime-researcher supplied the following bound
which also handles very unbalanced Pell translates.
Write \(B=\operatorname{diag}(I,3I)\),
\(J_4=\operatorname{diag}(J,J)\) and
\(A=B(PI+QJ_4)\). For any rational isometry \(S\)
of \(A\), let \(r\) clear the entries of \(S\),
\(H=rS\). If the isometry changes the pair of
original quadratic coordinates, then
\[
                          r\ \ge\ \sqrt{\Delta/48}.           \tag{2}
\]
For \(Q=0\) primitivity gives \(\Delta=1\) and
the bound is immediate. Otherwise by primitivity
there is an integral symmetric matrix \(D_0\) with
\[
 H^\top B H-r^2 B=Q D_0,\qquad
 H^\top B J_4 H-r^2 B J_4=-P D_0 .
\]
Since \(H A^{-1}H^\top=r^2 A^{-1}\), taking
the first trace against \(A^{-1}\) gives
\(P\,\mathrm{tr}(B^{-1}D_0)=
 Q\,\mathrm{tr}(J_4 B^{-1}D_0)\).
Both traces are integral after multiplication
by three. Thus
\[
 \mathrm{tr}(B^{-1}H^\top B H)-4r^2=Q^2 k/3
\]
for an integer \(k\).

Put \(Y=A^{1/2}HA^{-1/2}\). It is \(r\) times
an orthogonal matrix. Split into the two
eigenspaces of \(J_4\), each of dimension two.
The two off-diagonal blocks have equal squared
Frobenius norm \(f\le2r^2\) by comparing row
and column norms. In the trace above the
diagonal blocks retain weight one, and the
two others have weights
\((P+\sqrt2Q)/(P-\sqrt2Q)\) and its reciprocal.
Subtracting the original weights gives
\(8Q^2 f/\Delta=Q^2 k/3\). If \(f=0\) the
isometry commutes with \(J_4\), so it preserves
both \(B\) and \(BJ_4\). Otherwise \(k\ge1\)
and (2) follows. Thus a new integral isometry
cannot identify different output points in the
large isolated regime. An isometry preserving
both coordinates may still permute contributions
to one point. This bound is specific to linear
isometries, and does not bound the complexity
of extracting a scalar by other means.

## Replay and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisslope.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisslope.py) checked 16,928
primitive positive-slope orthogonal pairs, with
116 equalities in the index bound. On 21,771
then 87,122 target and tail coordinates the
\(4T\) slope matched all integer counts. At
the shorter slope \(2T\) it was the **tails**
that aliased, at 610 and 2,190 coordinates,
respectively. At slope \(T\) there were also
1,564 and 5,916 errors on the ordinary address
ranges. Including the even layer changed 345
then 1,060 parities. All 128 aggregated field
words agreed with the bivariate implementation,
125 nonzero. The diagonal congruence reproduced
3,613 then 7,150 binary terms, each distinct.
One replay used .53 M4 CPU seconds, .54 wall
and 71,401,472 bytes peak RSS.

On the actual wheel at \(P=4T\), all odd-layer
vectors of length squared below \(T/16\) have
distinct values modulo sign. Equality first
forces equal lengths since \(|W|\le\sqrt2 L\),
then equal oriented squares as in the
[original chart](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md), using the
residue of \(W\) to fix the orientation. The
rectangle \(0<a<\sqrt T/8\) odd,
\(0\le t<\sqrt T/8\) even therefore gives at
least \(2^{K-8}\) distinct terms already below
the smallest physical product target. Literal
enumeration is infeasible. The univariate formula
retains the whole [circle price](quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle.md),
including the .50308565 conditional floor, all
681 inputs, one proof and independent replay.
The acquisition allowance is 180.70372–203.84772
modeled T4-days. No production timing was measured.
