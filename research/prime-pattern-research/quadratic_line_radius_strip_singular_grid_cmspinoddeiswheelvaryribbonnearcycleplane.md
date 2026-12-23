# Deterministic partial-coordinate recovery on the dyadic cube

## Statement · 2026-12-19

Use the [dyadic circle](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) and
[signed-coordinate convention](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerow.md).
Fix any legal anchor and grid. Given one odd residue
\(x_0\bmod 2^r\) of the first positive coordinate,
allow every integer in the small offset interval,
before asking which offsets the slots actually use.

* At \(4r\ge3k+6996\), starting at **124,574,052
  bits**, all solutions lie on one computable affine
  line. At most two candidates survive the high
  congruence over the entire offset interval. They
  can be recovered in polynomial bit work in \(k\).
* At \(3r\ge2k+4071\), starting at **110,732,293
  bits**, all solutions lie on one computable affine
  plane. Each fixed offset cuts at most two candidates
  from the plane. An alternative enumerating the low
  affine lattices over all supplied residues has
  total cost \(O(2^r\operatorname{poly}(k))\) at the
  plane threshold, including empty cells and all
  integer offsets.
* On the uniform anchor, any list of \(L_0\) initial
  residues chosen from the grid and \(b_0\) bits
  of anchor information has probability below
  \(L_0 2^{b_0+36-r}\) of meeting any representation.
  This last bound uses the odd wheel as well as
  the common dyadic residue.

The two geometric assertions hold pointwise on
the original labels, for both ordinary and primitive
counts, without a distributional assumption or
a known representation. They are sufficient
precision bounds. No optimality is asserted.

## Equal-size signed lifts and the small offset

Use
\[
 \begin{gathered}
 k=166096404,\quad d=k-2047,\quad X=2^{2k},\quad
 S=2^{d+1},\quad M=8X,\quad K=2^{k+449},\\
 m=SW,\quad A=A_0+ma,\quad 0\le a<K ,
 \end{gathered}
\]
with \(W\) the odd primorial through 1,129 and
\(P=\prod_{j=0}^{23}r_j<2^{2472}\) the product of
the sampled odd primes. The [offset construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
gives distinct subset offsets \(D_e\) with
\[
   P N_e=PA-S D_e\bmod M,\qquad
      0\le D_e\le D_*<Z=2^{4068}.
\]
The bit at index \(j\) of a genuine subset is set
exactly when \(S D_e\) is nonzero modulo \(r_j\).
Use these tests to propose the tag, then verify
the entire offset by addition. They avoid a
precomputed list of \(2^{24}\) offsets.

Put \(R=2^r,\ T=2^t,\ t=k-r-1\). Throughout take
\(r\le d-2\), so \(t\ge2048\). Select odd
\(0<x_0<R\). Every possible \(x\) is uniquely
\[
           x=x_0+Ru,\qquad 0\le u<T .
\]
This is the entire positive range \(x<2^{k-1}\)
in the chosen residue. Normalize \(y\) to the
sign \(y=1\bmod4\). Since \(8R\mid S\), the
common norm congruence implies
\[
             y^2=(A-4x_0^2)/3\bmod 8R .                   \tag{1}
\]
The right side is one modulo eight. A unit square
has a unique root modulo \(4R\) with this sign:
the four roots modulo \(8R\) reduce to two opposite
classes modulo \(4R\). Lift by bits or precision
doubling as in the signed-coordinate proof.
For the representative \(0<y'<4R\), set
\[
       y_0=y'-2^k,\qquad y=y_0+4Rv,\quad 0\le v<T .
\]
The first lift is strictly above \(-2^k\), the
last strictly below \(2^k\), and they cover the
chosen class in the open interval. Neither zero
nor either even endpoint can occur. Each positive
pair is represented once by the sign choice.

Set
\[
 B=2^{r-1},\qquad E=S/(8R)=T/2^{2048},\qquad
 C=\frac{P(4x_0^2+3y_0^2-A)}{8R},\qquad
 \ell(u,v,D)=C+P x_0u+3P y_0v+ED.
\]
The division in \(C\) is exact by (1). For any
integer \(0\le D<Z\), the complete norm test modulo
\(M\) is equivalent to
\[
 \begin{split}
             \ell(u,v,D)&=0\bmod B,\\
      \ell(u,v,D)/B+P(u^2+12v^2)&=0\bmod 8T^2 .             \tag{2}
 \end{split}
\]
Indeed the quadratic term before division by \(8R\)
is \(4PR^2(u^2+12v^2)\), and \(M/(8RB)=8T^2\).
After offset membership is verified, (2) recovers
integer equality: \(P\) is odd and both the norm
and label are strictly between zero and \(M\).
Take \(|y|\), keep the label's prescribed tag
and require \(\gcd(x,|y|)=1\) for the primitive
version. Here \(\gcd(2x,y)=\gcd(x,y)\).

## A common plane and a stronger line criterion

The first congruence of (2) has an affine integer
lattice of index \(B\), since \(P x_0\) is odd.
Obtain a representative and basis by inversion
modulo \(B\). Scale the third coordinate by \(T/Z\)
and center the resulting box at
\[
      \big((T-1)/2,(T-1)/2,T(Z-1)/(2Z)\big).
\]
All scaled points have distance strictly below
\(\sqrt3 T/2\) from this center. The lattice
covolume is \(BT/Z\). Rational scaling and the
center can be handled by clearing a common
denominator before exact lattice operations.

Use LLL with parameter \(3/4\) and Gram-Schmidt
lengths \(h_1,h_2,h_3\) in dimension three.
Then \(h_{j+1}\ge h_j/\sqrt2\), hence
\[
           BT/Z=h_1h_2h_3\le 2^{3/2} h_3^3 .
\]
If \(3r\ge 2k+4071\), then \(B\ge16 T^2 Z\).
Since \(16>2^{3/2}3^{3/2}\), \(h_3>\sqrt3 T\).
Project the center minus the affine representative
onto the last Gram-Schmidt direction, dividing the
inner product by its squared length. The integer
coefficient must round to the nearest integer.
A tie is impossible for a candidate. After fixing
that coefficient, all hits lie in the affine
plane generated by the first two basis vectors.
If \(h_2\ge\sqrt3 T\), repeat the same projection
after updating the representative. This leaves
one affine line.

Assume instead that \(h_2<\sqrt3 T\). Undo the
third-coordinate scaling on the first two basis
vectors and let \((a_1,a_2,a_3)\) be their integer
cross product. The scaled area is exactly
\(h_1h_2<3\sqrt2 T^2\), so
\[
        |a_1|,|a_2|<3\sqrt2\,TZ,\qquad
                     |a_3|<3\sqrt2\,T^2 .                  \tag{3}
\]
Both vectors are in the homogeneous low lattice.
Solving their first coordinate using the odd
coefficient in (2) shows that for some \(\lambda\)
\[
       (a_1,a_2,a_3)=\lambda(P x_0,3P y_0,E)\bmod B .
\]
This computation divides by a unit only. Since
\(E\mid B\), we have \(E\mid a_3\), and
\(a_3/E=\lambda\bmod B/E\). Also
\(4x_0^2+3y_0^2=A=-1\bmod B\) by (1) and the wheel.
Consequently
\[
        12a_1^2+a_2^2+3P^2(a_3/E)^2=0\bmod B/E .            \tag{4}
\]
The left side is strictly positive because the
two basis vectors are independent. But (3) bounds
it strictly below
\[
       18 T^2(13\cdot2^{8136}+3\cdot2^{9040})
                   <2^{9046}T^2 .
\]
Here \(T/E=2^{2048}\) and \(P<2^{2472}\).
The inequality \(4r\ge3k+6996\) is exactly
\(B/E\ge2^{9046}T^2\), since
\(B/E=2^{2r-k+2048}\). This contradicts (4).
Thus the second projection indeed works at
the claimed line threshold.

At the plane threshold alone, the remaining
case (3) still has \((a_1,a_2)\ne(0,0)\).
Otherwise \(\lambda=0\bmod B\) forces \(B\mid a_3\),
contrary to (3) and the plane bound. For any fixed
offset the two free integer coefficients thus obey
one nontrivial linear equation in their third
coordinates. Extended gcd either rejects it or
gives all its solutions on an integer line.
This is one option for processing the plane;
using it separately on every slot costs the
factor \(2^{24}\).

## At most two solutions on either kind of line

Clip the integer parameter of the line by the
three box intervals, using signed integer ceilings
and floors and rejecting a failed constant
coordinate. One may also clip \(D\le D_*\).
Empty and singleton lines are immediate. Otherwise
write the surviving progression as
\[
        (u,v,D)=(u_b,v_b,D_b)+i(h,j,l),\qquad 0\le i<L .
\]
The two coordinate steps cannot both vanish.
If they did, (2) would force \(B/E\mid l\),
where \(B/E>Z\) already at the plane threshold.
There is no room for that step in the box.

Let \(z=\min(\nu_2(h),\nu_2(j))\), using infinity
at zero. A nonzero coordinate step has magnitude
at least \(2^z\), so \(z<t,\ L\le2^{t-z}\).
Substitution into the second congruence in (2)
gives \(F(i)=A_2 i^2+B_2i+C_2=0\bmod 2^{2t+3}\),
where
\[
 \begin{split}
  A_2&=P(h^2+12j^2),\\
  B_2&=(P x_0h+3P y_0j+El)/B+2P(u_b h+12v_bj),\\
  C_2&=\ell(u_b,v_b,D_b)/B+P(u_b^2+12v_b^2).
 \end{split}
\]
Both linear divisions are exact. Importantly,
\[
                     \nu_2(A_2)\le2z+4 .
\]
After dividing the two steps by \(2^z\), an odd
first step gives valuation zero. For an even
first step \(2a\) the other step \(b\) is odd,
and \(4(a^2+3b^2)\) has valuation two or four
according to the parity of \(a\).

For two distinct roots \(i_1,i_2\), factoring
the difference \(F(i_1)-F(i_2)\) gives
\[
      A_2(i_1+i_2)+B_2=0\bmod 2^{t+z+4}
\]
since \(\nu_2(i_1-i_2)\le t-z-1\). A third root
would give \(2^{t-z}\mid i_2-i_3\), impossible
in the stated half-open interval. This argument
allows an even offset step or even coordinate
steps with no assumption of primitive content.

For constructive recovery divide the congruence
by the common power of two of all coefficients.
The remaining modulus \(2^n\) has \(n\ge2(t-z)-1\).
If the linear coefficient is odd, lift the simple
roots from modulo two. If both the leading and
linear coefficients are even the constant is odd,
giving no solution. Otherwise complete the square
using the odd leading coefficient and half the even
linear coefficient. A zero right side means the
square base is divisible by \(2^{\lceil n/2\rceil}\).
For valuation \(2s<n\), divide out \(2^{2s}\),
lift at most four unit roots (test precisions one
and two directly), and restore classes of the base
modulo \(2^{n-s}\). Odd valuation is impossible.
All resulting class moduli are at least \(2^{t-z}\).
Invert the odd leading coefficient, intersect with
\([0,L)\) and check (2), the slot, norm and gcd.
There is no scan over possible powers of two in
the coordinate content.

## Aggregate work at the plane threshold

There is a deterministic alternative to making a
line per slot. At the stated plane precision,
enumerate all affine lattice points in the centered
ball for every \(x_0\), then test both (2) and
offset membership. One can bound the **total**
cost of all low candidates even with the entire
integer offset interval. The following argument
assumes \(t\ge6580\), which holds at both stated
starting precisions.

As in the [near-square enumeration bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearplane.md),
backward enumeration visits at most a constant
times \(\prod_i(1+T/h_i)\) nodes per cell.
The LLL vectors have norms at most \(2h_i\).
All homogeneous combinations with coefficients
at most \(T/(6h_i)\) in absolute value then lie
in the ball of radius \(T\). Their number is at
least a constant times the node bound. It suffices
to count, over all cells, the homogeneous vectors
\[
 |a|,|b|\le T,\quad |c|\le Z,\quad
              P x_0 a+3P y_0 b+E c=0\bmod B .               \tag{5}
\]
The zero vector costs \(R/2\) in total. The case
\(a=b=0\) forces \(c=0\) by \(B/E>Z\).

For the other vectors put
\(L_2=2^{\min(\nu_2(a),\nu_2(b))}\le T\).
Unless \(L_2\mid Ec\) the vector contributes
nothing. Set
\[
       u=a/L_2,\quad v=b/L_2,\quad w=-Ec/L_2,\quad
       H=B/L_2,\quad w'=w/P\bmod H .
\]
At least one of \(u,v\) is odd. Count the possible
cells by the necessary equations modulo \(H\)
\[
   ux_0+3v y_0=w',\qquad 4x_0^2+3y_0^2=-1 .
\]
Each solution gives at most \(R/H=2L_2\) choices
for \(x_0\) and that choice fixes the signed
\(y_0\) of (1).

When \(L_2<E\), \(w'\) is even and both \(u,v\)
must be odd. Eliminating \(y_0\) gives
\[
   (u^2+12v^2)x_0^2-2uw'x_0+(w'^2+3v^2)=0\bmod H .
\]
Its leading coefficient is odd and its completed
square has right side
\(-3v^2(u^2+12v^2+4w'^2)\), also odd.
There are at most four roots. For each \(L_2\)
the count of possible difference vectors is
\(O(Z(T/L_2)^2)\). Multiplying by at most \(8L_2\)
cells and summing over these powers gives \(O(ZT^2)\).

When \(L_2\ge E\), one has
\(|u|,|v|\le2^{2048}\) and \(|w|\le Z\). The positive
integer
\[
          P^2(u^2+12v^2)+4w^2<2^{9044}
\]
controls the valuation of the completed-square
right side. If \(v\) is odd use the same elimination
as above. The leading coefficient can cost at
most 16 lifts when solving for \(x_0\), by the
valuation bound on \(u^2+12v^2\). If \(v\) is
even, \(u\) is odd. Eliminate \(x_0\) instead,
obtaining leading coefficient \(3(u^2+12v^2)\)
in \(y_0\) and completed-square right side
\(-3u^2(u^2+12v^2+4w'^2)\). The modulus here
exceeds \(2^{9046}\). The square-root count and
the \(2L_2\) final lifts together give at most
\(2^{4530}L_2\) cells for either elimination.
Summing over the remaining powers of two costs
\[
        O(2^{4530}ZT^2/E)=O(2^{6578}ZT)=O(ZT^2).
\]
Thus all nodes and all terminal checks cost
\(O((R+ZT^2)\operatorname{poly}(k))\), which
is \(O(R\operatorname{poly}(k))\) by the plane
threshold. This is an amortized count for every
fixed grid and anchor. It does not make every
individual plane inexpensive.

## Selecting the initial residues

Fix a grid and one residue \(x_0\). Each of its
\(T\) values of \(x\) has \(2^{2048}\) possible
signed \(y\)'s in one progression of step \(2^d\)
from the full common congruence modulo \(S\).
This congruence is independent of the anchor.
All actual labels are also one modulo \(W\).
The number of pairs of residues modulo \(W\)
on \(4x^2+3y^2=1\) is
\[
       6\prod_{\substack{p\mid W\\p>3}}
          \left(p-\left(\frac{-3}{p}\right)\right)<7W .
\]
Indeed at three there are two choices of \(x\)
and three of \(y\). For \(p>3\) the norm-one
group has size \(p-1\) in the split case and
\(p+1\) in the nonsplit case (the norm map from
the quadratic field is onto). For the upper
bound keep only the increasing factors at primes
\(6j-1\), obtaining the ratio at most
\(2\exp(1/5+\log(1127/5)/6)<7\).

The two steps \(R,2^d\) are units modulo \(W\).
For each pair of wheel residues there are at most
\(\lceil T/W\rceil\lceil 2^{2048}/W\rceil\)
coordinate choices, even though the initial
signed \(y\) depends on \(x\). Since
\(2^{1589}\le W<2^{1590}\) and \(T\ge2^{2048}\),
the total is below \(8T2^{2048}/W\le T2^{462}\).
Each pair and each slot determine at most one
anchor by integer equality. Division by \(K\)
and a union over slots give probability below
\(2^{36-r}\) of meeting any point in this cell.

One can fix independent randomness and union over
all \(2^{b_0}\) possible advice strings and \(L_0\)
residues per string. The resulting bound
\(L_0 2^{b_0+36-r}\) allows arbitrary functions
of the anchor as the advice, with the list fixed
before further access. It leaves open a method
that uses the full anchor to choose the initial
residues.

Both cell scans still have exponentially many
initial addresses. The [angular block approach](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md)
applied to the original conic separately per slot
has a smaller exponent before polynomial costs.
The partial-coordinate calculation gives an exact
test for any proposed short list. This paper proof
has no timings, fitted ranks or measured gain in
the [annual acquisition cost](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md).
