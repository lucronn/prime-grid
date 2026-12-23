# Lower bounds for the paired square with all table gates before squaring

This note covers four
quadratic product gates with any placement of the remaining budget, and
five quadratic product gates with all three table gates on linear forms.
The five-product cases involving one or more table gates on quadratic
forms are treated in the [output scaling proof](prime_norm_window_wheel_quarticshearspost.md).
The [shear and diagonal note](prime_norm_window_wheel_quarticshears.md)
gives the motivating arithmetic.

## Model and objective

Write \(k=\mathbb F_p\), where \(p\equiv3\pmod4\), and
\(K=k[i]\), \(i^2=-1\). Bar denotes conjugation and
\(N(z)=z\bar z\). The parameter \(q\) takes at least 512 distinct
values of norm one. All maps below must use the same wiring and
phase-independent linear combinations for all these values.

Count one gate for each product of two scalar linear forms and one gate
for multiplying a scalar linear or quadratic form by an arbitrary
phase-indexed scalar in \(k\). Call the latter gates pre and post
respectively. Fixed \(k\)-linear combinations of available forms of the
same degree are free, including bypasses. A gate acts on a single base
field coordinate. The model assumes homogeneous forms and permits
arbitrary functions of the phase in the tables. It does not cover a
phase-dependent change of wiring, free variable linear maps, or sharing
data products among different input pairs.

For \(C=(1+q)/4\) consider the two Gaussian outputs
\[
 (L^2-C(L-R)^2,\ R^2-C(L-R)^2).
\]
Absorb any conjugation of the right argument into a fixed linear map.
Set \(A=L-R,\ B=L+R\). Taking twice the sum and twice the difference
of the outputs gives the equivalent map
\[
 F_q(B,A)=(B^2-qA^2,\ 2AB).
\]
Both changes of coordinates are invertible. The direct implementation
uses three Gaussian squares at two scalar products each, plus three
products for the fixed-phase Gaussian multiplication. The question
here is whether eight paid gates can suffice.

A basic fact used repeatedly is that a polynomial \(z(t)\) over \(K\)
whose norm is a fixed constant at more than \(2\deg z\) distinct
arguments in \(k\) must be constant. Indeed the norm polynomial is then
constant identically, but a nonconstant polynomial has a nonzero
leading norm coefficient. An affine line intersects any nonzero norm
circle in at most two points.

### Gate count reductions

The four output coordinates are independent quadratic forms, since
setting \(A=0\) tests the first two coordinates and the remaining
bilinear product spans \(K\). At least four quadratic gates are needed.

At least three table gates are also needed, regardless of the number
of quadratic gates. Restrict to \(B=0\). With at most two table gates
including a pre gate, choose a fixed nonzero \(A\) annihilating the
first pre gate's input. The output is polynomial of degree at most two
in the single remaining table value, contradicting the norm fact for
\(-qA^2\). With only post gates, project the first output onto a fixed
nonzero scalar functional that annihilates the last gate's contribution.
The remaining quadratic form in \(A\) is affine in at most one scalar.
The required forms vary on a nonsingular conic in the plane of real and
imaginary parts of \(A^2\), since multiplication by a fixed nonzero
functional gives an invertible coefficient map from \(q\). This
contradicts the line bound. The same argument applies to the isolated
correction \(C Z^2\) after subtracting the fixed term and scaling. It
needs at least two quadratic and three table gates, attained by the
usual square followed by a three-product multiplication.

Thus at budget eight the only possibilities to examine are four
quadratic gates with at most four table gates or five quadratic gates
with three table gates. The rank of a scalar quadratic form means
the rank of its symmetric matrix over \(k\). A product of two scalar
linear forms has rank at most two.

## Four quadratic gates

Use the pairing \(\langle a,z\rangle=\operatorname{Re}(\bar a z)\).
A fixed scalar projection of the output has the form
\[
 P_{a,b}=\operatorname{Re}\big(\bar a(B^2-qA^2)+2\bar b AB\big).
\]
Its rank over \(k\) is twice the rank over \(K\) of the symmetric matrix
with entries \(\bar a,\bar b,\bar b,-q\bar a\) in row order. This follows
by polarization. The real-part pairing on \(K\) is nondegenerate
as a \(k\)-bilinear pairing, so the radical over \(k\) is exactly
the kernel of this matrix over \(K\).
A nonzero fixed projection can have rank below four for at most one
phase, since that requires \(-q\bar a^2=\bar b^2\).

Choose \(r^2=-q\) in \(K\). Every norm-one element is a square in \(K\),
as \(p+1\) divides \((p^2-1)/2\). For each phase the output span
splits as the two coordinate planes of \((B+rA)^2\) and \((B-rA)^2\).
Every nonzero member of either plane has rank two and a sum with both
parts nonzero has rank four, by the invertible change to the two
Gaussian arguments. The four product gates must be independent and
span this output space even if there are post gates. Hence two are in
each plane. Their factor forms are independent within each product
and both lie in the corresponding two-dimensional space of linear
forms on \(B\pm rA\). This follows from the image of the polarized
matrix of a product of independent linear forms.

Fix the assignment of the two plus gates on a subset of at least
\(\lceil512/6\rceil\) phases by pigeonhole. If there are at most two
pre gates, every factor is a fixed form plus fixed multiples of their
outputs \(U_1,U_2\) in topological order. Zero dummy gates may be
inserted. In one product on each side, take a fixed nonzero combination
of its two factors to remove \(U_2\). Each result is nonzero and must
involve \(U_1\), since the linear-form planes at distinct phases on
one side intersect trivially. Rescale the two results to have equal
coefficient on \(U_1\).

Their difference \(H=(H_B,H_A)\) in the pairing coordinates of the
linear forms is fixed and nonzero. Put \(s=\bar r\), so the planes have
the form \((z,\pm s z)\). The projection of \(H\) onto the plus plane
along the minus plane is
\[
 \left((H_B+s^{-1}H_A)/2,\ (H_A+sH_B)/2\right).
\]
It is the plus result above, which lies on a fixed affine line because
\(U_1\) is a scalar multiple of a fixed form. At least one component
of the displayed pair ranges over a translated nonzero norm circle
on a further subset of at least half these phases, because
\(N(s)=\pm1\). The line bound gives a contradiction. This proves at
least three pre gates are needed.

With at most one post gate, there are at least three independent fixed
output projections that avoid it. Their expressions are fixed linear
combinations of the four products. These combinations form a subspace
of dimension at least three in \(k^4\), so they intersect the coordinate
plane of the two plus products nontrivially. This gives a fixed nonzero
output projection of rank two throughout the subset, a contradiction.
Thus at least two post gates are also needed, for a total of at least
nine gates in this case.

## Five quadratic gates with all three table gates on linear forms

### Removing dependence on B from the table inputs

On the simultaneous kernels of the first two pre gates' underlying
fixed input forms, their outputs vanish. If a fixed point here had
\(A\ne0\), subtracting the first output from the fixed \(B^2\)
would give \(qA^2\) as a polynomial of degree at most two in the
last scalar, impossible by constant norm.
The intersection has dimension at least two and therefore is exactly
\(A=0\). The first two forms are independent and depend only on \(A\).
Use them as coordinates \(x,y\) of \(A\), so the first two pre gates
are \(t_1 x,\ t_2(y+c t_1 x)\).

If the third input had a nonzero \(B\) component, set \(x=0,y=1\)
and choose \(B=B_0+B_1t_2\) to null that input. Every factor is affine
in \(t_2\), so \(qA^2\), obtained by subtracting the first output from
\(B^2\), is polynomial of degree at most two. This again contradicts
the norm fact. All three pre gates therefore act on \(A\) alone.

### Normalized product matrices

The fixed output map from the five products has rank four. Its
one-dimensional kernel has a generator with all entries nonzero,
since a zero entry would make that individual product a fixed nonzero
projection of rank at most two for all phases. Divide each product by
the corresponding kernel entry to obtain \(Q_i\), \(0\le i<5\).
Every difference is a fixed output projection
\[
 Q_i-Q_j=P_{a_i-a_j,b_i-b_j}.
\]
The five points \((a_i,b_i)\) are affinely independent over \(k\),
because the four differences with a fixed base index form a basis of
the row space in product coordinates. In particular any pair of
products has difference of rank four for all but at most one phase.

Identify \(K\) with \(k^2\) in its usual basis. Write \(T_z X=z\bar X\)
for the symmetric traceless matrix of an anti-linear map. Complex-linear
maps mean multiplication by an element of \(K\). Every real-coordinate
linear map decomposes uniquely into a complex-linear and an anti-linear
part. In the following, real coordinates mean coordinates over \(k\).
The scalar matrix of \(Q_i\) has block form
\[
 \begin{pmatrix}
 S_i&M_i+D(q)\\ (M_i+D(q))^\top&K_i(q)
 \end{pmatrix},
 \qquad
 S_i=\tau I+T_{a_i},\qquad M_i X=mX+b_i\bar X .
\]
Here \(S_i\) is fixed because the pre gates only act on \(A\).
Choose a base phase with \(D=0\). The common \(\tau,m\) and the common
variation \(D\) follow from the differences above, translating all
\(a_i,b_i\) by common constants as needed. In particular
\[
 K_i(q)-K_j(q)=-T_{(a_i-a_j)\bar q}.                 \tag{1}
\]
When \(S_i\) is invertible the rank bound forces the Schur complement
to vanish, hence
\[
 K_i(q)=(M_i+D(q))^\top S_i^{-1}(M_i+D(q)).          \tag{2}
\]
When \(S_i\) is singular, the two factors restricted to \(B\) span at
most a line, since independent factors give rank two. In this case
all columns of \(M_i+D(q)\) lie on that fixed line or vanish.

Classify the cases by the dimension of the span of all column images
of \(D(q)\). This dimension is independent of the base phase.

### Dimension zero

All mixed blocks are fixed and every gate with invertible \(S_i\)
is fixed by (2). Such gates all have the same \(a_i\) by (1), so
there are at most three by affine independence.

First suppose \(\tau=0\). Then any singular \(S_i\) is zero. There is
an invertible gate since the \(a_i\) span an affine plane. A gate with
\(S_i=0\) and nonzero mixed block has one factor depending on \(A\)
alone. The direction of that factor is fixed by the row space of the
mixed block. On its nonzero kernel in \(A\) the gate vanishes, but
comparison with an invertible gate in (1) requires variation on that
kernel, since \(a_i=0\) and \(a_j\ne0\). This is impossible. A gate with
both blocks zero depends on \(A\) alone. Two such gates have difference
of rank at most two, so at most one can occur, giving too few gates.

Now let \(\tau\ne0\). Each singular \(S_i\) has rank one. For the
common complex-linear \(J\) given by multiplication by \(m/\tau\),
we have \(M_i=S_iJ\) on every singular gate. Indeed both maps take
values in the same real line and have the same complex-linear part.
Their difference is anti-linear, hence either zero or invertible.
It follows that \(b_i\) depends affinely on \(a_i\) for all singular
gates, so at most three are singular. There are at least two of each
type. The singular \(a_i\) are pairwise distinct.

Make the fixed substitution \(B'=B+JA\). Every singular gate has
zero mixed block in these coordinates and a remaining \(A\) block
\(R_i(q)\) of rank at most one. Invertible gates remain fixed.
Compared to any invertible gate \(j\), equation (1) in the new
coordinates gives
\[
 R_i(q)=F_i-T_{(a_i-a_j)\bar q}
\]
for a fixed symmetric \(F_i\), since the coordinate change adds only
fixed terms. Writing \(F_i=\lambda_i I+T_z\), the zero determinant
requires \(N(z-(a_i-a_j)\bar q)=\lambda_i^2\) for all phases.
The line bound after expansion forces \(z=0\), as \(a_i\ne a_j\).
In particular \(\lambda_i^2=N(a_i-a_j)\ne0\).

For two singular gates \(i,l\), direct substitution using \(M_i=S_iJ\)
shows \(F_i-F_l=-J^\top(S_i-S_l)J\). This is both scalar and traceless,
so it vanishes. Since \(S_i-S_l\) is invertible, \(J=0\). Now \(m=0\),
and the fixed \(A\) block of the invertible gate \(j\) is
\(T_{b_j}^\top S_j^{-1}T_{b_j}=\lambda_i I\). This forces \(b_j\ne0\)
and \(S_j\) scalar, since \(T_b^\top T_b=N(b)I\). An invertible scalar
multiple of the anisotropic norm cannot factor into two linear forms
on \(B\). This contradicts the product representation.

### Dimension one

Write \(D(q)=u\ell(q)^\top\) with a fixed nonzero column \(u\).
Every singular gate's two restricted \(B\) factors lie in the line of
\(u\). Two such gates would have a common unused \(B\) direction and
their difference would have rank at most three. There are thus at
least four invertible gates, and some two have distinct \(a_i\).
On these gates let
\[
 H_i=S_i^{-1},\quad \lambda_i=u^\top H_i u,\quad
 d_i=M_i^\top H_i u .
\]
Then (2) reads
\[
 K_i=M_i^\top H_iM_i+d_i\ell^\top+\ell d_i^\top+
                   \lambda_i\ell\ell^\top.
\]
For a pair with distinct \(a_i\), (1) recovers both coordinates
of \(q\) from this matrix difference. Thus the \(\ell\)'s are
distinct and cannot lie on an affine line, by the polynomial norm
argument. Taking the trace of the difference shows that
\(\lambda_i\ne\lambda_j\) for this pair. Otherwise \(d_i=d_j\)
by noncollinearity and the difference would be fixed.

By completing the square in the trace identity, the \(\ell\)'s
lie on a nonzero norm circle. Center the circle by shifting all
\(M_i\) by the same \(u\ell_0^\top\) and replacing \(\ell\) by
\(\ell-\ell_0\). Here \(\ell_0=-(d_i-d_j)/(\lambda_i-\lambda_j)\),
so each \(d_i\) changes by \(\lambda_i\ell_0\). The trace identities give
\(d_i=d_j\) for all invertible gates, since the squared length
of \(\ell\) is now constant. The differences (1) therefore vary
only through \((\lambda_i-\lambda_j)\ell\ell^\top\).
Subtracting their values at two distinct phases shows the \(a_i\)
are affine in \(\lambda_i\) with nonzero slope. Equal \(\lambda_i\)
would imply equal \(S_i\) and equal \(d_i\), forcing equal \(b_i\)
since any nonzero \(M_i-M_j=T_{b_i-b_j}\) is invertible. This violates
affine independence. There are at least four distinct \(\lambda_i\).

Write \(S_i=S_*+\lambda_i T\) where \(T\) is a fixed invertible
traceless matrix. The identity
\[
 u^\top\operatorname{adj}(S_*+tT)u=t\det(S_*+tT)
\]
holds at each \(t=\lambda_i\). Its left side is at most linear
and the right side is cubic with leading coefficient \(\det T\ne0\).
Four roots are impossible.

### Dimension two and the common conic

All \(S_i\) are invertible. All \(a_i\) are distinct. Indeed if two
\(S_i\)'s agree then \(M_i-M_j\) is invertible. Comparing (1) and (2)
to their base values shows that \((M_i-M_j)^\top S_i^{-1}D(q)\)
is skew-symmetric. Then \(D(q)\) lies in a one-dimensional matrix
space, forcing \(q\) polynomial of degree at most two in one scalar
by any other difference with distinct \(a\)'s, impossible.

Put \(H_i=S_i^{-1}\) and fix \(A\ne0\). The moving point
\(W=D(q)A\) has 512 or more distinct values, since the differences
\[
 (M_iA+W)^\top H_i(M_iA+W)
 -(M_jA+W)^\top H_j(M_jA+W)
 =-A^\top T_{(a_i-a_j)\bar q}A                         \tag{3}
\]
recover \(q\) by a fixed linear map for this \(A\). The \(a_i-a_j\)
span the plane and multiplication by \(A^2\) is invertible. In
particular \(q\) is a quadratic polynomial map of \(W\). On any line
at most four points \(W\) can occur. Otherwise the degree-four norm
identity on that line would force \(q\) constant there.

For any coefficients \(h_i\in k\) with
\(\sum h_i=\sum h_i a_i=0\), form
\[
 H=\sum h_i H_i,\qquad
 G=\sum h_i H_i M_i,\qquad
 J=\sum h_i M_i^\top H_i M_i .
\]
Then all the points \(W\) satisfy
\[
 W^\top H W+2W^\top G A+A^\top J A=0.                 \tag{4}
\]

#### If every H vanishes

For every choice of \(h\), (4) forces \(GA=0\) and \(A^\top J A=0\)
for each nonzero \(A\), since the points are noncollinear. Thus
\(G=J=0\). By linear algebra the three lists \(H_i,H_iM_i,M_i^\top H_iM_i\)
are each affine functions of \(a_i\) on the five points, entrywise.

If \(\tau\ne0\), then
\(H_i=(\tau I-T_{a_i})/\det S_i\).
The map \((1,a_i)\mapsto \tau I-T_{a_i}\) extends to a linear
isomorphism from three coordinates to symmetric matrices.
Consequently the affine dependence of \(H_i\) gives one linear map
on \(k^3\) with eigenvectors \((1,a_i)\) and eigenvalues \(1/\det S_i\).
A proper two-dimensional eigenspace contains at most two of these
points, since the affine line it cuts out meets the fixed determinant
circle in at most two points. A one-dimensional eigenspace contains
at most one. Distinct eigenspaces have direct sum, so the map must
be scalar. The determinants are common. The anti-linear coefficient
\((\tau b_i-a_i\bar m)/\det S_i\) of \(H_i M_i\) now makes \(b_i\)
affine in \(a_i\), contrary to affine independence.

If \(\tau=0\), we have \(H_i=T_{r_i}\) with \(r_i=1/\bar a_i\).
The affine description is \(r_i=c+d a_i+e\bar a_i\) for fixed
\(c,d,e\in K\). No three \(a_i\) are collinear, since on a line
the product of the affine function \(c+d a+e\bar a\) and the
nonconstant affine function \(\bar a\) cannot equal 1 at three points.
The two conics
\[
 1=c\bar a+d N(a)+e\bar a^2,\qquad
 1=\bar c a+\bar d N(a)+\bar e a^2
\]
therefore coincide. Indeed five points with no three collinear impose
five independent conditions on the six-dimensional space of degree
at most two polynomials, as the product of two lines through the
other four points isolates each one. The equal constant terms fix
the proportionality. Comparing coefficients gives \(c=e=0\), \(d\)
real and \(N(a_i)\) constant.

The complex-linear part \(r_i\bar b_i\) of \(H_iM_i\) is affine in
\(a_i\). Conjugating, using \(\bar a_i=N(a_i)/a_i\), and multiplying
by \(a_i\) gives \(b_i=P(a_i)\) for a polynomial over \(K\) of degree
at most two. The anti-linear part of \(M_i^\top H_i M_i\) is
\(\bar m^2 r_i+b_i^2/a_i\). Its affine dependence implies \(P(a_i)^2\)
agrees with a polynomial of degree at most two at all five points.
Equality holds as polynomials by the degree-four bound. Thus \(P\) is
at most linear, again contradicting affine independence.

#### If some H is nonzero

Fix this choice of \(h\). First \(H\) must be anisotropic. If it has
rank one, change coordinates so the quadratic part of (4) is a
multiple of \(x^2\). Either the equation is a union of at most two
lines, or \(y\) is a polynomial of degree at most two in \(x\).
In the latter case \(q\) is polynomial of degree at most four in
\(x\), contradicting its norm. If \(H\) is nonsingular and isotropic,
a translation and a linear change put the equation in the form
\(xy=c\). The case \(c=0\) is a union of lines. Otherwise the two
coordinates of \(q\) are Laurent polynomials of degrees \(-2\)
through 2 in \(x\in k^\times\). The norm identity holds identically
after clearing denominators by the degree-eight bound. Any nonzero
highest positive or lowest negative exponent contradicts anisotropy
of the norm of its coefficient. The constant case is impossible.

Center (4) by setting
\[
 J_0=H^{-1}G,\quad D'=D+J_0,\quad M'_i=M_i-J_0,\quad
 W'=D'(q)A .
\]
The quantity \((W')^\top H W'\) is constant for fixed \(A\) and
nonzero by anisotropy and the distinct points. Any nonsingular
anisotropic binary form over \(k\) is a scalar multiple of \(N\)
in suitable linear coordinates. Indeed diagonalize it, then the
ratio of the two diagonal coefficients is a square since \(-1\)
is a nonsquare and the form is anisotropic.

For fixed \(A\), write \(z\) for the coordinate of \(W'\) in this
copy of \(K\). Then \(N(z)=c_A\ne0\) and \(\bar z=c_A/z\). The
polynomial recovery of \(q\) from (3) gives a Laurent polynomial
\(f(z)\) with exponents between \(-2\) and 2. If \(f_j\) are its
coefficients, then
\[
 f(z)\sum_{j=-2}^{2}\bar f_j(c_A/z)^j=1
\]
holds identically by the same degree-eight bound. Units in the Laurent
polynomial ring are monomials, as follows by comparing extreme
exponents. Thus \(q=f(z)\) is a nonzero multiple of one of
\(z,z^{-1},z^2,z^{-2}\).

If some \(H_i-H_j\) is not a multiple of \(H\), its quadratic part
on this conic contributes a nonzero coefficient of \(z^2\) or
\(z^{-2}\) in (3). Indeed in norm coordinates only multiples of
\(z\bar z\) give neither harmonic. Thus \(f\) has exponent \(2\)
or \(-2\) for every \(A\ne0\). Comparison of the linear harmonics
in every equation (3) gives
\[
 (H_iM'_i-H_jM'_j)A=0
\]
for every \(i,j,A\), because \(\bar q=q^{-1}\) also has only a second
harmonic. All coefficient comparisons here are Laurent identities
by the number of sampled points. Now \(M'_i=S_i V_0\) for a common
matrix \(V_0\), making \(b_i\) affine in \(a_i\). This is impossible.

It remains to treat the case where all \(H_i-H_j\) are multiples of
\(H\). We must have \(\tau=0\). For \(\tau\ne0\), the matrices
\(\tau I-T_{a_i}\) span all symmetric matrices, and their nonzero
scalar multiples \(H_i\) cannot lie on a line. Consequently
\(H_i=T_{r_i}\), with the \(r_i\)'s collinear, and \(H\) itself is
anti-linear.

Use norm coordinates only for the conic parametrization. The
matrices below use the original Gaussian basis. For each \(A\ne0\),
the combined quadratic term \((W')^\top(H_i-H_j)W'\) in (3)
is constant on the centered conic. The monomial formula for \(q\) thus
has exponent \(1\) or \(-1\). Its inverse expresses \(W'\) as a
linear function of the real and imaginary parts of \(q\), with zero
constant term. Applying this to two basis vectors \(A\) gives fixed
real matrices \(U,V\) with
\[
 D'(q)=U\operatorname{Re}q+V\operatorname{Im}q .
\]
For every \(A\ne0\), \(UA,VA\) are independent by noncollinearity
of the moving points. Hence every nonzero combination of \(U,V\) is
invertible. Constancy of \((W')^\top H W'\) on the norm circle gives
\[
 U^\top H U=V^\top H V,\qquad U^\top H V\ \text{skew-symmetric}.
\]
These follow by comparing the second harmonics for each \(A\).
Let \(R=VU^{-1}\). Then \(HR\) is skew-symmetric and
\(R^\top H R=H\), hence \(R^2=-I\). A real skew-symmetric matrix
is multiplication by a purely imaginary scalar, and \(H^{-1}\) is
anti-linear. Thus \(R\) is anti-linear.

For each difference of indices put \(Z=H_iM'_i-H_jM'_j\) and
\(a=a_i-a_j\). Comparing the linear harmonics of (3) yields
\[
 2\operatorname{Sym}(Z^\top(sU+tV))=-T_{a(s-it)}
 \quad\text{for every }s,t\in k,                       \tag{5}
\]
where \(\operatorname{Sym}(X)=(X+X^\top)/2\). This identity also
holds for all linear combinations of the corresponding pairs
\((Z,a)\). The \(Z\)'s span at least two dimensions, since (5)
recovers \(a\) and the \(a\)'s span two dimensions.

The anti-linear parts of the \(Z\)'s span at most one dimension.
Indeed \(M'_i\) have a common complex-linear part \(m'\), so
the anti-linear coefficient in \(Z\) is \((r_i-r_j)\bar m'\).
Take a combination with \(Z\ne0\) purely complex-linear. It is
invertible and its \(a\) is nonzero, since otherwise \(Z^\top U\)
and \(Z^\top V\) would both be skew, contradicting independence.

By (5), both \(Z^\top U\) and \(Z^\top V\) have zero trace. The
complex-linear parts of \(U,V\) therefore lie in the one-dimensional
subspace orthogonal to \(Z\) in the complex-linear plane under the
matrix trace pairing \(\operatorname{tr}(Z^\top X)\). This pairing
is nondegenerate on that plane since it is twice the usual dot product.
Choose \(s,t\) not both zero such that \(U'=sU+tV\) is purely
anti-linear. Then \(V'=-tU+sV=R U'\) is purely complex-linear.
The symmetric part of a complex-linear matrix is scalar, so
\(\operatorname{Sym}(Z^\top V')\) is scalar and traceless and
therefore zero. Equation (5) requires it to be nonzero. This
contradiction completes the dimension-two case.

## Scope of the conclusion

The derivation excludes an eight-gate implementation in the placements
treated here. The dimension-two argument uses exact polynomial
identities on a finite set and a common translation for the conic. The
argument with five quadratic gates assumes a phase-independent output
map from those gates. Post gates can invalidate that assumption.
The result does not price register movement, memory access or device
latency, and it gives no lower bound on a redesigned transform that
mixes several frequency pairs.
