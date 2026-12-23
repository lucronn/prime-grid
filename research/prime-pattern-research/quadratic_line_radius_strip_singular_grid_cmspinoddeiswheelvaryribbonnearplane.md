# Recovering a planar section from low coordinate bits

## Scope and threshold · 2026-12-19

Use the [narrow quadratic family](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
with \(k=166096404,\ W=2048,\ p=d-1=k-W=166094356\).
Let
\[
  L=1+2^p(t_*+j i),\qquad 0\le i<S=2^s,\quad
  0\le s\le W,\quad j\ge1,\quad
  0\le t_*+ji<2^W .
\]
Assume \(jS\le2^W\). This covers the whole box
\((t_*,j,s)=(0,1,W)\) and the contiguous row with
\(j=6,\ s=26\). Filter the actual indices, including
the required residue modulo six, at the end.
Put \(N=L^2-2\). The required coordinate equation is
\[
                  x^2+3y^2=L^2-2 .                          \tag{1}
\]

For each supplied low pair \(x_0,y_0\bmod 2^r\),
all its signed lifts lie in one *computable affine
plane* under the following bit condition:
\[
       \boxed{\quad 3r\ge 2k+s+10,\qquad r\le p .\quad}       \tag{2}
\]
The whole box permits \(r=110731622\), and the
contiguous row permits \(r=110730948\). The stronger
[line bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearline.md)
uses more precision to restrict the set to one line.
Here a plane suffices for at most two square-root
branches at each index. An alternative below uses
\(O(\sqrt S\,\operatorname{poly}(k))\) deterministic
bit work per supplied pair, with a large polynomial
from the degree of the auxiliary polynomial. Neither
algorithm assumes an initial point on the section.

There is one free low coordinate. For \(r\ge3\),
\(x_0=2\bmod4\) and \(y_0\) odd are necessary by
(1) modulo eight. Since \(r\le p\), necessarily
\[
                 3y_0^2=-1-x_0^2\bmod 2^{r+1}.
\]
An even \(x_0\) known modulo \(2^r\) fixes this
right side. The unit on division by three is one
modulo eight. Its four roots modulo \(2^{r+1}\)
reduce to two opposite roots modulo \(2^r\).
Indeed for odd roots of the same square, one of
their sum and difference has valuation one and
the other is divisible by \(2^r\). Existence follows
by the usual bit lift of a square congruent to one
modulo eight, changing a root by \(2^{a-1}\) to
toggle the bit at \(2^a\) for \(a\ge3\).
Use one root with both signs of the full coordinate
\(y\), and require \(x>0\) for positive counts.
Each positive solution is then counted once.

The [zero-carry correspondence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribboncarry.md)
also preserves the exact content on the labels
\(L=3\bmod6\). In its notation the integral imaginary
coefficients \(B_0=y,\ V_0=x\) are divisible by
\(\gcd(a,b)\). Conversely, for \(g=\gcd(x,y)\),
\(g\) is coprime to six and
\(mm'=3(L^2-x^2)=6\bmod g\). Thus \(mm'\) is a
unit modulo \(g\). From
\(z=(3Ly+x\xi)w_0v_0/(mm')\) one obtains
\(g\mid a,b\). It follows that both primitive and
ordinary markers transfer, including on composites.

## A reduced lattice determines the plane

Set
\[
 R=2^r,\qquad M=R/2,\qquad B=2^{k-r},\qquad
 C=2^{p-r},\qquad A=Cj .
\]
Use representatives \(0\le x_0,y_0<R\) and write
\(x=x_0+Ru,\ y=y_0+Rv\). Since \(|x|,|y|<2^k\),
\(-B\le u,v<B\). Discard low pairs for which
\(E=(1+x_0^2+3y_0^2)/(2R)\) is nonintegral.
Expanding (1) and dividing by \(2R\) gives the
necessary affine congruence
\[
            A i-x_0u-3y_0v=E-Ct_*\bmod M .                 \tag{3}
\]
Every occurrence of the solved coordinate \(v\)
has a unit coefficient in (3). Thus the homogeneous
lattice has index \(M\) and an affine representative
and basis are obtained by modular inversion.
Scale its first coordinate by \(B/S\), an integer
since \(k-r\ge W\). The scaled lattice has covolume
\(MB/S\). Every candidate now has Euclidean norm
at most \(\sqrt3 B\). Condition (2) gives
\[
                  M\ge512 S B^2 .                           \tag{4}
\]

Use rational LLL with parameter \(3/4\) in dimension
three, and let \(h_i\) be its Gram-Schmidt lengths.
Size reduction and the Lovász inequalities give
\(h_{i+1}\ge h_i/\sqrt2\). Therefore
\[
         MB/S=h_1 h_2 h_3\le 2^{3/2}h_3^3,\qquad h_3>4B .
\]
For an affine representative \(q\) and reduced
basis \(b_i\), project \(q+\sum n_i b_i\) onto
the last Gram-Schmidt direction. The only possible
\(n_3\) is the nearest integer to
\(-\langle q,b_3^*\rangle/h_3^2\), because
\(\sqrt3B<h_3/2\). An exact tie means no lift.
Fix this coefficient. If \(h_2>4B\), repeat after
adding \(n_3 b_3\) to \(q\). The remaining line
has at most two intersections, found by a quadratic
in its one integer parameter. No real line lies
on \(L^2-x^2-3y^2=2\), because the orthogonal
complement of a vector of positive norm for this
form is negative definite.

Otherwise \(h_2\le4B,\ h_1\le4\sqrt2 B\) and size
reduction gives \(\|b_1\|,\|b_2\|<6B\). Undo the
coordinate scaling. Each of these two homogeneous
vectors has first component bounded by \(6S\)
and other components bounded by \(6B\). Their
nonzero integer cross product \(n=(n_0,n_1,n_2)\)
satisfies
\[
 |n_0|\le72 B^2,\qquad |n_1|,|n_2|\le72 BS,\qquad
      n=q_0(A,-x_0,-3y_0)\bmod M                            \tag{5}
\]
for some residue \(q_0\). For the congruence, express
the third coordinate of each vector using the unit
\(-3y_0\) in (3) and take minors. There is no division
by a minor. The plane is \(n_0 i+n_1u+n_2v=D_0\)
where \(D_0\) is obtained from the unscaled affine
representative after nearest rounding.

## An exact conic with no parabolic exception

In original coordinates the plane takes the form
\[
   \alpha L+\beta x+\gamma y=D,\qquad
   (\alpha,\beta,\gamma)=(n_0,A n_1,A n_2),\quad
   D=n_0(1+2^p t_*)+A(n_1x_0+n_2y_0+R D_0).
\]
In fact \(n_2\ne0\). Otherwise (5) forces \(q_0=0\)
modulo \(M\) and all three bounded components vanish
by (4). Put \(e=\nu_2(n_2)<r-1\). Since \(y_0\)
is odd and \(x_0\) even, (5) implies
\(2^{e+1}\mid n_1\). Consequently
\[
        H=3\beta^2+\gamma^2>0,\qquad H\ne3\alpha^2 .
\]
Indeed division by \(2^{2\nu_2(\gamma)}\) makes
the left side one modulo four, while equality
would force the right side to be three modulo four.

Put \(Z=\gamma x-3\beta y\). Completing the norm
in the plane gives
\[
 \begin{split}
   Z^2=P(i)&=H(L^2-2)-3(D-\alpha L)^2,\\
   x&=(3\beta(D-\alpha L)+\gamma Z)/H,\\
   y&=(\gamma(D-\alpha L)-\beta Z)/H .                       \tag{6}
 \end{split}
\]
Thus \(P\) is a genuine integral quadratic. A repeated
root can occur only when \(H-3\alpha^2<0\), since
the discriminant in \(L\) is
\(36\alpha^2D^2+4(H-3\alpha^2)(3D^2+2H)\).
In that case at most the vertex is possible.
Otherwise each of the \(S\) indices costs one
nonnegative square test, followed by at most two
rational reconstructions. Require exact integral
coordinates, both original residues, signs, the
actual index law, (1), and any requested content
condition. This simple alternative uses \(O(S)\)
operations on integers of bit length polynomial in
\(k\). It also handles an empty section.

## Constructive blocks of the index interval

The following bound concerns deterministic bit work,
including starts with no known solution. It gives a
smaller exponent in the row width at the cost of a
much larger polynomial. Assume \(P\) has simple roots.
Choose a power of two \(F\ge1\) such that
\[
    F^2\ge1+\sum_{j=0}^2 |[i^j]P|\,(3S)^j ,
\]
using the least such power. Then \(|P(i)|\le F^2\)
throughout the complex disk \(|i|\le3S\).
All coefficients from the dimension-three reduction
have polynomial bit length in \(k\), as does \(F\).

Bisect \([0,S)\) into dyadic panels \([a,a+w)\).
Stop a panel when both complex roots of \(P\) are
at distance greater than \(2w\) from \(a\), or
when \(w=1\). Compare squared distances by exact
quadratic arithmetic. At each depth each root can
keep at most five panels active, by projection onto
the real line. Thus \(O(1+s)\) terminal panels
suffice. Test singletons directly. A larger accepted
panel has constant sign of \(P\), and when positive
each choice of \(Z=\pm\sqrt{P(i)}\) extends analytically
over the closed disk \(|i-a|\le2w\). It is bounded
there by \(F\). Discard a negative panel.

For degree \(d_0\ge1\) put \(m=2d_0+1\) and choose
\[
 \nu=\left\lceil\frac{\log_2((3S)^{d_0}F)}m\right\rceil+8,
 \qquad \eta=2^{-\nu}.
\]
This ceiling can be computed by integer comparisons.
Use \(2^\nu\) equal half-open subintervals per panel.
For a subinterval starting at \(i_0\), set
\(i=i_0+wz\), \(0\le z<\eta\). Use the \(m\)
monomials
\[
      i^j Z^e,\qquad e=0,1,\quad 0\le j\le d_0-e ,
                 \qquad D_{j,e}=(3S)^j F^e .
\]
After division by \(D_{j,e}\) each analytic row is
bounded by one on \(|z|\le1\), which lies within
the accepted disk. Its Taylor coefficients are
bounded by one by Cauchy's estimate. Approximate
the coefficients through degree \(m-1\) by dyadics
\(\widehat a_{\ell t}\) with absolute error at most
\(\eta^m\), where \(\ell\) indexes rows. These use
only polynomial bit work in \(k,d_0\). In particular
expand the square root as
\(\pm\sqrt{P(i_0)}(1+bz+cz^2)^{1/2}\) through the
required degree with rational \(b,c\). Each coefficient
is rational or a rational multiple of one square root.
Dyadic rounding can use integer square roots after
clearing the rational denominator.

Use the following \(m\) rational rows in dimension
\(2m\), with \(e_\ell\) the coordinate unit vector:
\[
   D_\ell\big(
    \widehat a_{\ell0},\widehat a_{\ell1}\eta,\ldots,
    \widehat a_{\ell,m-1}\eta^{m-1},\ \eta^m e_\ell
          \big).                                            \tag{7}
\]
The final columns both ensure independence and charge
the Taylor tail for every integer combination. In any
maximal minor the powers of \(\eta\) sum to at least
\(m(m-1)/2=d_0m\). Each unscaled entry is bounded
by two. Hadamard and Cauchy-Binet, with
\(\binom{2m}m<4^m\), give a covolume upper bound
\[
        (4\sqrt m)^m (3S)^{d_0^2} F^{d_0}\eta^{d_0m}.
\]
Clear a common denominator and apply
[LLL](https://doi.org/10.1007/BF01457454) at \(3/4\),
retaining the integer row transformation. After
undoing the denominator its first vector \(v\) satisfies
\[
   \|v\|_2\le
     2^{d_0/2}4\sqrt m (3S)^{d_0^2/m}F^{d_0/m}\eta^{d_0}.
\]
For the corresponding integer polynomial
\(G(i,Z)=\sum c_{j,e}i^jZ^e\), the first \(m\)
coordinates bound the rounded polynomial by
\(\sqrt m\|v\|_2\) on the subinterval. Both the
rounding error and the tail of each normalized
row are at most \(2\eta^m\), since \(\eta\le1/2\).
The last \(m\) coordinates give
\(\eta^m\sum|c_{j,e}|D_{j,e}\le\sqrt m\|v\|_2\).
Together these bounds give
\[
          |G(i,Z)|\le5\sqrt m\|v\|_2
              \le20m\,2^{-7.5d_0}<1 .
\]
Every integral point on this branch must therefore
lie on \(G=0\). Write \(G=G_0(i)+Z G_1(i)\).
The eliminant \(G_0^2-PG_1^2\) is nonzero of degree
at most \(2d_0\), since \(P\) has simple roots and
the row transformation is nonzero. Isolate integral
roots by exact polynomial root isolation, retaining
only indices in the half-open subinterval and checking
the branch and every condition in (6). The construction
is deterministic and has polynomial bit cost per
subinterval in \(k,d_0\), including the rounding,
lattice reduction and terminal checks.

Taking \(d_0=\max(1,\log_2 F)\) gives
\(2^\nu\le2^{11}\sqrt S\) per branch per accepted
panel. A direct scan of the \(S\) indices is usually
preferable at the stated physical sizes. The interval
bound demonstrates a sublinear dependence on \(S\)
before the polynomial cost. The low coordinate still
has exponentially many possible values.

## A cheaper aggregate bound across all low pairs

If the entire low-coordinate space is required, there
is a second deterministic option. Enumerate every
affine lattice point of (3) in the scaled ball of
radius \(\sqrt3 B\), and filter the box and (1).
The total bit cost across all cells is
\[
       \boxed{\quad O\big((2^r+S B^2)\operatorname{poly}(k)\big) .\quad}    \tag{8}
\]
This counts rejected coordinates and empty cells.
It uses \(M\ge4B\), which (4) more than supplies.
In particular it avoids multiplying the number
of cells by the worst-case conic cost.

First bound the work of enumeration. In dimension
three, backwards enumeration of the reduced coefficients
visits at most a constant times
\(\prod_i(1+B/h_i)\) nodes, by projecting onto
each Gram-Schmidt direction after fixing the later
coefficients. This includes empty branches. Size
reduction and \(h_{i+1}\ge h_i/\sqrt2\) give
\(\|b_i\|\le2h_i\). All homogeneous combinations
with \(|n_i|\le B/(6h_i)\) have norm at most \(B\).
Their distinct count
\(\prod_i(1+2\lfloor B/(6h_i)\rfloor)\) is at
least a fixed positive constant times the node
bound. Thus it suffices to count, over all cells,
the homogeneous vectors
\[
       |a|\le S,\quad |u|,|v|\le B,\qquad
                   A a=x_0u+3y_0v\bmod M .                 \tag{9}
\]
The zero vector costs \(O(2^r)\) across all cells.

Fix \(a\), so \(|Aa|\le B\). For a nonzero vector
let \(D_2=2^\lambda\) be the largest power of two
dividing all of \(Aa,u,v\). Write
\[
   (t,U,V)=(Aa,u,v)/D_2,\qquad K=M/D_2,\qquad
   H_0=B/D_2,\qquad P_0=t^2+U^2+3V^2 .
\]
Here \(K\ge4,\ H_0\ge1,\ 1\le P_0\le5H_0^2\).
At least one of \(U,V\) must be odd for a solution
since otherwise \(t\) is odd and (9) is impossible.
Count pairs of residues \(x,y\bmod K\) with
\[
    Ux+3Vy=t,\qquad x^2+3y^2=-1\bmod K ,
         \qquad x\ {\rm even},\quad y\ {\rm odd}.
\]
There are \(O(2^{\nu_2(P_0)/2})\) such pairs.
Indeed, when \(V\) is odd eliminate \(y\) to get
\[
          (U^2+3V^2)x^2-2tUx+t^2+3V^2=0\bmod K .
\]
If \(U\) is even, completing the square with unit
leading coefficient gives a square congruent to
\(-3V^2P_0\). For odd \(U,V\), \(t\) must be odd.
After dividing by two the polynomial has odd
derivative modulo two, hence at most two roots
modulo \(K/2\) and four modulo \(K\). If \(V\)
is even, eliminate \(x\) via odd \(U\). The leading
coefficient in \(y\) is \(3(U^2+3V^2)\), and
completing the square gives \(-3U^2P_0\).
The square-root bound follows by removing pairs
of factors of two until a unit remains, with at
most four unit roots. A zero right side modulo
\(K\) has at most \(\sqrt K\) roots. Each residue
pair modulo \(K\) lifts to at most \(4D_2\) cells,
since \(x_0\) has \(2D_2\) lifts and there are at
most two \(y_0\)'s per \(x_0\).

Finally sum the root weights without replacing them
by their individual maximum. Vary an odd coordinate
among \(U,V\) and hold the other fixed. For every
\(0\le l\le\lfloor\log_2(5H_0^2)\rfloor\), at most
\(4(1+2H_0/2^l)\) choices on this line give
\(2^l\mid P_0\), by the unit square-root bound.
Consequently their weighted sum is at most
\[
         \sum_l 4\cdot2^{l/2}(1+2H_0/2^l)=O(H_0).
\]
Summing over the fixed coordinate and either odd
choice gives \(O(H_0^2)\). The cell lifts cost
\(O(D_2 H_0^2)=O(B^2/D_2)\) at this valuation.
Summing the geometric series in \(\lambda\) and
then over \(a\) proves (8).

At the precision (2) the cost in (8) is
\(O(2^r\operatorname{poly}(k))\). This improves
the precision for a full residue scan, but the
[per-label angular solver](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md)
applied to (1) still has a smaller exponent for
the stated \(S\), about \(k/2+s\) before polynomial
work. The missing step is to select or sum many
low cells together. All estimates here are on
paper, with no timing, label training, or measured
change to the discovery or proof price.
