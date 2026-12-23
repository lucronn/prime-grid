# Exact moments over all signed traces

## Protocol · 2026-12-19

Use the [complete field count](quadratic_line_radius_strip_singular_grid_blocktheta.md)
at \(n=2k+1\) and \(q=2^n\), allowing traces divisible by
three. Over \(\mathbb F_2\), predict that the series
\(\sum_{a\ne0}(1+z)^{m(a)}\) has order **zero**, and that
its difference from one has order **exactly \(n\)**. Check
every dyadic width through the next power of two above \(n\).

As a separate prediction write \(a=b^3\). Require
\(3\mid x\) exactly when \(\operatorname{Tr}(b)=0\).
If \(b=1+w^4+w\), predict the physical sign of the trace
\(x=1\bmod4\) to be
\((-1)^{1+\lfloor n/4\rfloor+\operatorname{Tr}(w^3+w)}\).
In the two trace hyperplanes, including \(b=0\) in the first
one, predict order \(k\). In either physical sign separately
require order at least \(k-1\) with coefficient
\(\lceil k/2\rceil\bmod2\) there.

Use \(n=3,5,7\) and reserve \(9,11\) for the larger checks.
Compare every nonzero parameter by the elementary affine
curve trace and every multiplicity parity by counting positive
divisor pairs. Include the uncorrected constant, omission of
the linear sign term and deletion of the traces divisible by
three as adverse controls. Reject any failed identity. Use a
single low-priority local thread and tiny fields.

## All signed traces

Let \(\operatorname{Tr}\) denote absolute trace on \(\mathbb F_q\).
Put
\[
 U=\{u\ne0:\operatorname{Tr}(1/u)=0\},\qquad
 m(a)=\#\{u\in U:\operatorname{Tr}(au)=1\}.
\]
For \(a\ne0\), the trace of \(E_a:y^2+xy=x^3+a\) is
\(x=1-q+4m(a)\). In particular \(x=1\bmod4\), with
either sign possible. At each trace, the multiplicity modulo
two is \(\tau(4q-x^2)/2\bmod2\) by the
[full class count and boundary pairing](quadratic_line_radius_strip_singular_grid_blocktheta.md).
This includes \(3\mid x\), where \(4q-x^2=23\bmod24\).
The other traces give \(4q-x^2=7\bmod24\).

Over \(\mathbb F_2\) let \(F(z)=\sum_{a\ne0}(1+z)^{m(a)}\).
The exact orders are
\[
           \operatorname{ord}_z F=0,\qquad
           \boxed{\operatorname{ord}_z(F+1)=n}.
\]
Indeed \(q-1\) is odd. Extend \(m\) by \(m(0)=0\) so the
corrected series sums over a whole binary cube. The extra
point is formal. Expand its summands as
\[
             \prod_{u\in U}(1+z\,\operatorname{Tr}(au)).
\]
Summing a polynomial of degree below \(n\) over this cube
gives zero, since every monomial omits a free bit. At degree
\(n\) a subset of \(n\) linear forms contributes one precisely
when it is a basis. The system requiring those forms all to be
one then has a unique solution. A dependent system has either
zero solutions or an even number.

Write \(S_j=\sum_{u\in U}u^j\). The polynomial
\(P(X)=\prod_{u\in U}(1+uX)=\operatorname{Tr}(X)/X\)
satisfies \(P+1+XP^2=X^{q-1}\). Thus
\[
     \sum_{j\ge1}S_jX^j=XP'/P=1+1/P=XP\bmod X^{q-1}.
\]
Through \(q-2\) the power sums are one precisely on powers
of two. Also \(S_q=S_1=1\). In particular
\(S_{2^i+2^j}=[i=j]\) for \(0\le i,j<n\), and
\[
 \sum_{u\in U}\operatorname{Tr}(au)\operatorname{Tr}(bu)
      =\operatorname{Tr}(ab).
\]
This Gram form is nonsingular by the trace pairing. For the
matrix whose rows are the linear forms, Cauchy–Binet equates
the Gram determinant to the sum of squared maximal minors.
This is exactly the parity of the number of bases, proving
the order claim.

For \(R\) a power of two, put \(Y=1+z\). Reducing modulo
\(z^R=1+Y^R\) gives one coefficient per residue \(m\bmod R\).
The set of odd residues is exactly \(\{0\}\) **if and only if**
\(R\le n\). At \(n=R-1\) the corrected series reduces to
\((1+Y)^{R-1}=\sum_{j=0}^{R-1}Y^j\), so the original series
has every nonzero residue odd and zero even. If \(4R\mid q\),
the zero class is \(x=1\bmod4R\), equivalently
\(x^2=1\bmod8R\) because \(x+1=2\bmod4\).

## The sector divisible by three

Write \(a=b^3\), a permutation since \(n\) is odd. For
\(b\ne0\) one has
\[
                    3\mid x\quad\Longleftrightarrow\quad
                    \operatorname{Tr}(b)=0 .
\]
Indeed the abscissa \(r\) of a nonidentity point of order
three satisfies \(r^4+r^3+a=0\) by the doubling formula
\(r(2P)=r^2+a/r^2\). Conversely the equation forces
\(2P=-P\). A field root is equivalent to a Frobenius-stable
pair \(\{P,-P\}\), hence to an eigenline on the 3-torsion.
The characteristic polynomial \(T^2-xT-1\bmod3\) has a
root exactly at \(3\mid x\). Writing \(r=v^3+1\) in the
field gives \(b=v^4+v\). This linear map has kernel
\(\{0,1\}\) and image the trace-zero hyperplane, as required.

Define \(F_\epsilon(z)=\sum_{\operatorname{Tr}(b)=\epsilon}
(1+z)^{m(b^3)}\), **including zero** for \(\epsilon=0\).
Then
\[
              \operatorname{ord}_z F_0
             =\operatorname{ord}_z F_1=k .
\]
Use \(B_i=b^{2^i}\), with indices cyclic modulo \(n\).
The factors now involve the quadratic forms
\[
       \operatorname{Tr}(ub^3)=\sum_i u^{2^i}B_i B_{i+1}.
\]
Both affine cubes have dimension \(2k\). Every term at
degree \(j<k\) in \(z\) has binary degree at most \(2j\)
and vanishes on summation. At degree \(k\), repeated vertices
reduce the binary degree via \(B_i^2=B_{i+1}\). The remaining
terms are matchings of \(k\) edges of the odd cycle.

For any set \(I\) of at most \(k\) distinct edge indices, the
coefficient from assigning distinct \(u_i\) to the edges is
\[
      \sum_{\text{distinct }u_i\in U}\prod_{i\in I}u_i^{2^i}=1.
\]
Expand the distinctness requirement by inclusion-exclusion on
pair equalities. Every connected block of at least two
indices gives \(S_{\sum 2^i}=0\), since the exponent is a
non-power of two below \(q-1\). Singleton blocks give one.
There is one matching per omitted vertex \(j\). Each product
\(\prod_{i\ne j}B_i\) equals \(b^{-2^j}\) for \(b\ne0\)
and vanishes at zero. Its sum on the zero hyperplane is
\(S_{2^j}=1\), and its sum over the field is zero. It
therefore contributes one on either hyperplane. The \(n\)
choices give odd total.

The actual divisible series is \(F_0+1\). For \(R\le k\)
the only odd entry across the two rows is zero in that row.
For \(k<R\le n\) the rows still differ at exactly the zero
class, and each corrected row is nonzero.

## Resolving the two unit signs

If \(\operatorname{Tr}(b)=1\), choose either of the two
solutions \(w\) to \(b=1+w^4+w\). The signed trace satisfies
\[
      \boxed{x=(-1)^{1+\lfloor n/4\rfloor+
                        \operatorname{Tr}(w^3+w)}\bmod3}.
\]
To derive this, choose \(v_0\) with \(v_0^4+v_0=1\) in an
algebraic closure. Put \(v=v_0+w\) and
\(\alpha=v^q+v=v_0^q+v_0\). We have
\(\alpha^4=\alpha\) and \(v_0^{q^2}=v_0+1\) since the
fourth-power map toggles \(v_0\) and \(v_0+1\) and \(n\)
is odd. Thus \(\alpha^2+\alpha=1\). Set \(t=\alpha^2 v\),
\(r=v^3+1=t^3+1\), \(s=r^q=(t+1)^3+1\). In particular
\(r+s=t^2+t+1\) and \(s=t(r+s)\).

Take \(\rho^2+\rho=r\). Then \(P=(r,r\rho^2)\) lies
on \(E_a\) by \(a=r^4+r^3\) and has order three. Write
\(\pi\) for Frobenius and \(Q=\pi P\). These points are
independent since the unit trace has no eigenline. Put
\[
 T=\rho^q+\rho=\sum_{i=0}^{n-1} r^{2^i}.
\]
Now \(T^2+T=r+s\), so \(T=t+c\) with
\(c\in\{\alpha,\alpha^2\}\). The slope from \(P\) to \(Q\)
is \(\rho^2+tT^2\), giving the abscissa of \(P+Q\) as
\[
        r^2+t^2T^4+tT^2+r+s=(t+c^2)^3+1 .
\]
The abscissa of \(\pi^2P\) is \((v+1)^3+1=(t+\alpha^2)^3+1\).
The four choices \((v+\delta)^3+1\) for \(\delta\in\mathbb F_4\)
are distinct, since each determines \(v+\delta\) by division
of \(b\) by that nonzero abscissa. On the 3-torsion,
\(\pi^2P=P+xQ\). Consequently \(x=1\bmod3\) precisely at
\(c=\alpha\), and \(J=T+t+\alpha\) is the bit for \(x=-1\bmod3\).

Expanding \(r=(v_0+w)^3+1\) shows
\(J=J(0)+\operatorname{Tr}(w^3)+\ell(w)\) for a binary
linear form \(\ell\). The curves at \(w^2\) and \(w\) have
equal trace by Frobenius, so \(\ell\) vanishes on the
trace-zero image of \(w^2+w\). The change \(w\mapsto w+1\)
preserves \(b\) and toggles \(\operatorname{Tr}(w^3)\).
Thus \(\ell=\operatorname{Tr}\). At \(w=0\) the curve has
\(a=1\) and trace \(-1\) over \(\mathbb F_2\). Its extension
traces satisfy \(x_0=2,\ x_1=-1,\ x_j=-x_{j-1}-2x_{j-2}\).
Modulo three the recurrence gives \(x_{j+4}=-x_j\) and
\(x_1=x_3=-1\), proving the displayed constant.

## Leading moment on either sign

For \(\sigma=\pm1\), let \(G_\sigma\) sum the original
terms with \(x=\sigma\bmod3\). Then
\[
        \operatorname{ord}_z G_\sigma\ge k-1,\qquad
        [z^{k-1}]G_\sigma=\lceil k/2\rceil\bmod2 .
\]
Choose a linear section of \(w\mapsto w^4+w\) on its image.
The indicator of either sign is quadratic on the affine
trace-one cube, giving the degree bound \(2j+2\) at \(z^j\).
For the coefficient at \(k-1\), only its quadratic part
can matter.

Let \(L\) shift cyclic coordinates, \((LW)_i=W_{i+1}\)
for \(W_i=w^{2^i}\), and set \(A=L+L^{-1}\). The polar
matrix of \(\operatorname{Tr}(w^3+w)\) in these coordinates
is \(A\). The variation of \(B\) is \((I+L^2)W=LA W\).
Define a symmetric zero-diagonal circulant \(C\) by
\(C_{ij}=1\) when the even one of the two cyclic distances
from \(i\) to \(j\) is two modulo four. Its entries
\(c_r=C_{0r}\) satisfy \(c_{r-1}+c_{r+1}=1\) for \(r\ne0\)
and zero for \(r=0\), since the two even distances differ by
two away from zero. Hence \(AC=I+\mathbf1\mathbf1^\top\),
and \((LA)^\top C(LA)=A\). Therefore the sign indicator
differs from \(\sum_{i<j} C_{ij}B_iB_j\) by an affine form.

In fact that difference is constant on the trace-one cube.
Both functions are invariant under squaring, so the linear
part of their difference vanishes on \(u^2+u\) for all
trace-zero \(u\). These span the trace-zero space since
one has trace one. Put \(h=\lceil k/2\rceil\). The chord
sum at \(b=1\) is \(nh=h\bmod2\), while the bit for the
negative sign there is \(1+\lfloor k/2\rfloor\bmod2\).
Orienting each chord by its even distance thus also gives
a formula directly in \(b\) on this cube,
\[
 x=(-1)^{1+k+\sum_{j=0}^{h-1}
                   \operatorname{Tr}(b^{1+2^{4j+2}})}\bmod3 .
\]

For a selected pair let \(e\) be its even distance. Deleting
the pair leaves paths of lengths \(e-1\) and \(n-e-1\)
in vertices. The latter has one perfect matching. On the
former, \(e/2\) possible uncovered vertices leave a unique
matching of the rest. Since \(e=2\bmod4\), their number is
odd. Each matching contributes one by the preceding power-sum
argument. Orienting each pair by its even distance gives
\(n\lceil k/2\rceil\) choices in total, proving the formula.
This derives the same leading parity as the separate
[sign-path calculation](quadratic_line_radius_strip_singular_grid_fiber.md).

## Replay and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_alltheta.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_alltheta.py)
counts the curve directly from the affine tests
\(\operatorname{Tr}(t+a/t^2)\) at \(t\ne0\), using the same
field polynomials as the earlier field study. All identities
passed on 165 nonzero parameters, 168 sign lifts, 20 trace
multiplicities and 11 tables at \(n=3,5,7\). The held heights
\(9,11\) contributed 2,558 parameters, 2,560 lifts, 68 traces
and 10 tables. Omitting the linear sign term gave 84 and
1,280 errors respectively. Omitting the formal constant
gave order zero, and keeping only unit traces gave \(k\)
at every height. These are exhaustive finite identities.
The heights were held out for this test and had appeared in
the earlier field study. The single local M4 run took .06
CPU seconds, .08 wall seconds and 17,563,648 bytes peak RSS.

At \(n=332192845\) the full identity reaches \(R=2^{28}\),
or 31 bits of the square, and the separate hyperplane
identities reach \(R=2^{27}\). The
[whole-block query](quadratic_line_radius_strip_singular_grid_wholeblock.md)
requires depth \(k-24=166096398\) and a fixed residue
modulo nine. Its evaluation cost remains open. These moments
give ordinary multiplicity parities, including square-cofactor
marks. There is no measured prime enrichment, fitted model,
target power, accelerator or cloud cost. The open test is
whether high moments at the required width admit a compact
evaluation within the 8.24–8.52 T4-day budget per query,
including the next ternary digit.
