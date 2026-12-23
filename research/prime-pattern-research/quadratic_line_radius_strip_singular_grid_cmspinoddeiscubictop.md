# The highest four coefficients in the cubic row

## Question · 2026-12-19

In the [cubic lift](quadratic_line_radius_strip_singular_grid_cmspinoddeiscubic.md)
test whether a structured short subspace supported entirely on
the four cubic products must already be present. Use the actual
two real norm equations and the low absolute-norm law. The test
below is simultaneous over allowed tangent pairs, right sides
and values of the lower entries. It is a paper calculation.

## Result

Write \(m=2^l,\ L=2^P,\ P=(K-3l)/2+500\), with \(l\) even,
\(2l\le d\), as in the [volume calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisvolume.md).
Assume \(3P-l/2+2400\le l-1860\).
The pure top block has the form
\[
       T_3=\begin{pmatrix}A&B_0&C&0\\0&A&B_0&C\end{pmatrix}.
\]
Under the checked size bounds on \(u,v\) below, the fraction
of admissible low residues \(r\bmod m\) for which **any**
such block admits
\[
             0\ne c\in\ker(T_3)\cap R^4,\qquad
             \|c\|_\infty\le 2^{100} L^3
\]
is at most
\[
                       2^{15200+12P-4l}.                     \tag{1}
\]
There is no need to count a separate choice of \(u,v\).
At \(l=49858882,\ P=8457500\) the exponent is
\(-97930328\). For every \(l\ge4P\) it is at most
\(15200-4P\). If the bound is larger than one it gives
no exclusion. Failure of the prior size checks is a
separate event.

Outside (1), fixing the lower entries, the signed index and
the two relaxed index products fixes at most one integral cubic vector
of sup norm at most \(2^{99} L^3\) for each high target. This
holds by subtraction and also applies to the fixed-slot
model. A pure top vector already has zero linear projection.
The conclusion rules out this source of multiplicity in the
relaxation. It does not certify the linear coordinates.

## Exact two-root representation

Let \(\pi=\sqrt2,\ \epsilon=1+\pi,\ R=\mathbb Z[\pi]\),
\(F=\mathbb Q(\pi),\ E=F(\omega),\ \delta=1+2\omega\),
where \(\omega^2+\omega+1=0\). Bar conjugates only
\(\omega\). Use \(Q(a)=a\bar a,\ B(a,b)=a\bar b+\bar a b\)
and \([a,b]=(a\bar b-\bar a b)/\delta\). Norms on
coefficients use \(1,\epsilon\) and the corresponding
two pairs in \(1,\omega\). Write \(N\) for the real
quadratic norm and \(H=N\circ Q\). Set
\[
 \Lambda_r=\{a:B(r,a)=0\bmod m\},\qquad
 u,v\in\Lambda_r,\quad\|u\|,\|v\|\le 2^{307}\sqrt m,\quad
 b=[u,v]/m\ne0.
\]
Then \(\|b\|\le2^{617}\) and \(b\Lambda_r\subset uR+vR\)
by the [alternating determinant argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn.md).
Put \(A=Q(u),\ B_0=B(u,v),\ C=Q(v)\).

Use \(x=-v,\ y=u\) only within this calculation. Then
\([x,y]=mb\) and \(A x^2+B_0xy+Cy^2=0\). Every
solution in \(F^4\) has the unique form
\[
 c_i=\frac{\lambda x^{3-i}y^i-
             \bar\lambda\,\bar x^{3-i}\bar y^i}{\delta mb},
       \qquad i=0,1,2,3,\qquad\lambda\in E .                 \tag{2}
\]
Indeed each of the two geometric sequences solves the
recurrence, and
\[
        c_i\bar y-c_{i+1}\bar x=\lambda x^{2-i}y^i,
                        \qquad i=0,1,2.                       \tag{3}
\]
Thus the displayed map is injective over \(F\), and
the two-dimensional kernel is exhausted. For an integral
solution (3) gives \(\lambda(x,y)^2\subset\mathcal O_E\)
in ideal notation. The ideal \((x,y)\) contains \(b\)
since it contains \(bm\) and \(b\delta r\), and
\(\delta r\) is a unit at the unique prime above two.
Therefore \(\alpha=b^2\lambda\) is integral.

At either embedding each of \(|x|,|y|\) is at most
\(2^{310}\sqrt m\). Their maximum is at least
\(2^{-315}\sqrt m\), since
\(|x\bar y-\bar x y|=\sqrt3 m|\sigma b|\) and
\(|\sigma b|\ge2^{-619}\). Use the larger of \(x^2,y^2\)
in (3) and \(|\sigma c_i|\le2^{102}L^3\) to get
\[
      |\sigma\lambda|\le2^{1043}L^3/\sqrt m,\qquad
      \|\alpha\|_\infty\le U=2^{2400}L^3/\sqrt m .
\]
Here \(|\sigma b|\le2^{619}\) and inversion of the two
complex embeddings costs at most four in coefficient
norm. If \(U<1\), the result follows already.

## Counting low residues

Both \(x\) and \(y\) are \(\delta r\) times real
elements modulo \(m\), by the relative trace kernel.
At least one has \(\pi\)-valuation at most
\(v_\pi(b)\le1236\) since \(b\delta r\in xR+yR\).
Use its cube in (2) after multiplying by \(b^2\).
The imaginary coefficient of \(\alpha(\delta r)^3\)
is zero modulo \(2^{l-1854}\), because removing three
copies of the real factor loses at most \(3\cdot1236\)
units of \(\pi\)-valuation. This imaginary coefficient
is \((z-\bar z)/\delta\) on an element \(z\).

For fixed \(\alpha\ne0\) let \(j\) be the minimum
ordinary valuation of its four coefficients. Divide
out its full power of \(\pi\), of exponent \(2j\) or
\(2j+1\), to obtain a unit \(\alpha'\). Then
\[
             (r/\bar r)^3=-\bar\alpha'/\alpha'
                       \pmod {2^t},\qquad t=l-1855-j .
\]
The minus sign comes from \(\bar\delta=-\delta\).
The size assumption gives \(t\ge5\). There are at most
three unit roots, since the residue field is
\(\mathbb F_4\) and the derivative is a unit there.
For a fixed root, any two possible \(r\)'s differ by
a real unit multiplier modulo \(2^t\), because
\(\delta\) is a unit and the conjugation-fixed subring
is exactly \(R/2^t R\).

The [coupled admissible law](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
has \(H(r)=-1\bmod 2^t\). Relative to one such \(r\)
the real multiplier \(z\) obeys \(N(z)^2=1\bmod 2^t\).
There are at most four choices of \(N(z)\), and at
each second coefficient in \(z=a+\pi d_0\) at most
four choices of \(a\) per norm by the odd square
equation. Thus at most \(3\cdot16\cdot2^t\) residues
work at this precision. Allow all \(2^{4(l-t)}\) lifts
and divide by \(3m^3/4\) admissible low residues. The
fraction for this \(\alpha\) is at most
\(2^{6+l-3t}\).

There are at most \(81 U^4 2^{-4j}\) vectors at each
valuation with \(2^j\le U\). Summing the geometric
series in \(2^{-j}\) bounds the full fraction by
\[
        2\cdot81\cdot 2^{6+3\cdot1855}U^4/m^2
                        <2^{15200}L^{12}/m^4.
\]
The event depends only on the low residue. For actual
tuple mass add the [low-residue error](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
once, and multiply by the intended number of draws
and expected oriented tuple count per draw. For 4,096
single-height draws with \(q\le2^{24}\) that factor
is below \(2^{41}\). The low-residue error can dominate
the much smaller right side of (1).

## A restriction when the high target changes

Use the sign convention
\(Q_2(z,t)+Dz+Et-Gi-R_*=0\), with
\(Q_2(z,t)=Az^2+B_0zt+Ct^2\). Fix the same affine
origin and all lower homogeneous entries, including
the linear pair \((a,d_0)\ne(0,0)\). If the two
index-product differences also stay fixed, subtracting
the two shifted rows at two targets gives
\[
               T_3\Delta c=(R_*'-R_*)(a,d_0).
\]
Write \((a,d_0)=g(a_0,d_1)\) with a primitive real
pair over \(R\). Contract the rows by \((d_1,-a_0)\).
Then
\[
          k_i=d_1\Delta c_i-a_0\Delta c_{i+1},
           \quad i=0,1,2,\qquad (A,B_0,C)\cdot k=0 .
\]
This gives an ordinary product relation of the type
in the [finite count](quadratic_line_radius_strip_singular_grid_cmspinoddeisbarrier.md).
For any fixed \(k\), all integral preimages, when
nonempty, are one translate of
\[
       t(a_0^3,a_0^2d_1,a_0d_1^2,d_1^3),\qquad t\in R.
\]
The recurrence gives this line over \(F\). Primitivity
makes its four coordinates generate the unit ideal,
so an integral difference requires integral \(t\).
The corresponding change of target difference is
\(t Q_2(a_0,d_1)/g\), with the numerator factor nonzero
by positive definiteness. If only a signed start at
the same center changes, the target shifts are rational
multiples of \(b^2\epsilon\). This cuts the allowed
differences in \(t\) down to rational rank at most one.

With changing index-product differences the contracted
equation instead has right side
\(G(d_1\Delta(iz)-a_0\Delta(it))\).
These extra terms and the distribution of the changing
target still need counting for a full-row certificate.
The present calculation provides no acquisition-time
or discovery-odds estimate. A separate paper review
checked the recurrence, denominator, three local roots,
valuation losses and union bound. The short-vector
statement requires integrality since the field kernel
itself permits arbitrary rational scaling.
