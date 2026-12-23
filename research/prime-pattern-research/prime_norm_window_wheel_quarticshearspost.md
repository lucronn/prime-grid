# Product counts for the paired square with output scalings

## Scope

The [six-word center](prime_norm_window_wheel_quarticshears.md) uses nine
scalar multiplications on the two Gaussian inputs at each
frequency. The question is whether a different circuit
can reduce that count. The arguments below concern only
homogeneous quadratic circuits with fixed wiring. Let
\(k=\mathbb F_p\) with \(p\equiv3\bmod4\), and
\(K=k[i]\). All variable multiplication gates are over k.
Fixed k-linear maps within each degree are free. Count

- a pre-gate for multiplying a linear form by any scalar
  supplied as a function of the current phase,
- a product for multiplying two linear forms, and
- a post-gate for multiplying a quadratic form by any
  supplied scalar.

Allow dependence among successive gates of the same kind.
The intermediate linear forms live in the four input
coordinates. Conjugate the right input and output, then
write \(B=L+R,\ A=L-R\), with R the conjugated right input.
Taking twice the sum and twice the difference of the two
outputs of the center gives
\[
 F=B^2-qA^2,\qquad G=2AB.
\]
Here \(C=(1+q)/4\) is the correction coefficient. Require
the circuit to work for at least 512 distinct norm-one
values of q, as in a complete frequency row. All identities
are over k. A product of two linear forms has symmetric
matrix rank at most two. A nonzero real linear functional
on a Gaussian square has rank two. A nonzero real projection
of AB has a nonsingular two-by-two mixed block.

### Three coefficient gates are necessary

Set \(B=0\). Two pre-gates can be defeated by evaluating
at a fixed nonzero A in the kernel of the first input
linear form. The output then depends polynomially, to
degree at most two, on the second scalar alone. For a
single pre and a single post use the same argument. The
image has constant nonzero norm and takes at least 512
distinct values. Its norm polynomial is constant identically,
which is impossible since the leading vector coefficient of
a nonconstant polynomial has nonzero norm. With two post-gates,
project away the last gate. The projected output forms lie
on an affine line as the first coefficient varies. Projecting
\(qA^2\) gives a circle in its two-dimensional coefficient
space up to an invertible linear map. A line cannot contain
three of its points. These arguments also cover fewer gates.

The isolated correction \(CZ^2\) therefore needs at least
three coefficient gates even with arbitrarily many products,
by removing the fixed \(Z^2\) term when applying the argument.
Two products are independently necessary because its two
coordinates are linearly independent for a fixed nonzero C.
The five multiplications in the implementation attain both
bounds. Likewise the pair needs at least four products from
independence of the four output forms. To improve on nine,
one can investigate four products with at most four coefficient
gates, or five products with exactly three coefficient gates.

### Five products and three post-gates

With no pre-gates, the span of the five fixed products has
to contain the output quadratics across all q. Their span
contains both coordinates of each of \(A^2,B^2,AB\), six
independent forms. This is impossible.

### Five products, one pre and two post

The pre-gate must take a form in A alone. Otherwise choose B
linearly in A to kill the gate, subtract the resulting fixed
form \(B^2\) and apply the two-post argument. Use a fixed
complex change of scale on A to write \(A=x+iy\) and the
pre-gate as \(z=a y\). Rescale the outputs by fixed factors
so that \(F=h B^2+q A^2\), \(G=2AB\), with fixed nonzero h
and q varying on a circle of fixed nonzero norm.

At \(y=z=0\) the five product restrictions are fixed and must
span the two components of \(B^2\), the two of \(Bx\), and
\(x^2\). Thus they form a basis. Every output combination of
the products has its coefficients uniquely determined by
restriction. In formal variables \(B,x,y,z\), there are
therefore fixed quadratic forms U (Gaussian), H (scalar) and
two forms for G such that on \(z=ay\)
\[
 F=U+qH,\qquad H|_{y=z=0}=x^2.
\]
These five scalar forms span the five products since the
restrictions are a basis. The scalar a distinguishes the
phases. If two phases had the same a, subtracting their
equations would force the scalar H to equal \(A^2\).
Consequently G lifts to \(2AB\) identically by interpolation.

The mixed B terms in U and H vanish. For each B coordinate
the y coefficient after substitution has the form
\(r+sa+q(t+va)=0\), with r,s in K and t,v in k. If the
denominator is nonzero on more than one point, all but at
most one q lie on an affine k-line in K, which is impossible.
The x coefficient already vanishes on the restriction.
In particular all mixed B terms in the span are independent
of z. A product with a nonzero \(B^2\) component has a
nonsingular B block. Its rank is at most two, so the Schur
complement vanishes, forcing the product to be independent
of z. A product without a \(B^2\) component but with any
nonzero G component has rank four on B and A, which is
impossible.

The only possible z-dependent products are therefore
multiples of H. At least one must depend on z. Otherwise
the coefficient of xy after subtracting the outputs for
two phases would require the real scalar \([xy]H=2i\).
Hence H is a product and we can write
\(F=U'+(q+k_0)H\) with \(U'\) independent of z and
\(k_0\) fixed in K. Write \(u=-[y^2]U'\) and
\(h_2(a)=[y^2]H(x,y,ay)\). The \(y^2\) coefficient gives
\(u-q=(q+k_0) h_2(a)\), so \(u+k_0=(q+k_0)(h_2(a)+1)\).
A nonzero left side again puts the q values on a line.
Thus \(h_2=-1\) identically by interpolation, allowing for
the possible exception \(q=-k_0\). Therefore
\(H=x^2-y^2+x(Ty+Vz)\) with \(V\ne0\). Its symmetric
matrix has determinant \(V^2/4\ne0\), contradicting the
required rank at most two.

### Five products, two pre and one post

The joint null space of the two pre-gate input forms must
force \(A=0\). Otherwise the outputs there would lie on a
line under the single remaining post-gate, in conflict with
the circle of distinct F values. The null space has dimension
at least two, so it is exactly \(A=0\). Both forms use A
alone, including the possibility that the second uses the
first gate. The post-gate must contribute by the three-gate
bound. Its output direction must lie in the
F plane. If it had a G component, two independent projections
retaining both F coordinates while annihilating that direction
would exist. On a fixed nonzero A killing the first pre-gate
with \(B=0\), both would be polynomial of degree at most two
in the second scalar, again contradicting constant norm.

Normalize the A and F coordinates by fixed complex scalings,
and rescale G correspondingly. Write \(F=h B^2+q A^2\) and
\(G=2AB\), where \(N(q)=\kappa\ne0\) is constant. We may take
\[
 A=x+iy,\quad u=ax,\quad v=b(y+\lambda x+\gamma u),
 \qquad F=P+i(U+e H).
\]
Here \(\lambda,\gamma\) are fixed, a,b,e are supplied
scalars, and \(P,U,H,G_1,G_2\) are fixed combinations of
the five formal products in the variables \(B,x,y,u,v\).
Use c,d for the real and imaginary parts of q.

**Interpolation.** On setting \(x=u=0,\ v=by\), comparison
of \(y^2\) gives \(-c=f(b),\ -d=s(b)+e\,t(b)\), with degree
at most two for f,s,t. The first polynomial is nonconstant
and there are at least 256 distinct b. A rational expression
\(d=N_1(b)/D_1(b)\) of numerator and denominator degrees at
most four, outside at most four exceptions, is impossible.
Clearing denominators in \(c^2+d^2=\kappa\) gives a polynomial
identity by degree. A rational square that is polynomial has
a polynomial square root if it has a rational one. Thus d would
be polynomial and the norm identity would force c constant.
In particular t is nonzero, e varies, and no ratio of affine
functions of b can represent e on all but at most one b.

The xy coefficient in P gives \(d=d_0(b)+a\,d_1(b)\)
with degrees at most two. For fixed a the norm equation
allows at most four b, hence there are at least 128 distinct a.
No nontrivial relation linear in \(1,a,b,ab\) can hold,
since solving it for a would yield the forbidden rational d.
Consequently a formal quadratic in \(x,y,u,v\) vanishing on
all the substitutions is zero. First set x to zero to eliminate
the \(y^2,yv,v^2\) terms. Next the xy coefficient eliminates
\(xy,uy,xv,uv\) by the independence just shown. Finally
the \(x^2\) coefficient eliminates \(x^2,xu,u^2\). A vanishing
linear form also vanishes identically.

**The product carrying v.** It follows that the two G forms
are exactly the formal coordinates of \(2AB\) and P has no
mixed B terms. The \(B^2\) terms of P and U are the two
independent projections of \(h B^2\), and H has none, since
e varies. Mixed By terms at \(x=u=0\) in \(U+eH\) show
that neither U nor H has formal By or Bv terms, by the
exclusion of affine ratios for e. These five forms are
independent. The B block separates P and U, and t nonzero
separates H from the G forms. They therefore span all
five products.

Every product with nonzero B block has rank two on that
block and no Bv term. Its Schur complement forces independence
of v. Yet P must involve v since c varies on \(x=u=0\).
A product with zero B block is proportional to
\(J=H+G_\beta\), with \(G_\beta=2\Re(\beta AB)\), because
a pure nonzero \(G_\beta\) has rank four. Thus H must involve
v, and every such normalized J has the same nonzero v derivative.
If J has a nonzero mixed B term it factors as
\[
 (L(B)+M(x,y,u,v))\,N(x,y,u).
\]
The absence of a Bv term excludes v from N. The derivative
\(M_v N\) fixes N up to scale. Two such products then differ
by a form whose mixed block has rank at most one. The same
bound holds if one has zero mixed block. But their difference
is \(G_{\beta-\beta'}\), so \(\beta=\beta'\).
There is exactly one such product direction J, and the other
four products are independent of v.

If J has a mixed term, its \(N_y\ne0\), since otherwise P
on \(x=u=0\) could have no variation in b. Put \(x=1\)
and choose \(y=\ell(a)\) affine to make N zero. With \(B=0\)
this also kills H, and \(q(1+i\ell(a))^2\) is polynomial
of degree at most two in a from the four other products.
A constant \(\ell\) is impossible by the norm argument.
On this same slice with B variable, the mixed coefficients
from U are affine in a, whereas \(H=-G_\beta\).
If \(\beta\ne0\), the two mixed coefficients of
\(G_\beta\) are independent linear combinations of
\(1,\ell(a)\). Thus e and \(e\ell(a)\) would both be
affine in a, forcing e constant. This proves \(\beta=0\).
Now the mixed terms in H are proportional to N, contradicting
\(H_{By}=0\) and \(N_y\ne0\). Hence J has no mixed terms.
Because \(H_{By}=0\), this again implies \(\beta=0\).

**Fixed four-product obstruction.** Now H uses only
\(x,y,u,v\). All mixed B terms in U vanish by interpolation.
Every other product has a nonsingular B block and no Bu or
Bv terms, so is independent of both u and v. Removing H
from the output combinations leaves the four fixed forms
\[
 F_0=h B^2+Q_0(A),\qquad G=2AB,\qquad
 qA^2-Q_0(A)=k(q)H
\]
with \(k(q)\in K\). Decompose a Gaussian quadratic as
\(Q_0(A)=c_0 A^2+r\overline{A^2}+sN(A)\). The last
identity has real image dimension at most one. If s were
nonzero, this image would lie on the same line for every q,
impossible by subtracting two identities. For \(s=0\)
the determinant condition is \(N(q-c_0)=N(r)\).
Since at least three q are noncollinear, \(c_0=0\) and
\(N(r)=\kappa\).

Each of the remaining four independent products is a projection
\(\Re(\alpha F_0+\beta G)\), with \(\alpha\ne0\). Its rank
bound forces
\[
 \beta^2=h\bar r\,N(\alpha).
\]
Indeed the coefficient matrix over K of the quadratic inside
the real part has diagonal entries \(\alpha h,\bar\alpha\bar r\)
and off diagonal \(\beta\), after conjugating the term in
\(\overline{A^2}\) under the real part. Its real polar rank is
twice its K rank by nondegeneracy of the real-part pairing.
On setting \(A=0\), the binary form \(\Re(\alpha h B^2)\)
must split, so \(N(\alpha h)\) is a square in k. The ratio of
any two \(N(\alpha)\) is therefore a square in k. The displayed
equation makes every ratio of two resulting \(\beta\)'s lie
in k. The four products cannot then span the two independent
G projections. This rules out this last distribution with at
least one post-gate and exactly five products.

The [separate analysis](prime_norm_window_wheel_quarticshearspre.md) treats the
all-pre case and the four-product case. These restrictions
apply to individual pairs. Sharing data-dependent products
across frequencies or changing the input basis across stages
requires separate analysis.
