# Cyclic modular trace, an exact prime bit and the Cartier projection

## Question and scope · 2026-12-19

For \(N=7\bmod24\) write \(X=X(q)=qE(q^{24})\),
\(X_N=X(q^N)\), \(E(z)=\prod_{i\ge1}(1+z^i)\), over the
binary field. The [Laurent expression](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylaurent.md)
at \(J=2^a,\ u=8J^2,\ m=17+u,\ h=7+3u\) uses
\[
 A_N=X^7/X_N^{17},\quad B_N=X^3/X_N,\qquad
 A_N B_N^u=X^h/X_N^m.
\]
Try descending this expression to the base modular curve.
Compare the cyclic and unrestricted traces, including square
contents, with the ordinary positive-conic parity
\(O(N)=[q^N]X^7=\tau(N)/2\bmod2\). Require agreement at every
input, including all shared divisors of the scales. For the even
section \(U\), retaining negative indices as well, test whether
taking a trace before \(U^{\log_2 u}\) gives a shorter exact
object. Charge obtaining the trace or its required coefficient.

The primitive prime-power rule already occurs for
[primitive pairs](quadratic_line_radius_strip_singular_grid_deeppath.md)
and [primitive forms](quadratic_line_radius_strip_singular_grid_blocktheta.md).
Here it is the constant term of the **cyclic modular trace** of
the Laurent expression at every level, and also a fixed low
coefficient on the base \(j\)-line. On the current signed grid
the prime-power rule is exact primality. Neither the trace nor
the low coefficient has a priced small algorithm.

## The two traces directly on series

Use \(k=\overline{\mathbb F}_2\), and for each \(ab=N\) and
\(r\bmod b\) set
\[
 Y_{a,b,r}=X(\zeta_b^r q^{a/b}),
\]
where \(\zeta_b\) is a primitive \(b\)-th root. Sum over all
such triples for the unrestricted trace. For the cyclic trace
retain \((a,b,r)=1\). The cyclic list has
\(\psi(N)=N\prod_{p\mid N}(1+1/p)\) terms. These are the
triangular lattice representatives for subgroups of order
\(N\), with cyclic quotient exactly when the entries are
coprime. The distinguished term has \(a=N,b=1\).
The modular interpretation is proved below. The following
calculation already works with just the displayed series.

Put \(H_J=X^h\), \(D_J=(J^2+2)/3\) and
\(w_L=[z^{D_J-t}]E(z)^{-17}\) for \(L=1+24t,\ 0\le t\le D_J\).
These are the coefficients at negative powers \(-L\) of
\(X^{-m}\) by Frobenius. Only these powers can meet \(H_J\)
in a constant term. At a fixed \(L\) the cyclic contribution is
\[
 \sum_{ab=N} [b\mid aL]\,[q^{aL/b}]H_J
                  \sum_{\substack{r\bmod b\\(a,b,r)=1}}\zeta_b^{-rL}.
\]
Here a coefficient at a nonintegral index is zero. Expand
the coprime indicator by Möbius inversion. For \(e\mid(a,b)\),
the sum at \(e\mid r\) is \([b/e\mid L]\), because \(b/e\)
is odd. Put \(b=ed,\ a=N/(ed)\). Then \(e\mid a\) means
\(de^2\mid N\), and \(d\mid L\) already implies \(b\mid aL\).
The whole expression at \(L\) is
\[
 \sum_{e^2\mid N}\mu(e)
      \sum_{d\mid(N/e^2,L)}[q^{LN/(de)^2}]H_J .
\]
The inner sum is the full coefficient at \(N/e^2\) of
\(T_LH_J\), by the [Hecke rule](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md).
Summing with \(w_L\) and using the
[forced dual coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydual.md)
gives
\[
 \boxed{\operatorname{CT}\sum_{\rm cyclic} X^h/Y_{a,b,r}^m
           =\sum_{e^2\mid N}\mu(e)O(N/e^2)
           =2^{\omega(N)-1}\pmod2 .}                         \tag{1}
\]
Every \(N/e^2\) is seven modulo 24. For the integer identity
before halving, each prime exponent \(v\ge2\) contributes
\((v+1)-(v-1)=2\), and exponent one contributes two as well.
Unrestricted \(r\) retains just \(e=1\), giving \(O(N)\).
This includes every overlap correction automatically. For
example at \(N=7^3\), the unrestricted value is zero and the
cyclic value one. At \(N=7\cdot5^2\), the unrestricted value
is one and the cyclic value zero.

There is a simpler independent instance of (1) with
\((h,m)=(7,1)\). Now just \(L=1\) occurs and the input is
already \(X^7\). This instance needs no forced-block theorem.

On the [current grid](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
let \(K=166490646,\ d=111490646,\ D=2^d\).
If \(N=p^v\), then \(N=7\bmod8\) forces \(v\) odd.
For odd \(v\), \(v_2(p^v+1)=v_2(p+1)\) by the alternating
quotient. Hence \(N=D-1\bmod2D\) implies \(p\ge D-1\).
For \(v\ge3\) this would give \(N>2^{3(d-1)}>2^{2K}\).
Consequently (1) is exactly the prime bit on every retained
slot. This is an identity of mathematical functions. Obtaining
a certificate and its independent replay still requires the
[proof path](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).

## Why these are conjugates over the base line

Put \(Q=q^3,\ Z=1/X\). Over \(k\), the modular invariant is
\(j=j(Q)=Z^3\). Indeed \(X^3=\Delta(Q)\) by Euler and
Frobenius, and \(E_4=1\bmod2\). We show that
\[
 R_N=X/X_N,\qquad R_N^3=j(Q^N)/j(Q)
\]
has the \(\psi(N)\) cyclic conjugates \(X/Y_{a,b,r}\) over
both \(k(j)\) and \(k(X)\).

### Choice of cube roots

Lift \(R_N\) to \(\eta(z)^8/\eta(Nz)^8\) with
\(Q=\exp(2\pi i z)\). To specify the multiplier, the
weight-four form \(\eta^8\) has a character on
\({\rm SL}_2(\mathbb Z)\) taking \(S\) to one and
\(T\) to a primitive cube root by the two eta transformations.
It factors modulo three and is trivial on the two scalar
matrices there. Indeed the quotient of
\({\rm PSL}_2(\mathbb F_3)\simeq A_4\) by its normal four
group has order three and sends \(S\) to the identity and
\(T\) to a generator. Choose the character matching \(T\).

For a primitive determinant-\(N\) lattice representative use
\(M=\left(\begin{smallmatrix}a&r'\\0&b\end{smallmatrix}\right)\)
with \(r'\) lifted modulo \(b\) to a multiple of three.
Because \(N=1\bmod3\), \(M\) is scalar modulo three.
With \(D_0=\operatorname{diag}(N,1)\), write
\(D_0\gamma=\delta M\) with \(\gamma,\delta\) unimodular,
by the elementary divisor theorem. The characters at
\(\gamma,\delta\) agree by reduction modulo three. Comparing
the bottom rows gives
\[
 \frac{\eta(\gamma z)^8}{\eta(N\gamma z)^8}
       = b^4 \frac{\eta(z)^8}{\eta((az+r')/b)^8}.
\]
This also gives invariance under \(\Gamma_0(N)\) by taking
\(M=D_0\) for that subgroup. The cosets give the primitive
representatives above. After reduction at two, \(b^4=1\)
and the denominator becomes \(X(\zeta_b^{r'/3}q^{a/b})\).
Here the symbol \(r'/3\bmod b\) runs over precisely the
required residues, since three is a unit modulo \(b\).
Reduction of roots of odd order preserves their orders.

Form the product of the linear factors for the conjugates
before reduction. Each coefficient is a full-level modular
function holomorphic away from the cusp, since eta has no
zeros in the upper half-plane. It is a polynomial in the
classical \(j\). The displayed expansions have coefficients
integral at two. Eliminating the leading Laurent powers by
monic powers of \(j\) preserves this integrality. Reduction
therefore gives a monic polynomial over \(k[j]\) of degree
\(\psi(N)\) in its root variable with exactly the indicated
roots. Their leading terms are distinct, by the valuations
\(a/b-1\) for the reciprocals and then by the roots of unity.

### Degree and composita

We use the standard good-reduction and geometric connectedness
theorem for full symplectic modular level prime to the
characteristic (Deligne and Rapoport, *Les schémas de modules
de courbes elliptiques*, and Katz and Mazur, *Arithmetic
Moduli of Elliptic Curves*). Specifically, for \(n\ge3\) odd
and a fixed primitive Weil pairing, the compactified full
level curve has smooth proper reduction at two and is
geometrically connected. Equivalently the ordinary generic
geometric monodromy on the cyclic subgroups is transitive.
One can see the latter directly from the full level cover:
its connected component with fixed pairing has the
\({\rm SL}_2(\mathbb Z/n)\) action on bases, transitive on
primitive lines. Scalar signs act trivially on lines.
This use concerns the generic fiber in the \(j\) coordinate,
even though the map can ramify wildly at supersingular points.

Thus \(j(Q^n)\) has degree \(\psi(n)\) over \(k(j)\).
Indeed the Tate quotient invariants
\(j(\zeta_b^r Q^{a/b})\) on the cyclic list are distinct
by their first terms, so the invariant separates the lines.
The same degree holds over \(k(X)\). The field generated
by \(j(Q),j(Q^n)\) embeds in \(k((Q))\), where the valuation
of \(j(Q)\) is \(-1\), excluding a cube root. Hence adjoining
\(Z\) has degree three even after adjoining \(j(Q^n)\).
Taking \(n=N\), the cube of \(R_N\) already determines
\(j(Q^N)\). The upper degree from the eta product is therefore
exact and \(k(X,X_N)=k(X,j(Q^N))\). The same argument gives
\(k(j,R_N)=k(j,j(Q^N))\).

For a finite set of norms let \(n\) be their least common
multiple. The compositum over \(k(X)\) is
\(k(X,j(Q^n))\), of degree \(\psi(n)\). In the full level
cover the given lines are the corresponding subgroups of
the distinguished cyclic group of order \(n\). Their
individual stabilizers intersect in exactly the stabilizer
of that cyclic group, since the subgroups generate it and
are characteristic in it. This argument works over \(k(j)\)
first, followed by adjoining \(X\). It does not require the
norms to be coprime.

## Descent to a fixed low coefficient at the supersingular point

Let \(W_{m,N}(j)=\operatorname{Tr}(R_N^m)\) in the single
level extension over \(k(j)\). It is a polynomial by the
preceding integral product or by summing the eta conjugates.
It has coefficients in \(\mathbb F_2\) by permutation of the
roots under coefficient Frobenius. It is monic of degree
\(m(N-1)/3\) because the canonical branch is the unique
one of maximum pole order. The cyclic trace before section is
\(Z^{m-h}W_{m,N}(Z^3)\). For any nonzero integer \(s\),
\(\operatorname{CT} Z^s=0\): for odd \(s\) use
\(q\,dZ^s/dq=Z^s\), and remove the dyadic part of \(s\)
by Frobenius. Thus (1) reads
\[
 [j^{(h-m)/3}]\,W_{m,N}(j)=2^{\omega(N)-1}\bmod2.
\]
In the simple case \(h=7,m=1\) only **the coefficient at
\(j^2\)** is needed.

More explicitly put
\[
 P_s(Z)=\sum_{k'=1}^s [q^s]X^{k'}\,Z^{k'} .
\]
Its principal part in \(q\) is \(q^{-s}\) and it has zero
constant term. To verify this, pair the difference with
\(X^i,\ i=1,\ldots,s\) by the constant term. All pairings
vanish by the rule for \(Z^s\). The test is triangular on
the possible negative powers of \(q\). Each reciprocal
\(1/Y_{a,b,r}\) has just its leading negative term. The
same root sum as in (1) therefore gives
\[
 Z W_{1,N}(Z^3)=\sum_{e^2\mid N}\mu(e)P_{N/e^2}(Z),\qquad
 W_{1,N}(j)\in j^2\mathbb F_2[j^8].                          \tag{2}
\]
Indeed the two polynomials have the same principal part
and no constant. The support follows from \(k'=N/e^2\bmod24\).
The familiar principal-part method also appears in the
[earlier trace work](quadratic_line_radius_strip_singular_grid_cmtrace.md).
Formula (2) alone asks for ordinary bits as inputs if it
is applied coefficient by coefficient.

The low coefficient is the second **Hasse** coefficient
at \(j=0\), the characteristic-two supersingular point on
the coarse base line. Ordinary second differentiation loses
it. The finite free algebra \(k[j][R_N]\) has rank \(\psi(N)\)
over \(k[j]\) by the monic minimal polynomial. The required
jet is the coefficient of \(j^2\) in the matrix trace of
multiplication by \(R_N\) after reduction modulo \(j^3\).
This procedure needs no unramified or simple-root hypothesis.
It retains the multiplicities of colliding branches. Replacing
the algebra by just the set of points in the reduced special
fiber would lose the jet. An explicit basis of that algebra
already has \(\psi(N)\ge N\) elements. A direct formula for
its trace jet without constructing it would be a different
algorithm.

## Cartier on the Laurent expression and on the trace

Use the differential \(\omega=dX/X=dq/q\) at the chosen
Tate cusp. On functions put
\(\mathcal U(f)\omega=\mathcal C(f\omega)\) with
\(\mathcal C\) the Cartier operator. In a local parameter
\(t\) with \(\omega=dt/t\) its rule takes the coefficient
at \(2i\) to its square root at \(i\), for all integers
\(i\). This applies also to \(t=q^{1/b}\) for odd \(b\).
On binary coefficients it is exactly \(U\).
For an algebraic verification on the above finite separable
function fields use \(X\) as separating parameter. Each
\(f\) has unique form \(f_0^2+X f_1^2\) and
\(\mathcal U(f)=f_0\), since \(X\) has only odd terms
at the chosen cusp. This rule commutes with embeddings
fixing \(X\), and hence with trace. It also gives
\(\mathcal U(fg^2)=g\mathcal U(f)\).
The square root on coefficients matters on individual
nondistinguished branches.

For \(r=\log_2 u,\ k_*=(h-m)/3=(2u-10)/3\),
\(0\le k_*<u\). Therefore
\[
 \boxed{
 \operatorname{Tr}\big(B_N\mathcal U^r A_N\big)
 =\mathcal U^r\big(Z^{m-h}W_{m,N}(Z^3)\big)
 =\sum_{v\ge0}[j^{k_*+uv}]W_{m,N}(j)\ j^v.}                 \tag{3}
\]
In fact \(\mathcal U^r(Z^i)\) vanishes unless \(u\mid i\),
when it is \(Z^{i/u}\), and three is odd. The right side
is a polynomial in \(j\), with **no negative powers of \(j\)**.
Its constant in \(j\) is the desired bit. This uses the
trace at the input's own level. When pooling, sum the
individual traces. Taking a single trace from the compositum
would insert relative degrees that can be even.

## What survives before and after trace

Assume \(u^2\le D\) on the current grid. Let \(e_0\) be the
smallest positive exponent with \([q^{e_0}]X^7=1\) and
\(e_0=17N\bmod u\). It is common to the pool.
It exists with \(e_0\le63u^2\). Indeed \(17N/7\) is one
modulo eight, hence has an odd square root modulo \(u\).
Among the first three positive representatives of one
root at least one \(s\) is prime to 21, since each of
three and seven excludes at most one. Then
\(7s^2\le63u^2\) has ordinary bit one.

The first term of \(1/X_N^{17}\) is \(q^{-17N}\); the
next possible term is higher by \(24N>e_0\). Consequently
the distinguished pole orders in \(q\) are exactly
\[
 \frac{17N-e_0}{u}\quad\text{for }\mathcal U^r A_N,\qquad
 \frac{mN-3u-e_0}{u}\quad\text{for } B_N\mathcal U^r A_N .
\]
Every other cyclic branch has \(b\ge5\) and \(a/b=N/b^2\).
Its corresponding orders are at most
\((17N/25-7)/u\) and \((mN/25-3u-7)/u\), respectively.
Section can only discard terms or divide their degrees
by \(u\). Both bounds lie strictly below the distinguished
orders, since \(e_0\le63D\) and \(N>2^{2K-133}\).

It follows that (3) is monic of degree
\((mN-3u-e_0)/(3u)\). Distinct retained norms give distinct
degrees. Their sum after cancelling duplicates has the
degree of the largest norm. Thus even the descended
polynomial is too large for a dense array.

Before trace, **each** of the two summed expressions above
over a nonempty set of distinct retained norms generates
the full compositum over \(k(X)\). Indeed only the largest
norm can supply the leading pole, and it does so only on
its distinguished branch. Any embedding fixing the sum
must preserve that branch, hence \(X_N\) at the largest
norm. Subtract it and descend through the pool. Separability
and the compositum calculation prove the asserted degree
\(\psi(\operatorname{lcm}N)\). The common \(e_0\) is used
here. This degree obstruction concerns representations of
the function in an algebraic extension before tracing.

There is also a statement specifically about the scalar.
At squarefree clean \(N\) a noncanonical branch has
\((a,b)=1,\ b>1\). A nonzero constant term would require
\(b\mid L\) for an active scale, excluded by cleanliness.
In particular at a prime \(N>m\) the vector of branch
constant terms is one at the distinguished branch and
zero everywhere else. This holds also after the Cartier
projection, since each constant is just taken to its
\(u\)-th root. By transitivity, changing the embedding
realizes every coordinate vector. A linear combination
of individual branch constants with fixed weights that
is required to give the trace under every embedding must
therefore give **weight one to every branch**. This
argument does not charge a base-line formula computing
the trace directly, nor a calculation confined to the
one prescribed Tate embedding.

## Checks and remaining cost

For the finite comparison use primitive versus unrestricted
root sums, including \(7^3\), \(7\cdot5^2\) and indices sharing
a scale factor. Independently recover (2) by principal-part
elimination and compare its second Hasse coefficient with
direct primality or prime-power testing. For (3) compare
the complete polynomial after section, including its leading
degree when the stated size condition is met. Drop cyclicity
or negative indices as controls. A discrepancy rejects the
corresponding identity.

This is a paper derivation with no arithmetic jobs or
training. The primitive trace removes the ordinary false
marks on the physical band, but evaluating the required
jet remains open. No speed or timing improvement is assigned.
A decisive next test is whether multiplication by \(R_N\)
has a directly accessible trace modulo \(j^3\) on the
ramified supersingular fiber without constructing the
degree-\(\psi(N)\) correspondence or using ordinary parity
itself as an input.
