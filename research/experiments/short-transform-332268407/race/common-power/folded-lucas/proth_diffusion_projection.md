# The smallest odd rotation period for the auxiliary coefficient

A period of **7,867** removes all 15,720 shifted terms in the
[auxiliary calculation](proth_diffusion_auxiliary.md) using their
indices alone. It reduces the exponent on the denominator from
1,092,342 bits to **90 bits**. The new numerator uses
\(q^{433227823}\). Its complete expression has field degree at least
**61,889,689 times** the degree of an original row, over the same
base. The requested index still has 166,096,421 bits.
[Replay](proth_diffusion_projection.py)

The minimum period concerns a filter that retains the center and
kills all other positions left by the modulo-three test. For an
individual row with certified arithmetic zeros the [original CRT
construction](proth_diffusion_auxiliary.md) already works with
the identity operator. Neither construction evaluates the central
coefficient.

## Which terms can cancel?

Use \(m=332192807,\ j=166096390,\ M=2^j,\ Q=q^{2M}\),
\(n=1+29\cdot2^m\) and \(I=(n-1)/(2M)\).
Write \(Y_a(q)=\sum_{x\equiv a\bmod M}q^{x^2}\) over all integers.
In the [filtered series](proth_diffusion_cusps.md)
\(F=(W+W^4)W^4\) put \(H\) equal to the terms with exponents
\(1\bmod 2M\), retaining their original exponents. Take odd
\(0<a<M/4\) divisible by 3, with \(2^{32}\mid c_a=1+7a^2\).
The row and its normalized auxiliary factor are
\[
 Z_a=H\frac{Y_a(q^7)}{Y_1(q)^{c_a}}
     =\frac Hq (Y_1/q)^{-c_a}P_a(Q),\qquad
 P_a(Q)=q^{-7a^2}Y_a(q^7)=\sum_{\ell\in\mathbb Z}Q^{e_{a,\ell}},
 \qquad e_{a,\ell}=7\ell(M\ell/2+a).
\]
The first possible correction from the denominator is at least
\(2^{32}(M/2-1)>I\). The row contributes
\([q^{n-2Me_{a,\ell}}]F\) at index \(I\) for each shift.
The bounds on \(\ell\) in the original construction and the support
of \(F\) modulo three leave \(\ell=3k,\ |k|\le7860\).

All noncentral shifts are pairwise distinct, even across different
rows. Indeed for \(r=|\ell|>0\), \(2e_{a,\ell}/7\) lies in
\[
 (Mr(r-1),Mr^2)\quad(\ell<0),\qquad
 (Mr^2,Mr(r+1))\quad(\ell>0).
\]
These intervals are disjoint, and with \(\ell\) known the shift
determines \(a\). This argument even allows \(a<M/2\).
Consequently a constant combination of rows cannot pair off any
extra index. Rotating an entire row \(Q\mapsto\zeta Q\) only
multiplies its requested coefficient by \(\zeta^I\). For a
combination of rows with isolated centers, retaining the unknown
bit requires the resulting scalar weights to sum to one. In
particular the binary sum of an even number of such rows vanishes
at this index.

## A sharp period bound for rotating the auxiliary factor alone

Fix an odd period \(L\). A filter on \(P_a\) gives a weight to
each exponent modulo \(L\). Equivalently it is a linear combination
of rotations by powers of a primitive \(L\)-th root, by Fourier
inversion over \(k=\overline{\mathbf F}_2\). Require weight one
at zero. For several rows it suffices to analyze one with nonzero
central weight, scaled to one, since the other shifts are disjoint.

The allowed exponents are
\[
 e_{a,3k}=21k(3Mk/2+a),\qquad |k|\le7860 .
\]
The shift at \(k=L/\gcd(L,21)\) always returns to zero modulo
\(L\). This rules out every odd \(L\le7860\) and also 7861
and 7863, divisible by 7 and 3 respectively. For \(L=7865\)
or 7867 the coefficient \(3M/2\) is invertible modulo \(L\).
The linear factor has a root with \(|k|\le L/2\), so that root
must be zero. Thus \(L\mid a\). But \(7865=5\cdot11^2\cdot13\)
divides \(715^2\), giving another noncentral zero at \(k=715\).

The next period \(L=7867\) is prime. Choose
\[
 a=10\,071\,766\,848\,099=L\cdot1\,280\,255\,097,\qquad
 c_a=710\,083\,412\,097\,262\,454\,579\,396\,608 .
\]
This uses the original binary root modulo \(2^{31}\) up to sign
and the constraint \(3L\mid a\). It gives \(\nu_2(c_a)=32\).
The phases now satisfy
\(e_{a,3k}\equiv (63M/2)k^2\bmod L\). Only \(k=0\) returns
to zero. This proves minimality.

Let \(\Pi_L\) keep powers of \(Q\) divisible by \(L\), with no
rescaling. On the full row \(L\mid e_{a,\ell}\) is equivalent
to \(L\mid\ell\). Substituting \(\ell=Lr\) gives, for
\(A=a/L,\ D=7L^2=433227823\),
\[
 \Pi_L P_a=q^{-7a^2}Y_A(q^D),\qquad
 Z_*=\frac Hq(Y_1/q)^{-c_a}\Pi_L P_a
     =H\,\frac{Y_A(q^D)}{Y_1(q)^{c_a}},\qquad
 [Q^I] Z_*=[q^n]F .                                           \tag{1}
\]
This identity permits a single rescaled theta row in place of
the list of rotations.

### Number of explicit rotations at this period

For one row write \(P(X)=\sum_{r=0}^{L-1}\alpha_r X^r\) for the
rotation weights, so the multiplier at exponent \(e\) equals
\(P(\zeta^e)\). The set of noncentral phases is a full coset of
the nonzero squares modulo \(L\). Since \(L=3\bmod8\), both
\(-1\) and 2 are nonsquares. Thus \(P(1)=1\) and the required
zeros imply
\[
 P(X)P(X^{-1})=1+X+\cdots+X^{L-1}\pmod{X^L-1}
\]
by evaluation on all \(L\)-th roots. With \(w\) nonzero weights
the left side has at most \(w(w-1)+1\) terms, requiring
\(w\ge90\). For binary weights, squaring sends the prescribed
zeros to the complementary coset, so \(P\) itself equals the
all-ones polynomial. All 7,867 rotations are then necessary in
this explicit representation.

## Degree of every nonzero constant combination of the original rows

Write \(t=\Delta(q)\), \(T=\Delta(q^7)\), \(K=k(W,T)\).
Let \(E\) be the [level-\(j\) cyclic field](proth_eta_field.md)
over \(k(W)\) after adjoining \(T\). We first check that
\([E:K]=M/4\). At \(W=0\), \(t\) has order one. The
[degree-eight relation](proth_diffusion_auxiliary.md)
\[
 T^8+t^2T^2+tT+t^8=0
\]
has Newton polygon with root orders 7 once and \(1/7\) seven
times. The order-seven root is the chosen series. The other
seven form a single local factor by their denominator. Thus the
extension of \(k(W)\) by \(T\) either is trivial or has degree
eight with local degrees 1 and 7. In the second case any
nontrivial common subfield with the cyclic tower would split
over \(W=0\), forcing the branch of local degree seven into a
relative degree at most four. This proves disjointness since the
theta tower is Galois.

For odd \(v\), the automorphism \(\sigma_v\) sends \(Y_a\) to
\(Y_{va}\), \(H\) to the part of \(F\) of degree \(v^2\bmod 2M\),
and \(Y_a(q^7)\) to \(Y_{va}(q^7)\). The last action follows from
the eight-row identity in the auxiliary construction. At level
eight the equation \(t B_1(q^7)=T B_1(q)+t^2T^2\) gives the
same multiplication of odd labels on both sides. The even rows
are fixed. At level \(j\) reindex the sum by \(b\mapsto vb\bmod8\)
and divide by \(Y_{va}\).

Use the [Pell witness for the involution](proth_diffusion_orbits.md).
Since \(j\) is even and at least 18 it supplies an odd
\(0<u<M/9\) with \(b=M/2-u\) and
\[
 p=\operatorname{ord}_q(\sigma_b H)\le M+u^2<M^2/4,\qquad
 b>7M/18,\qquad b^2-u^2>45M^2/324 .
\]
Indeed \(M+u^2=17y^2\) has the required nonzero coefficient and
is congruent to \(b^2\bmod 2M\). For the current level the
inverse-unit exponent is 36,618,497 and \(y=8\bmod17\).
The unique involution of the cyclic group exchanges the classes
of \(u\) and \(b\).

Take any nonempty set of distinct positive odd \(a<M/2\) divisible
by three and constants \(\lambda_a\in k^\times\). For
\(S=\sum_a\lambda_a Z_a\) let \(a_*\) be the largest index and
\(c_*=1+7a_*^2\). At the \(b\) branch the orders are
\[
 \operatorname{ord}_q(\sigma_b Z_a)
 =p+7|ba|_M^2-c_a b^2
\]
where \(|x|_M\) is the magnitude of the least absolute residue.
They strictly decrease as \(a\) increases. A difference of distinct
positive odd squares is at least eight, and \(8b^2>M^2/4\).
Thus only the largest index supplies the leading term. Since
\(c_*\ge64\),
\[
 \operatorname{ord}_q(\sigma_b S)
 <2M^2-c_*b^2<-c_*u^2
 \le\operatorname{ord}_q(\sigma_u S).
\]
The involution moves \(S\). Every nontrivial subgroup of a cyclic
2-group contains that involution, proving
\[
                   [K(S):K]=M/4.                             \tag{2}
\]
In particular (2) holds for any constant combination of the
distinct CRT rows. A trace to a proper intermediate field is
fixed by the involution, so a nonzero such trace cannot be a
constant combination of these rows. A trace involving other
conjugates would require a separate coefficient identity.

## The field cost of the projected row

We show
\[
                   [K(Z_*):K]\ \ge\ L^2 M/4 .                 \tag{3}
\]
This part uses the modular curve of odd level \(D\). For clarity,
let \(C\) be the function field over \(k\) of the compactified
\(X_0(D)\) and put \(t_D=\Delta(q^D)\). In characteristic two
the elliptic \(j\)-invariant is \(1/t\) since \(E_4=1\bmod2\).
The source and target maps of the cyclic isogeny therefore give
\(t,t_D\) on \(C\), using the branch with parameter \(q\) at
the usual cusp. For level prime to the characteristic the curve
is geometrically integral with good reduction. Both maps have
degree
\[
 \psi(D)=D\prod_{p\mid D}(1+1/p)=8L(L+1)=495\,180\,448<2D .
\]
The degree counts cyclic subgroups in the generic \(D\)-torsion
by dividing the number of primitive vectors by \(\varphi(D)\).
The two maps are interchanged by the dual isogeny. At the usual
cusp the Tate quotient by \(\mu_D\) replaces \(q\) by \(q^D\),
so the orders of \(t,t_D\) there are \(1,D\). At the dual cusp
they are \(D,1\). Over \(t=0\) both maps take cusps to cusps,
and the order of \(t_D\) is always positive and at most
\(\psi(D)\). These are the standard prime-to-characteristic
modular curve and cusp facts used here.
[Deligne and Rapoport, *Les Schémas de Modules de Courbes Elliptiques*](https://doi.org/10.1007/978-3-540-37855-6_4)

Let \(B_D\) be the ordinary level-\(j\) theta tower in the
variable \(q^D\) over \(k(t_D)\). This cyclic extension splits
above \(t_D=0\), with its branches indexed by odd sign classes
modulo \(M\). Its intersection with \(C\) is \(k(t_D)\).
Otherwise the ramification-\(D\) cusp over \(t_D=0\) would have
to fit in degree at most \(\psi(D)/2<D\) above the intersection.
Thus after base change to \(C\) we can choose any theta branch
over the dual cusp. In particular \(Y_A(q^D)\) has a branch
with order one in \(t_D\), by sending \(A\) to the class of 1.
On this branch its order normalized by \(v(t)=1\) is \(1/D\).

Above \(t=0\) the old field \(E\) has ramification indices dividing
63. The relation \(t=(W+W^4)(1+W)^8\) gives indices 1 or 9,
the ordinary tower splits over these points, and the Newton
polygon for \(T\) over \(k(t)\) gives indices 1 or 7. These
indices are tame. Extend the branch just found to the compositum
with \(E\). The value group of \(E\) there lies in
\((1/63)\mathbb Z\), so adjoining the value \(1/D\) enlarges
its index by at least \(L^2\), as \(D=7L^2\) and
\(\gcd(L,63)=1\). The multiplier \(H/Y_1^{c_a}\) in (1) is
nonzero in \(E\). Consequently
\[
 [E(Z_*):E]=[E(Y_A(q^D)):E]\ge L^2 .
\]

It remains to see that \(K(Z_*)\) contains \(E\). Each of \(t,t_D\)
has a simple zero on the modular curve and is therefore a separating
variable. The theta tower equations are separable as well.
If the containment failed, some
automorphism of a separable closure fixing \(K(Z_*)\) would act
nontrivially on \(E\). Taking a power gives such an automorphism
\(\tau\) inducing the involution on \(E/K\). Extend \(\sigma_b\)
to the closure and use the order at the original \(q\)-branch
with \(v(t)=1\). For every conjugate over \(K\) of the new theta
row its order lies between 0 and \(2D M^2/4\). Indeed
\(v(t_D)\le\psi(D)<2D\) at every cusp over \(t=0\), and the
theta orders relative to \(t_D\) are squares below \(M^2/4\).
Since \(c_a>8D\),
\[
 v(\sigma_b Z_*)<
 (1/4+D/2)M^2-c_a b^2
 <-c_a u^2\le v(\sigma_b\tau Z_*) .
\]
This contradicts \(\tau Z_*=Z_*\) and proves (3).
The degree estimates concern entire algebraic expressions over the
specified base. The cost of extracting one coefficient remains open.

## Checks

The [script](proth_diffusion_projection.py) rules out all 3,933
smaller odd periods. It checks all 15,720 noncentral phases at
the minimum, including disjointness from their negatives and
doubles. Across smaller moduli it verifies 8,250 distinct shifts,
compares 71 projected rows with 710 directly rescaled square terms,
and checks 112 ordered poles using the actual two-square series.
The large-level check uses interval arithmetic for the Pell
reduction index and modular powering for the residue of \(y\).

On one low-priority M4 thread the replay took 0.0217 CPU seconds
inside the script, 0.17 seconds elapsed and 35,323,904 bytes peak
resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_projection.py
~~~
