# Reciprocal class sums from fixed points in characteristic two

## Protocol · 2026-12-19

Independently prove the degree \(4i+3\) from the
[binary Hecke calculation](quadratic_line_radius_strip_singular_grid_cmhecke.md).
Avoid using analytic modular trace inversion. Write
\(m=2^r u\) with \(u\) odd and \(d=2^{r+1}\).
Predict the polynomial identity
\[
 \prod_{\substack{x>0\ {\rm odd}\\x^2<8m}} P_{8m-x^2}(Z)=
 \begin{cases}
  1+Z^{d-1} & u=1,\\
  (1+Z^{d-1})^{u+1}+Z^{du-1} & u=3,5,
 \end{cases}
\]
where \(P_N=\prod_{g^2\mid N}H_{-N/g^2}\bmod2\).
For every \(u\) supported on 3 and 5, predict that the
sum of the \(i\)-th powers of the reciprocal roots is
\[
              \sum_{a\ge1}[X^{da-i}]\,T_u X^a,
                 \qquad X=\Delta\bmod 2 .
\]
Use \(1\le m\le 32\), then \(33\le m\le128\).
Check all \(1\le i\le31\) with the class polynomials
as a reference. Compute the operators from the local
equations for 3 and 5. Test omissions of noncyclic
subgroups, square contents and the even part of \(m\).
Require failures of each control and reject either
identity at the first mismatch. No training or
primality screening enters these deterministic checks.

### Follow-up on sparse leading powers

The local proof below also predicts a growing gap below
the highest power at \(i=2L+1\), \(L\) a power of two.
Require the gap in \(\Delta\)-degree to be at least
\(8\lceil L/26\rceil\), both for this moment and after
summing its full layer. Compare with the independent
two-operator solve through \(i=257\), including the
previously used small cases and new top indices 129
and 257. Count isolated top terms exactly.

## The reciprocal roots of a correspondence

Work over the algebraic closure of the binary field.
Write \(X=1/j=\Delta(q)\) at the Tate cusp. For an
ordinary curve \(E\) with this coordinate let
\(Y_H=1/j(E/H)\) for each subgroup \(H\) of order
\(u\). Use all subgroups, including noncyclic ones,
with repeats when the targets coincide. The multiset
can be taken over the generic \(X\). Its symmetric
functions are rational over the binary field by descent,
and have no pole at finite nonzero \(X\), since
prime-to-two isogenies preserve ordinarity.

First, **every branch** satisfies
\[
                      dY_H/Y_H=dX/X.
\]
Indeed at the Tate cusp the target parameters are
\(\zeta_c^h q^{a/c}\) with \(ac=u,\ 0\le h<c\).
This is the list from index-\(u\) sublattices in
Hermite normal form, or directly from the subgroup
of roots of unity of order \(a\) and the cyclic
quotient of order \(c\) in the valuation group.
Here the quotient by the roots of unity sends \(q\)
to \(q^a\), and one then takes each \(c\)-th root.
The logarithmic derivative of
\(\Delta(q)=\sum_{\ell>0\ {\rm odd}}q^{\ell^2}\)
is one, and \(a/c\) reduces to one. The identity
in these separable local expansions is an identity
of differentials on the correspondence. In particular
\(\sum_H Y_H^k=T_u X^k\) for positive \(k\), since
summing the same expansions gives the ordinary
Hecke formula modulo two, with all odd weight
factors equal to one.

### The supersingular branch

We will need the following bound at the only
supersingular invariant \(j=0\):
\[
           \delta_H=Y_H/X-1\ \in\ t^6\mathbb F_4[[t^2]],
          \qquad X=(1+t^3)/t^{12}.
\]
Take \(E_t:y^2+txy+y=x^3\), with this value of \(X\).
The fiber at zero has three rational points over
\(\mathbb F_2\), so its fourth-power Frobenius is
\([-2]\). Thus every subgroup of odd order on that
fiber descends to \(\mathbb F_4\), and each lifts
uniquely as an étale subgroup over \(\mathbb F_4[[t]]\).
The quotient at zero also has scalar Frobenius
\([-2]\), hence any geometric identification with
\(E_0\) commutes with fourth-power Frobenius and
descends to the same field.

Write the quotient with this identification in the
same normal form \(E_z\), \(z\in t\mathbb F_4[[t]]\).
For example, start with a Weierstrass equation
reducing to \(E_0\) and make the usual change
\(x=v^2 x'+r,\ y=v^3 y'+v^2 s x'+w\).
At the identity in the special fiber the differentials
of the new coefficients \(a_2,a_3,a_4,a_6\) in the
change parameters are \(dr,dv,ds,dw\), respectively.
Hensel lifting sets those coefficients to \(0,1,0,0\).
Now the differential identity gives
\[
       \frac{z^2 z'}{1+z^3}=\frac{t^2}{1+t^3}.
\]
Comparing orders forces \(z\) to have order one.
Comparing the leading coefficient and the relative
coefficient of \(t^2\) gives
\(z=ct(1+B t+B^2 t^2+O(t^3))\) with \(c^3=1\).
Consequently
\[
 \frac{Y_H}{X}=(t/z)^{12}\frac{1+z^3}{1+t^3}
              =1+(B^4+B)t^4+0\cdot t^5+O(t^6).
\]
Here \(B^4=B\), and the derivative of the ratio
vanishes. This proves the claimed bound, including
the absence of all odd powers. In particular
\(T_u X^k\) is a polynomial of degree at most \(k\)
with zero constant, by its behavior at infinity,
at ordinary points and at the Tate cusp.

### Fixed points and contents

For \(Z=1/X\), define
\[
                    F_m(Z)=\prod_{|H|=u}(1+Y_H/X^d).
\]
The bound at infinity gives constant one at \(Z=0\).
The only possible pole is at \(X=0\), so \(F_m\)
is a polynomial in \(Z\). At each ordinary point
the individual branches can be read in a family
with parameter \(X\), for example
\(y^2+xy=x^3+X\), since odd torsion is étale.
Each factor has a simple zero when \(Y_H=X^d\),
by the differential identity and even \(d\).
Repeated targets therefore contribute individually.

Such a subgroup gives an isogeny \(\phi:E\to E^{(d)}\)
of degree \(u\), unique up to sign since ordinary
automorphisms are \(\{\pm1\}\). The endomorphism
\(\widehat\phi\circ {\rm Fr}_d\) has degree \(du=2m\)
and inseparable degree \(d\). Conversely an endomorphism
with these degrees has a unique separable factor after
the relative Frobenius. Dualizing it recovers \(\phi\)
and the subgroup. This bijection uses endomorphisms
up to sign. Their traces are odd, since the two
components at the split prime two have valuations
\(r+1,0\). Equivalently the map on the étale
two-torsion is a unit and its dual kills that group.

For a fixed positive odd trace \(x\), the characteristic
polynomial is \(T^2-xT+2m\) and \(x^2<8m\). In an
ordinary endomorphism ring containing a root, exactly
one of the two roots has inseparable degree \(d\),
since conjugation interchanges their components at two.
Choosing the positive trace has already divided by sign.
The possible orders are exactly those of discriminant
\(-(8m-x^2)/g^2\) for every \(g^2\mid8m-x^2\).
The ordinary CM correspondence identifies the geometric
invariants with the roots of the corresponding Hilbert
polynomials mod two, once for each class. In this use
two is split and prime to every conductor. One can
see preservation of the endomorphism order by lifting
an ordinary curve canonically, which lifts all its
endomorphisms. Conversely a CM lift with this order is
canonical locally at two, since the two idempotents of
the completed order split its connected and étale parts.
No exceptional unit group occurs.
[Ordinary class count](quadratic_line_radius_strip_singular_grid_cmcheck.md)
and [Waterhouse, §4](https://www.numdam.org/item/ASENS_1969_4_2_4_521_0/)

Thus the reciprocal factors, with multiplicities, give
\[
      \boxed{F_m(Z)=
          \prod_{\substack{x>0\ {\rm odd}\\x^2<8m}}P_{8m-x^2}(Z).}
\]
Both sides have constant one. For \(u=1\) the only target
is \(X\). For \(u=p=3,5\) the monic equation of the
targets \(Y\) is \((Y+X)^{p+1}+XY=0\). Substitution
of \(X^d\) gives both polynomials in the protocol.
[Nicolas–Serre, equations (13), (14)](https://arxiv.org/pdf/1204.1036)

## Recovering the moments without analytic inversion

Put \(S_i(N)=[Z^i]ZP_N'/P_N\) and
\(\mathcal S_i=\sum_{N=7\bmod8}S_i(N)q^N\). At infinity,
logarithmic differentiation and geometric expansion give
\[
 \begin{aligned}
 [q^{8m}]\,\Delta\mathcal S_i
 &= [X^{-i}]\sum_H \frac{Y_H}{X^d+Y_H}\\
 &=\sum_{a\ge1}[X^{da-i}]T_u X^a
  =\sum_{a\ge1}[X^{2a-i}]T_m X^a .
 \end{aligned}
\]
The first equality uses the odd-square expansion of
\(\Delta\) and \(Z=1/X\) in characteristic two.
For the last equality \(T_m=T_u U_2^r\), where
\(U_2\) takes every second coefficient. It kills odd
powers of \(X\) and halves even exponents. Thus only
indices \(2^r a\) survive in the last sum. The sums
are finite by the polynomial degree bound.

For positive odd \(b\) define
\[
                 D_b=\sum_{h=1}^b [q^{-h}]X^{-b} T_h .
\]
Only odd \(h\) occur. On positive polynomials in \(X\)
one has \([q]D_b f=[X^b]f\) by the formal residue
change of variable \(dX/X=dq/q\). Commutation of
Hecke operators, including \(U_2\), now gives
\([q^m]D_b X^a=[X^b]T_m X^a\). In particular \(D_b\)
annihilates positive degrees below \(b\). For \(b>1\)
it also kills constants when acting by these subgroup
sums, since their sizes \(\sigma_1(h)\) at odd \(h\)
have the parity of \([q^h]\Delta\), and
\([q]D_b\Delta=0\).

Since \(\Delta\mathcal S_i\) is supported on multiples
of eight, the preceding coefficients prove for odd \(i\)
\[
     \boxed{\mathcal S_i=X^{-1}
           \left(\sum_{a=(i+1)/2}^i D_{2a-i}X^a\right)^8 .}
\]
This proof of the [dual formula](quadratic_line_radius_strip_singular_grid_cmtrace.md)
uses neither its analytic trace inversion nor a degree
assumption on \(\mathcal S_i\).

For \(b=2a-i>1\), in the sum of \((Y_H/X)^a\)
defining \(X^{-a}D_b X^a\), the terms in
\(\delta_H^k=(Y_H/X-1)^k\) vanish for \(k<b\).
Every other term has \(t\)-order at least \(6b\).
Since \(X\) has pole order twelve, this gives
\(\deg D_b X^a\le a-\lceil b/2\rceil=(i-1)/2\).
The term with \(b=1\) is \(X^{(i+1)/2}\).
This proves the exact degree **\(4i+3\)**.

## A growing gap below the leading term

The arithmetic of the coefficient field improves the
degree bound. Let \(R_j\) have the base-four digits
of \(j\) written as elements of \(\mathbb F_4\), in
increasing powers of \(t^2\), starting at \(t^6\).
Fix a bijection taking zero to zero. Divide \((1+V)^a\)
by \(\prod_{j=0}^{b-1}(V-R_j)\) over \(\mathbb F_4[[t]]\).
The remainder has degree below \(b\) and cancels in
the sum over the substitutions \(V=\delta_H\).
The quotient has integral coefficients. For every
such substitution, at least \(\lfloor b/4^h\rfloor\)
of the \(R_j\) agree in the first \(h\) digits, so
\[
 \deg D_b X^a \le a-\left\lceil\frac b2+
                       \frac16\sum_{h\ge1}\lfloor b/4^h\rfloor
                        \right\rceil \qquad (b>1).
\]
This uses order six for every factor and two more
for each matched digit. In particular only \(b=O(k)\)
can affect the highest \(k\) possible powers in the
dual sum, uniformly in \(i\).

Take \(i=2L+1\), \(L\) a power of two. Write
\(a=L+c,\ c=(b+1)/2\). When \(b>1\), \(D_b X^c=0\).
In \((1+\delta_H)^a=(1+\delta_H^L)(1+\delta_H)^c\)
the first part therefore cancels, leaving order at
least \(6L\). The distance from the leading degree
\(L+1\) in the dual sum is at least both
\[
 \frac{L+1-b}{2},\qquad
 \frac12+\frac{\lfloor b/4\rfloor}{6}.
\]
The first suffices for \(b<12L/13\), and the second
for \(b\ge12L/13\), to give a distance of at least
\(\lceil L/26\rceil\). Hence the next power of \(X\)
in \(\mathcal S_i\) is at least **\(8\lceil L/26\rceil\)**
degrees below \(8L+7\).

The same bound applies to a [whole layer](quadratic_line_radius_strip_singular_grid_cmfold.md)
\(s\ge4\), \(L=2^{s-4}\). Its largest index \(2L+1\)
is the only index with two binary ones. Every other
index has high bit at most \(s-6\), hence is below
\(L\), and has degree below \(4L+3\). There are no
other indices for \(s<8\). This gives a long interval
of zero coefficients in the modular polynomial at
the production layer. It does not force a similar
gap in its expansion in \(q\).

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmfixed.py)
used the reciprocal local equations
\[
 \sum_{a\ge1} (T_p X^a) Z^a
        =\frac{XZ^p}{(1+XZ)^{p+1}+XZ^p},\qquad p=3,5,
\]
by logarithmic differentiation. The ordinary Hecke
recurrence at prime powers includes noncyclic targets.
The control that removes them uses Möbius inversion
over square divisors, since a subgroup containing full
\(g\)-torsion factors through multiplication by \(g\).

On the two windows there were 19 indices each, with
91 and 231 constituent labels respectively. All 19
predicted full products and 1,178 moment bits agreed
with the [integer class polynomials](quadratic_line_radius_strip_singular_grid_cmcheck.py).
There were 390 contents, 222 one bits, 15 indices with
noncyclic subgroups and 27 even indices. Omitting
noncyclic subgroups changed 169 bits, omitting square
contents changed 394 and taking only the odd part
of \(m\) changed 446.

The independent [two-operator solve](quadratic_line_radius_strip_singular_grid_cmhecke.py)
through odd index 257 gave gaps \(8,16,16,32,64,128,
256,512\) for layers 4–11, identical on the single
top index and the full layer. The data suggest the
sharper gap \(4L\) from \(L=4\) onward. The argument
above proves only the stated weaker bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmfixed.py
~~~

An initial comparison of the leading terms of
\(T_p^2 X^{4i+3}\) and \(T_p X^i\) cost .01 M4
CPU seconds and .03 wall. Matching their degree
drops after rescaling fails already at \(i=9,p=5\),
where the latter vanishes and the former has
degree seven. The first fixed-point replay took
.07 CPU and .09 wall. The full replay including
the gap check took .13 CPU and .18 wall, peak RSS
30,982,144 bytes. Total .21 CPU and .30 summed wall.
No accelerator or production powers.

The unweighted product at \(u=1\) pools every trace
of a given height. A particular target parent still
requires a restriction on the trace. One test is to
lift the correspondence to a chosen generator of
étale two-power torsion and derive a trace-restricted
fixed-point product before expansion. The present
identities give no priced acquisition algorithm or
measured discovery-odds gain.
