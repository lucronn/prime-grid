# Quartic substitutions and weighted discriminants

## Protocol before evaluating the finite checks

The [cubic argument](gfn_discovery_grid_signal.md#an-incompatible-pair-of-cubic-counts)
uses the fact that a reducible cubic has a root. A reducible
quartic can also split as two quadratics. Test whether either
pattern could supply a guaranteed composite screen on the
[five-factor grid](gfn_aligned_octet_quota.md) or the
[shift-four grid](gfn_discovery_survival.md).

For \(D=2^{21},2^{23}\) let
\[
 P(T)=G(T)/s,\qquad G(T)=aT^4+bT^3+cT^2+dT+e,
\]
where \(a\ne0,\ s>0\) and these six integers have absolute
value at most \(2^{159}\). Allow every candidate to choose
its own quartic and rational argument for free. Test for an
algebraic factorization of \(G(T)^D+s^D\) over the rationals.
A filter would additionally need the evaluated factors to be
proper divisors of the candidate. Reject this route to removing
even 1% of equally screened jobs if the entire class is irreducible.

Predict that the quartic discriminant weighted by the number
of preimages rules out both splits at a nonzero simple critical
value. Separate the centered even quartics by quadratic norm
descent. For a double derivative root and a remaining simple
critical value at zero, test the second factorial moment by
parametrizing the ordered equal-value pairs. Use completely
split primes \(q=1+2Dk\), increasing k, with
\(26\sqrt q+6<D\), stopping when their product exceeds
\(2^{799}\) for each D. Verify by sieving and individual
half-power witnesses. A shortage leaves that height open.

Before any numerical inference, compare literal fiber counts,
discriminants and moments on every monic depressed quartic at
13 and 17, then a small fixed transfer set at 97, 193 and 769.
Use the largest dyadic D dividing \((q-1)/2\) in each field.
Include an offset causing a repeated critical value, a
discriminant root at zero, unequal leading and denominator
coefficients, translations, and the exceptional rational curve.
The initial proposed \(q=12289,\ D=2048\) misses the
inequality by direct substitution. Use \(q=65537,\ D=32768\)
for the sufficient case instead. Check both factor-pattern
implications by enumerating the products of two monic quadratics
on the two exhaustive small fields. Verify the
rational pair count over all values, including its missing
and repeated parameter positions. Retain examples outside the
sufficient range. Use a single offline, low-priority CPU thread,
with no prime labels or accelerators.

## Result

**Every quartic in the protocol gives an irreducible
\(G(T)^D+s^D\) over \(\mathbb Q\).** The conclusion is
uniform over rows and maps. It also holds away from the grid,
and the centered even case has no coefficient height limit.
The proof uses complete split-prime fields, including all
primitive roots in each one. These are algebraic tests on a
polynomial, independent of any model of prime density or of
the distribution of the actual bases in the fields.

Let \(\zeta\) be a primitive \(2D\)-th root and
\(K=\mathbb Q(\zeta)\). A root t of \(G(T)-s\zeta\)
satisfies \(\zeta=P(t)\), so its field contains K. As
\([K:\mathbb Q]=D\), proving irreducibility of this quartic
over K proves full degree \(4D\) over the rationals.
Set
\[
 J=b^3-4abc+8a^2d .
\]
After translation by \(-b/(4a)\) the linear coefficient of
G is \(J/(8a^2)\). Thus \(J=0\) characterizes quartics
even about their center.

## Two successive quadratic extensions

For any nonzero rational A and rational v, the element
\((\zeta-v)/A\) is nonsquare in K. When \(v=h/k\ne0\)
its norm is
\[
 \frac{h^D+k^D}{(kA)^D}.
\]
The numerator cannot be a square since the sum of two
nonzero fourth powers cannot be a square. For \(v=0\)
the valuation at every odd prime dividing A has the
same parity as its rational valuation, since K is
unramified at odd primes. If all are even, A is a square
in K, which contains \(i,\sqrt2\). But \(\zeta\) has
no square root in K because adjoining a primitive
\(4D\)-th root doubles the degree.

For completeness, suppose \(x^4+y^4=z^2\) with nonzero
positive integers and least z. Then x and y are coprime,
one even, say y. The primitive triple gives
\(x^2=m^2-n^2,\ y^2=2mn,\ z=m^2+n^2\), with m and n
coprime of opposite parity. The first equation modulo four
makes m odd. The second gives \(m=u^2,\ n=2v^2\).
Apply the primitive triple formula again to
\(x^2+n^2=m^2\), obtaining \(n=2rs,\ m=r^2+s^2\)
with r and s coprime. Their product is \(v^2\), so both
are squares, giving a new solution with \(u<z\).

If \(J=0\), complete the square to write
\(P(T)=A((T+w)^2+u)^2+v\) with rational coefficients.
Adjoin \(\alpha=\sqrt{(\zeta-v)/A}\) to K. This has
degree two by the lemma. The norm of \(\alpha-u\) back
to K is
\[
 u^2-(\zeta-v)/A=(\zeta-(v+Au^2))/(-A),
\]
again nonsquare even if the shifted offset vanishes.
Adjoining \(\sqrt{\alpha-u}\) therefore doubles the degree
again, giving the desired quartic degree.

## Reduction and critical values

Suppose \(J\ne0\). Take a prime \(q=1+2Dk\) with
\(q\nmid asJ\) and \(D>26\sqrt q+6\). Existence at the
required height is certified below. The reductions of
\(\zeta\) at all the primes over q are the D primitive
\(2D\)-th roots in \(\mathbb F_q\), a coset Y of
\(H=\mu_D\). This follows from the squarefree split
factorization of \(X^D+1\) and the integral basis of K.

A factorization over K would split the monic normalization
either as \(1+3\) or as \(2+2\). Its monic factors are
integral at every place above q, since their roots are
integral there. Thus the **same degree split** would
exist over \(\mathbb F_q\) for every \(G(T)-sx\), \(x\in Y\).
Write \(M(x)\) for its number of distinct field roots,
\(\Delta(x)\) for its discriminant, and \(\chi\) for the
quadratic character extended by zero.

The discriminant is cubic in x. By the resultant with
\(G'\), its zeros over an algebraic closure are the critical
values, each counted with the total multiplicity of the
derivative roots above it. The characteristic is greater
than four. Two distinct critical points over the same
value would force that fiber to have two double roots,
so P would be a constant plus a scalar times a squared
quadratic. A triple derivative root also gives an even
quartic about its center. Both contradict \(J\ne0\bmod q\).
For the same reason P has at least one simple root over
the algebraic closure. Otherwise its root multiplicities
would be \(2+2\) or 4.

If the derivative has three distinct roots, their critical
values are distinct and at least two are nonzero. With a
double and a simple derivative root there is just one simple
critical value. First suppose there exists a **nonzero simple**
critical value y. The fiber there has one double root and
two distinct simple roots. In particular \(\Delta(P(T))\)
has a simple root at a point where \(P(T)\ne0\).

## Discriminants weighted by fiber size

Use the multiplicative Weil bound in the
[split-prime proof](gfn_discovery_grid_signal.md#rational-map-result).
For a character of order l and a polynomial with w distinct
geometric roots, a complete sum has magnitude at most
\((w-1)\sqrt q\) if the polynomial is not a scalar times
an l-th power. For \(Y=y_0H\), expand
\[
 \mathbf 1_Y(z)=\frac1h\sum_{\psi|_H=1}\psi(z/y_0),
 \qquad h=(q-1)/D.
\]
All h characters, including the trivial one, take value zero
at zero. Count preimages via this identity and put
\[
 U=\sum_{x\in Y}M(x),\quad
 V=\sum_{x\in Y}M(x)\chi(\Delta(x)),\quad
 Z=\sum_{x\in Y}\chi(\Delta(x)).
\]

* For U, sum the indicator of \(P(t)\) over t. A simple
  root of P gives a \(3\sqrt q\) bound on every nontrivial
  term. The principal term before averaging is between
  \(q-4\) and q. Thus \(|U-D|\le3\sqrt q\). This bound
  also applies in the exceptional case below.
* For Z, write each nontrivial indicator character as
  \(\rho^i\) for a generating character \(\rho\).
  The complete sum uses \(X^i\Delta(X)^{(q-1)/2}\).
  Its nonzero simple discriminant root prevents a
  \((q-1)\)-st power and it has at most four distinct
  roots, even if zero is also a discriminant root.
  For the principal term delete zero at a cost of at
  most one, giving \(2\sqrt q+1\). Thus
  \(|Z|\le3\sqrt q\).
* Sum V instead over t, projecting \(P(t)\) onto Y.
  The corresponding polynomial is
  \(P(T)^i\Delta(P(T))^{(q-1)/2}\). It has at most
  \(4+12\) distinct roots and the simple preimage of y
  established above again supplies a nontrivial multiplicity.
  For the principal term delete at most four roots of P,
  giving \(11\sqrt q+4\). Consequently \(|V|\le15\sqrt q\).

On a separable fiber the quadratic character of the
discriminant is the sign of Frobenius, by its action on
the Vandermonde product. The only odd permutations on four
roots are a four-cycle and a transposition. A reducible
quartic excludes the four-cycle. Thus every negative sign
would require exactly two field roots. At most three
discriminants vanish, so the number of negative signs is
at least \((D-3-3\sqrt q)/2\). Each contributes four to
\(U-V\), and the other terms contribute nonnegatively.
This requires
\[
 2D-6-6\sqrt q\ \le\ U-V\ \le\ D+18\sqrt q,
\]
which contradicts the chosen field size.

## The remaining simple critical value is zero

Here \(G'\) has a double root and a simple root, both rational
over the field since their multiplicities differ. Change the
variable affinely to place them at 0 and 3 respectively.
Integrating the derivative and using the zero value at 3 gives
\[
 P(t)=\kappa f(t),\qquad
 f(t)=t^3(t-4)+27=(t-3)^2(t^2+2t+3)
\]
with \(\kappa\ne0\). The discriminant is a nonzero constant
times \(x(x-27\kappa)^2\). Since H consists of squares in
the field, the character is constant on all regular points
of Y. There is at most one exceptional point in Y.

### Ordered pairs

Write \(S=\sum_{x\in Y}M(x)(M(x)-1)\). For two distinct
arguments u and v with \(f(u)=f(v)\), first assume \(u\ne0\)
and set \(r=v/u\). Canceling \(1-r\) gives
\[
 u=N(r)/Q(r),\qquad N=4(1+r+r^2),\quad Q=1+r+r^2+r^3 .
\]
The numerator and denominator are coprime. Conversely every
r with \(Q\ne0,\ N\ne0,\ r\ne1\) gives such an ordered pair.
At \(r=1\) the image is zero, outside Y. At most two positions
with \(N=0\) must be deleted. Add the missing pair
\((u,v)=(0,4)\) when \(27\kappa\in Y\). Thus S differs by
at most three from the number of r off the poles with
\[
 \kappa f(N/Q)=\kappa L/Q^4\in Y,\qquad
 L=N^4-4N^3Q+27Q^4.
\]

The numerator L has degree 12 and is coprime to Q. It has a
simple root. Indeed take the two distinct simple roots
\(s_1,s_2\) of f over the algebraic closure. Neither is zero.
At \(r=s_2/s_1\), the parametrization gives \(u=s_1,v=s_2\).
Differentiation of \(f(u)=f(ru)\) gives
\[
 [f'(u)-rf'(v)]u'=u f'(v)\ne0.
\]
Thus \(u'\ne0\) and \(f(u)\) has a simple zero there.

Under the coset projection a nontrivial character of order
l can use the polynomial \(\kappa L Q^{4(l-1)}\), which
vanishes at every pole and agrees in character elsewhere.
The simple root and at most 15 distinct roots give the
bound \(14\sqrt q\). The principal term is between \(q-15\)
and q before averaging, absorbing its error from \(q-1\)
in the same bound. Therefore
\[
 |S-D|\le14\sqrt q+3.
\]

### Excluding both splits

For a \(1+3\) split, every \(M(x)\ge1\), so
\(S\le4(U-D)\le12\sqrt q\), a contradiction. For a
\(2+2\) split with negative regular signs, at least \(D-1\)
points give two roots each, contradicting the U bound.
With positive regular signs the two quadratics must split
together or both be irreducible. Thus \(M=4\) or 0 on those
points, giving \(M(M-1)=3M\). The single possible exception
costs at most four since \(M(4-M)\le4\). This requires
\[
 3D-9\sqrt q-4\le3U-4\le S\le D+14\sqrt q+3,
\]
again impossible. This completes the noncentered cases.

## Height certificate and replay

For \(H_0=2^{159}\),
\(0<|asJ|\le13H_0^5<2^{799}\). Use the [progression
sieve](structure.py) to remove all multiples of odd primes
up to the square root of the bound
\(\lfloor((D-6)^2-1)/676\rfloor\). Each selected prime also
has a half-power witness of −1. Its odd cofactor in \(q-1\)
is smaller than the two-part. Stop when the product of
distinct primes exceeds \(2^{799}\), ensuring that at least
one prime avoids \(asJ\) for every allowed nonzero J.

| Level | Primes | Least | Greatest | Product bits |
| ---: | ---: | ---: | ---: | ---: |
| 21 | 28 | 104,857,601 | 1,321,205,761 | 813 |
| 23 | 26 | 167,772,161 | 4,630,511,617 | 806 |

SHA-256 of each increasing list, formatted as decimal q,
space, least witness at least two and newline, in table order

~~~text
5e14442c6cfc64d67a1b49c572fcca7d4b767b700ba08e9e4b3f2a4c507e774e
cc64b8a7715cc230ee242579199c73013da40cafcf545302d032cc5c05c65264
~~~

The [driver](gfn_discovery_grid_quartic.py) compared 307,250
fibers. In the two exhaustive fields it multiplied every pair
of monic quadratics with opposite linear coefficients and
compared the resulting set against 43,698 fibers. The remaining
fields use the necessary sign patterns on regular fibers.
Of 7,142 panels, 466 were centered, 6,636 used the weighted
argument and 40 used ordered pairs. The weighted set included
376 with a discriminant root at zero. Among noncentered panels,
892 had a root at every point and 280 admitted quadratic pairs
at every point. All occurred outside the sufficient bound.
The six sufficient noncentered panels failed both conditions.

An independent trial-division and witness search matched
both prime inventories. A separate histogram replay covered
68,116 field values and 68,056 ordered pairs across 18 primes.
Of 4,884 cosets, 2,233 allowed full root coverage and 1,309
met the quadratic-pair pattern. Neither pattern held on the two
sufficient cosets at \(q=65537,\ D=32768\). The independent
review checked the character multiplicities, centered norm
descent and all inequalities.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_grid_quartic.py
~~~

M4 driver .45 CPU / .47 elapsed seconds, peak RSS 35,209,216
bytes. The independent check used .28 CPU / .33 elapsed
seconds at 27,672,576 bytes peak. Combined .73 CPU / .80
summed elapsed seconds, with no GPU or cloud runs.

## Consequence for the search

These identities eliminate zero of the 4,301,440 measured
five-factor survivors through 32 bits and zero of the
3,129,803 measured shift-four survivors through 46 bits,
including every subset selected by later screens. No statistical
test, training or inference is needed. Giving discovery and
evaluation of the templates zero cost yields 0% saving, 1×.
Keep the [full matched campaign](gfn_discovery_survival.md#joint-support-and-revised-50-price)
at 112,524.691365 / 113,642.000729 T4-years for the nominal /
.99-density assumptions, including generation, screening,
tests, retries, recovery, proof, independent replay and audit.

Individual values can have divisors even though the polynomial
is irreducible. A fifth-degree extension would need to handle
a reducible permutation with a 2-cycle and a 3-cycle, which
has negative sign and zero fixed points. The quartic weighted
inequality does not extend directly to that pattern.
