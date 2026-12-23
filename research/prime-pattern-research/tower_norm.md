# Constructing the input as a cyclotomic norm

## Protocol · 2026-12-16

For the [plus interval](digit_sieve.md), write \(D=2^m\),
\(m=166096404\), \(N=kD+1\) with odd \(D/2<k<D\).
Consider \(K_s=\mathbb Q(\zeta_{2^s})\) and its maximal real
subfield \(K_s^+\). Test whether an element of absolute norm
\(N\) at \(s=m\) proves primality, including fractional
elements and any exceptional low-order divisors. A generator
with cheap norm evaluation could produce a proof directly.
Check the converse and what would be required to realize it.

* Try the complex field first. Compare the seventh power
  with Frobenius at seven, applied to the ratio to complex
  conjugation. Seek an explicit obstruction through every
  \(s\ge32\) and quantify the cost in denominator ideals for
  fractions. Test whether corresponding constructions by
  positive sums in the real field evade the obstruction.
* In the real field allow integer polynomials in \(\zeta\)
  of arbitrary height, with flexible shifts, odd dilations
  and unit factors. Test whether a linear form in logarithms
  precludes the target norm at every degree through \(2^{40}\)
  for \(s\ge256\). Seek a stronger result for widely separated
  clusters of exponents and quotients, especially when two
  individually large norms might cancel. Check the coefficient
  field, irreducible factors, common polynomial factors,
  content ideals and all exceptional primes. Require explicit
  constants and an independent mathematical review.
* Use the small controls \(s=m=6,7,8\) with
  \(C_j=\zeta^j+\zeta^{-j}\). Exhaust
  \(a+C_1+bC_j\), \(a\in\{-3,-1,1,3\}\),
  \(b\in\{-2,-1,1,2\}\), \(2\le j<D/4\). Deduplicate absolute
  real norms and compare the in-range results with all odd
  multipliers, trial division through 17, extension through
  97, exact labels, Proth tests and independent verification.
  Verify the norms by a second implementation over splitting
  primes whose product exceeds the full reconstruction bound.
  These are fixed arithmetic controls, with no positive
  extrapolation from small sizes.
* Check the local dimension and resultant inequalities on
  small polynomial quotients, including common prime divisors,
  imprimitive coefficients, inseparable reductions and
  nonintegral values. Exercise the prime-ideal order argument
  on every small input using its actual factorization.
  Reject an identity on any discrepancy. Keep the earlier
  confirmation sets unused.

The comparator at target scale uses the entire TF26 pool,
the same density model and cost assumptions as in
[the class-number study](regulator.md). Charge all generator
attempts, repeated values, rejected widths and proof replays.
Norm magnitude alone is insufficient for a bit-cost lower
bound on an implicit representation.

## What a norm would certify

An absolute field norm here is the absolute value of the norm
to the rationals. For either \(K_m\) or \(K_m^+\), **being an
absolute norm of a field element is equivalent to primality**
on this interval.

For each odd prime \(q\mid N\), the residue degree \(f_q\)
divides \(v_q(N)\). Indeed all the primes above \(q\) have
that degree and their ideal exponents sum with that multiplier,
even for fractions. The degrees are orders of \(q\bmod D\)
in the full group or its quotient by \(\{\pm1\}\).
Thus each \(q^{v_q(N)}\equiv\pm1\bmod D\) and is at least
\(D-1\). Two distinct prime powers of this type have product
at least \((D-1)(D+1)>N\). The [power argument](quadratic.md)
excludes proper powers.

Conversely a prime \(N\) splits completely. Both class groups
have odd order. One proof uses the ambiguous class number
formula in each quadratic step from \(\mathbb Q\) in the real
tower and from \(\mathbb Q(i)\) in the complex tower. There
is one ramified finite prime, the unique one over two, and
no new infinite ramification. Thus the fixed class group has
order equal to the preceding class number divided by a unit
index. It is odd by induction, starting at one. Nonfixed
classes occur in pairs. Now the class of a prime ideal
\(\mathfrak p\) over \(N\) has odd order \(r\), so
\(\mathfrak p^r=(\theta)\). With \(a[K:\mathbb Q]+br=1\)
the element \(N^a\theta^b\) has absolute norm \(N\).
This uses a principal ideal power whose generator still has
to be found.

An ideal alone can have a much shorter description. Put
\(T_2(X)=X^2-2,\ T_{2u}=T_2\circ T_u,\ T_1(X)=X\).
Then \(T_{D/4}\) is the minimal polynomial of
\(\zeta_D+\zeta_D^{-1}\). A root \(x\bmod N\) presents an
ideal of norm \(N\) by evaluation at \(x\), hence proves
primality by the same valuation argument. For \(u=a^k\bmod N\)
a unit and \(x=u+u^{-1}\), that root test reads
\[
 u^{D/4}+u^{-D/4}=0\bmod N
 \quad\Longleftrightarrow\quad a^{(N-1)/2}=-1\bmod N .
\]
This initialization recovers the usual Proth test. Uniform
random \(x\) on a prime succeeds only \(D/(4N)\) of the time.

## The complex field needs large denominators

Write \(d=2^{s-1}\), \(c\) for complex conjugation,
\(\sigma\) for seventh-power Frobenius on the field, and
\(\mathcal N\) for ideal norm. For any element \(z\) with
absolute value one in every embedding, let \(\mathfrak b\)
be its reduced denominator ideal. If \(z\) is not torsion,
\(\sigma z-z^7\ne0\) by iterating the automorphism. Moreover
\[
 (\sigma z-z^7)\,\sigma\mathfrak b\,\mathfrak b^7
 \ \subseteq\ (7)
\]
as ideals. At a prime over seven, \(\sigma\) fixes the prime.
For an integral local value use Frobenius, and at valuation
\(-u<0\) clearing denominators leaves valuation at least
\(8u-7u=u\). Seven is unramified. At other primes the
clearing gives integrality. Every conjugate difference has
magnitude at most two, so
\(\log_2\mathcal N\mathfrak b\ge d\log_2(7/2)/8\).

Suppose \(|\operatorname{Norm}_{K_s}\alpha|=N\). For
\(z=\alpha/(c\alpha)\), torsion would make the ideal of
\(\alpha\) conjugation-invariant. Every odd prime with odd
norm exponent splits completely since all residue degrees
are powers of two. Conjugation pairs its primes freely,
forcing even total exponent, impossible since \(N\) is
nonsquare. If \(B\) is the norm of the reduced denominator
ideal of \(\alpha\), its numerator has norm \(NB\). The
denominator of \(z\) has norm at most \(NB^2\), giving
\[
 \log_2 B\ge d\log_2(7/2)/16-\tfrac12\log_2 N .
\]
At \(s=32\) this already exceeds 76 million. Thus **the
integral complex construction has zero supply** for \(s\ge32\).

There is a restriction on which denominators help. Write
\(\tau\zeta=-\zeta\), and use \(z/(\tau z)\) in the same
bound. It cannot be torsion. At a completely split prime
with odd total exponent the group generated by \(c,\tau\)
has free four-element orbits. Vanishing of the divisor of
\(z/(\tau z)\) would equate two pair sums of exponents on
each orbit, forcing an even total. Primes fixed by either
automorphism disappear from this divisor. At an odd rational
prime, an order at least four modulo \(2^s\) puts \(\tau\)
in the decomposition group, since the only nonidentity
involution that is a square is \(1+2^{s-1}\) for \(s\ge4\).
The classes \(-1\) and \(1+2^{s-1}\) also disappear.
Only \(1\) and \(2^{s-1}-1\bmod 2^s\) can contribute.
The prime over two is fixed.

For \(B_*\) the denominator norm supported on these two
classes, the new denominator has norm at most
\((NB_*^2)^2\). Hence
\(\log_2 B_*\ge d\log_2(7/2)/32-\tfrac12\log_2 N\),
positive for \(s\ge33\). At \(s=m\) a rational clearing
denominator has a prime factor at least \(3D/2-1\).
Indeed \(D/2-1\) is composite since \(11\mid m-1\), and
\(D+1\) is composite since \(3\mid m\).

### Consequences for real constructions

For \(\alpha=\sum_i\beta_i\) with at least two nonzero
totally positive algebraic integers of real degree field
\(r=2^{s-2}\), generalized Hölder gives
\[
 |\operatorname{Norm}\alpha|^{1/r}
 \ge \sum_i|\operatorname{Norm}\beta_i|^{1/r}\ge2.
\]
This is already too large at \(s\ge32\). In particular
any sum of terms \(F_i\bar F_i\) with integral \(F_i\)
in the complex field fails. With only one nonzero term the
complex norm bound applies. This also excludes determinants
of integral Gram matrices \(A^*A\), by Cauchy–Binet, even
up to a real unit. A different restriction holds for
arbitrary signs. If the odd ideal of a real element is fixed
by a nonidentity automorphism, its odd norm part is a square.
The automorphism group is cyclic of power-of-two order,
so the ideal is fixed by its involution. Odd primes in
the last quadratic step either pair or are inert. For
instance \(1+u\), with \(u\) a unit of relative norm one,
is carried to \((1+u)/u\) by this involution and cannot work.

## Quotients with clustered exponents

**Statement.** Put \(K=K_s\), \(1\le b<s\),
\(\xi=\zeta_{2^s}^{\,n}\), \(n=2^{s-b}\), \(E=\mathbb Q(\xi)\)
of degree \(e=2^{b-1}\). Then \(K/E\) has degree \(n\).
Take arbitrary \(F,G\in E[X]\) of degrees at most \(t\ge1\)
and \(\alpha=F(\zeta)/G(\zeta)\) with \(\zeta=\zeta_{2^s}\).
Let \(T=et,\ w=1+\log T\), using natural logs. Suppose
\[
 n\ \ge\ 2^{54}T^3w^5 .
\]
If \(\alpha\) has absolute field norm \(N\) or \(N^2\),
the log norm of its reduced denominator ideal **just at
primes of residue degree at most \(t\) over \(E\)** is at
least \(n/(32w^3)\). This excludes all integral outputs,
including an integral real element of absolute real norm
\(N\), which gives norm \(N^2\) in \(K\).

Each polynomial may use all the exponents from 0 through
\(t\) modulo \(n\), hence up to \(2^b\) widely separated
clusters on the full circle. Independent rotations of the
numerator and denominator, a common odd dilation and arbitrary
unit factors preserve the conclusion. There is no bound on
the heights of their coefficients. The choices may depend
on the input.

* At \(s=200,\ b=1\) this already covers degree \(2^{40}\).
  At \(s=m,\ b=1\) it covers degree \(2^{55365406}\).
  At \(s=m,\ b=23000000\) it covers \(2^{23000000}\)
  clusters each with offsets from 0 through \(2^{23000000}\).
* For an odd rational denominator prime \(q\) in the
  restricted set, \(\operatorname{ord}_{2^s}(q)\le T\).
  If that order is \(2^a\), the two-adic valuation of
  \(q^{2^a}-1\) for \(a\ge1\) is
  \(v_2(q-1)+v_2(q+1)+a-1\). One of the first two
  valuations is one. In particular \(q\ge2^{s-1}/T-1\).
  At two the unique prime has valuation zero because the
  absolute norm is odd. The size of an ideal norm can
  exceed the description length of a clearing integer.

### Individual norm estimates

Cancel common polynomial factors over \(E\). For a nonzero
polynomial \(F\), let \(\mathfrak c_F\) be the fractional
ideal generated by its coefficients, and define
\[
 H_F(X)=\frac{\prod_{\eta}F^\eta(X)}{\mathcal N\mathfrak c_F},
 \qquad
 A_F=(F(\zeta))(\mathfrak c_F\mathcal O_K)^{-1},
 \qquad u_F=\log\mathcal N A_F .
\]
Here \(\eta\) ranges over embeddings of \(E\), also denoting
the image of \(\xi\). Locally, dividing out the content gives
integral coefficients with some unit coefficient. Products
of primitive polynomials stay primitive by reduction to the
residue field. Thus \(H_F\) is primitive integral, as the
product of the conjugate content ideals is generated by
\(\mathcal N\mathfrak c_F\). The ideal \(A_F\) is integral.

Let \(M_F\) be the natural log of the Mahler measure of
\(H_F\), namely the log absolute leading coefficient plus
the sum of \(\log\max(1,|\beta|)\) over its roots. If
\(M_F>0\), then \(M_F\ge1/(2w^3)\). For a nonzero
nontorsion root of degree \(v\ge2\), the log measure of
its minimal polynomial exceeds \(2/\log^3(3v)\), with
\(v\le T\). A rational nontorsion root gives at least
\(\log2\). Use multiplicativity and Kronecker's theorem.
[Voutier, Corollary 2](https://arxiv.org/abs/1211.3110).

If \(M_F=0\), \(H_F\) consists of a sign, powers of \(X\)
and cyclotomic factors. Its degree is at most \(T<2^{s-1}\).
No odd prime ideal can divide \(H_F(\zeta)\), since \(\zeta\)
retains order \(2^s\) in odd characteristic. Any cyclotomic
factor vanishing there must have index divisible by \(2^s\),
hence degree at least \(2^{s-1}\). The ideal \(A_F\) divides
\((H_F(\zeta))\) by the product formula above, so
\(\mathcal N A_F\) is a power of two in this case.

For \(M_F>0\), taking relative norms against \(X^n-\eta\)
gives
\[
 u_F=nM_F+\sum_{\eta}\sum_{F^\eta(\beta)=0}
 \log\frac{|\beta^n-\eta|}{\max(1,|\beta|)^n}.
\]
Zero roots cost zero. Otherwise the term is
\(\log|1-\beta_*^n\eta^{\pm1}|\) with \(\beta_*\) equal
to \(\beta\) or its inverse and \(|\beta_*|\le1\).
It is finite since \(t<n\) and every root of \(X^n-\eta\)
has degree \(n\) over \(E\).

For the field generated by \(\eta,\beta\) of degree
\(v\le T\), \(v h(\beta)\le M_F\) with \(h\) the absolute
logarithmic height. Indeed the embeddings fixing \(\beta\)
restrict to distinct embeddings of \(E\), giving at least
that many copies of its minimal polynomial in \(H_F\).
Also \(|\log\beta_*|\le M_F+\pi\) for the principal log,
using invariance of height under inversion.

Apply the complex form of Matveev's bound to two numbers
\(\beta_*,\eta^{\pm1}\), exponents \(n,1\), modified heights
\(M_F+4,4\). Each term exceeds
\[
 -2^{42}T^2(1+\log T)(1+\log(2n))(M_F+4)
\]
since \(12\cdot30^6\cdot3^{5.5}<2^{42}\).
[Bugeaud, Mignotte and Siksek, Theorem 9.4](https://arxiv.org/abs/math/0403046).

There are at most \(T\) terms. Use \(1+4/M_F\le9w^3\).
At \(n_0=2^{54}T^3w^5\), \(1+\log(2n_0)\le40w\),
and \((1+\log(2n))/n\) decreases from there. Thus the
relative loss against \(nM_F\) is below
\(360/2^{12}<1/8\). In both cases we have
\[
 u_F\ge nM_F/2.
\]
The identical argument applies to \(G\).

### Why cancellation is limited

Let \(B\) denote the log norm of the denominator restricted
to the low relative degrees in the statement. Suppose
\(B<n/(32w^3)\). Write \(L=\log|\operatorname{Norm}\alpha|\),
so \(0<L<4m\log2\). Locally at a prime \(\mathfrak p\)
of \(E\), divide out the two contents separately with a
uniformizer, obtaining \(F_0,G_0\). Write \(\delta\) for
the difference of their original content valuations,
numerator minus denominator.

The local integer algebra has basis \(1,\zeta,\ldots,\zeta^{n-1}\)
and reduction \(k[X]/(X^n-\bar\xi)\) over the residue field
\(k\). This follows from \(\mathcal O_K=\mathbb Z[\zeta]\)
and the relative degree. At relative residue degree greater
than \(t\), neither primitive value can vanish modulo a
prime over \(\mathfrak p\). This condition is common to
every prime over the same rational prime \(q\) since the
extensions are Galois. There the exponent in the absolute
norm of \(\alpha\) is \(n\) times the residue-degree-weighted
sum of the \(\delta\)'s in \(E\). It must be zero since
\(n>4m\). Individual content differences may still occur.
Consequently the log norm of the numerator at low relative
degrees equals \(B+L\).

At any base prime the quotient of the reduction by \(G_0\)
has dimension at most \(t\), by the degree of
\(\gcd(\bar G_0,X^n-\bar\xi)\). Equivalently,
\[
 \sum_{\mathfrak P\mid\mathfrak p}
   f_{\mathfrak P}\min(e_{\mathfrak P},v_{\mathfrak P}(G_0(\zeta)))
 \le t ,
\]
using relative ramification indices and residue degrees.
This holds at two as well. If \(\delta>0\), the positive
valuations of \(\alpha\) over \(\mathfrak p\) sum with
residue weights to at least \(n-t\), by subtracting the
displayed sum from \(\sum e_{\mathfrak P}f_{\mathfrak P}=n\).
For \(\delta<0\) interchange \(F,G\) and use the negative
valuations. Either sign at a low relative degree would force
\(B+L\ge(n-t)\log2\), contradicting the assumed cap. Thus
the contents agree there.

Let \(\mathfrak a=A_F+A_G\) be the common ideal divisor.
We now have \(u_F-u_G=L\) and \(u_G=\log\mathcal N\mathfrak a+B\).
In particular \(M_F>0\) since \(\mathcal N A_F\) is divisible
by the odd target. The common divisor cannot absorb the
whole denominator. With \(r=\deg F,\ l=\deg G\), set
\[
 R=\frac{|\operatorname{Norm}_E\operatorname{Res}(F,G)|}
          {(\mathcal N\mathfrak c_F)^l(\mathcal N\mathfrak c_G)^r}.
\]
This is a positive integer by local normalization. At
\(\mathfrak p\), the primitive resultant annihilates the
local quotient by \((F_0(\zeta),G_0(\zeta))\) by Bézout.
This module needs at most \(t\) generators, by the reduction
dimension bound and Nakayama's lemma. Its length is at most
\(t\) times the local valuation of the resultant. This also
holds if a polynomial is constant, when its primitive
version is a local unit. Therefore
\[
 \log\mathcal N\mathfrak a\le t\log R
 \le t^2(M_F+M_G)+et^3\log2 .
\]
The second bound multiplies
\(|x-y|\le2\max(1,|x|)\max(1,|y|)\) over all root pairs,
then includes the leading coefficients and divides out
the content. Finally
\[
 \begin{aligned}
 L &=u_F+u_G-2u_G\\
   &\ge(n/2-2t^2)(M_F+M_G)-2et^3\log2-2B\\
   &> n/(16w^3)-2T^3>4m\log2 .
 \end{aligned}
\]
Here \(n/2-2t^2\ge n/4\), \(M_F\ge1/(2w^3)\) and
\(n/(16w^3)\ge2^{50}T^3\). This contradiction proves the
denominator bound. The proof uses the relative degrees to
allow arbitrary cancellation at all higher-degree primes.

## Controls and price

Run [python3 -B tower_norm.py](tower_norm.py) and
[python3 -B tower_check.py](tower_check.py). For \(a+C_1+bC_j\)
compute the complex norm by repeated relative norms
\(A(X^2)+XB(X^2)\mapsto A(Y)^2-YB(Y)^2\), reducing by
the next negacyclic relation. Its positive square root
is the absolute real norm. Independently take the product
over one embedding per conjugate pair modulo each of eight
trial-proved splitting primes above \(2^{29}\). Their product
exceeds \(2\cdot9^{64}\), so centered CRT reconstructs
the signed integer before comparison.

| \(m\) | Expressions | Distinct absolute norms | Target norms | All primes in interval |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 224 | 86 | 0 | 3 |
| 7 | 480 | 190 | 1 | 9 |
| 8 | 992 | 420 | 0 | 11 |

The two descriptions \(-1+C_1-C_{16}\) and \(1+C_1+C_{16}\)
both gave **13697** for \(m=7\). Here \(C_{16}=\sqrt2\).
Extending that pattern by \(j=D/8\) produces a polynomial
of degree two over \(K_3\) after multiplying by \(\zeta\).
The clustered bound rules it out at target scale. A general
index \(j\) need not fit the cluster hypothesis.

Of 112 raw inputs, 43 survived through 17 and 27 through
97. Both kept all 23 primes. Norm generation retained one,
giving 1.870 times the uniform precision with 4.35% recall.
At these small sizes generating and testing the 1,696
descriptions, including discards, deduplication, the Proth
proof and its replay, took 0.03166 s. The two ordinary
methods took 0.000397 s and 0.000217 s. Independent CRT
reconstruction added 0.03853 s after preparation. Of 1,493
unit bases the 135 zero Chebyshev traces agreed exactly
with the Proth passes. In \(\mathbb Z[X]/(X^4+1)\), all
102 reduction dimensions, 236 coprime polynomial pairs and
708 content changes passed. There were 46 nontrivial common
ideal divisors and 180 nonintegral values.

Independent reviews checked the field norm, the extra
denominator restriction, the explicit height constants,
the clustered coefficients and the local resultant proof.
Apple M4, Python 3.14.6, 0.20 CPU seconds combined, below
21.5 MiB peak RSS. The controls use exact finite populations.
The obstructed generators have zero target supply. The
ordinary TF26 baseline remains 4,972,340 full tests and one
independent replay, about 355,449 T4-years at parity before
overhead. Finding a cheap real norm or ideal description
outside these families is still open.
