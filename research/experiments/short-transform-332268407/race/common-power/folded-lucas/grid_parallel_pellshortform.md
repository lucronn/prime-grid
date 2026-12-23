# One elliptic abscissa for each surviving ternary label

A supplied integer certifies primality at any position left by the
[ternary screen](grid_parallel_pelltransfer.md) with **166,096,472 to
233,205,320 modular products** plus an endpoint comparison. Only the
abscissa is needed. The verifier uses no inversions, extraction of
roots or gcds. The full projection that produces an abscissa costs
more than a direct primality test. **8,796 direct guesses on 30 reduced
primes all failed** to bypass projection.
[Replay](grid_parallel_pellshortform.py)

## Certificate

Take \(s=4\bmod24,\ s\ge4,\ j\ge4,\ j\ne2\bmod4\) and
\(N=1+2^s3^j\). The target has \(s=332192932\), with first and last
open positions 9 and 67,108,856. Put
\[
 b=s/2,\quad k=(s+4)/8,\qquad
 m=\lfloor J/4\rfloor+1+[J=3\bmod4].
\]

| Parameter | Odd j | \(4\mid j\) |
|---|---|---|
| \(J\) | j | \(j/2\) |
| Curve E | \(y^2=x^3+1\) | \(y^2=x^3-x\) |
| Ring | \(\mathbb Z[\omega],\ \omega^2+\omega+1=0\) | \(\mathbb Z[i]\) |
| \(\gamma\) | \(\delta=1+2\omega=\sqrt{-3}\) | 3 |
| Unit u | \((-1)^{(j-1)/2}\) | i |

Start at the supplied \((X:Z)=(x:1)\bmod N\). Apply \(k-1\)
doublings and \(m-1\) steps of \([\gamma]\). At the endpoint require
\[
\begin{array}{ll}
 X^3=8Z^3\bmod N & (j\text{ odd}),\\
 (2(X^4+Z^4)-(X+Z)^4)(2(X^4+Z^4)-(X-Z)^4)=0\bmod N &(4\mid j).
\end{array}
\]

For odd j use the following four-product updates.

* Double with \(A=X(X-2Z),\ B=Z(X+Z)\), returning
  \((A(A+4B):4B(A+B))\).
* Apply \([\delta]\) with \(C=3X^2 Z\), returning
  \((-(X-2Z)^2(X+Z)-C:C)\). Indeed
  \([\delta]=[\omega]-[\omega^2]\) with
  \([\omega](x,y)=(\omega x,y)\), giving
  \(x([\delta]P)=-(x^3+4)/(3x^2)\).

For even j use the [four-product doubling](grid_reuse_construct.md#arithmetic-and-cost)
and the eight-product tripling
\[
 A=X^2,\quad B=Z^2,\quad R=(A-B)(A+B),\quad Q=A(A-3B),\qquad
 (X':Z')=(X(3R-2Q)^2:Z(R+2Q)^2).
\]
Here \(3R-2Q=A^2+6AB-3B^2,\ R+2Q=3A^2-6AB-B^2\)
as in the tripling formula. None of these projective maps has a
common numerator and denominator zero in characteristic greater
than three. An endpoint at infinity fails the comparison.

## What the endpoint proves

Every prime \(p\mid N\) exceeds three. Write
\[
 \alpha=1+u2^b\gamma^J,\quad \mathrm{Norm}(\alpha)=N,\qquad
 D=2^k\gamma^m .
\]
Such p splits in the indicated ring since the image of
\(\sqrt{-3}\) or i is given by setting \(\alpha=0\bmod p\).
Choose this orientation of the complex multiplication action. At p
lift the initial x to either point P on E over the algebraic closure.
Frobenius acts on P by a sign, since x is rational over the prime field.

Let \(T=[D/(2\gamma)]P\) be the endpoint. For odd j its abscissa
satisfies \(x(T)^3=8\) precisely when \([2]T\) is nonzero in
\(E[\delta]\) and \([\delta]T\) is nonzero in \(E[2]\). The two
nonzero \(\delta\)-torsion points have abscissa zero. Doubling gives
zero at \(x=0\) and \(x^3=8\), with \(x=0\) excluded by the other
condition. Two is inert in this ring.

For even j, \(T-(1,0)\) has abscissa \((x+1)/(x-1)\), and
\(T-(-1,0)\) has abscissa \((1-x)/(1+x)\). Substituting into the
three-division polynomial \(3z^4-6z^2-1\) gives exactly the two
factors of the comparison up to nonzero scalar and denominator.
The excluded \(x=\pm1\) cannot pass. Thus \([3]T=(\pm1,0)\)
and \([2]T\) has exact order three. Three is inert, and the two
displayed order-two points generate \(E[2]\) as a Gaussian module
since i interchanges them.

Consequently the annihilator ideal of T is \((2\gamma)\) in either
case. That of P is \((D)\), since \([D]P=0\) and reducing either
prime-ideal exponent in D would reduce the corresponding exponent
in the annihilator of T. In the Gaussian case two is ramified and the
condition \([3]T=(\pm1,0)\) retains both powers of \(1+i\).

The prime ideal over p dividing \(\alpha\) is principal since the
two rings are Euclidean. Its generator has degree p as an endomorphism
by conjugation and the dual, and differential zero by the chosen
orientation. It is p-Frobenius followed by an automorphism fixing
the origin, one of the ring units. Choose the associate \(\pi\)
equal to Frobenius. Since \(\pi(P)=\pm P\), one of \(\pm\pi\) is
1 modulo D. It divides \(\alpha\). The descent below proves this is
impossible for \(p<N\). Even a single prime divisor passing forces
\(N=p\).

## A descent allowing H to divide D

Set
\[
 H=u^{-1}2^{4k-b}\gamma^{4m-J},\qquad h=|H|,\qquad
 \alpha=1+D^4/H .
\]
Here \(4k-b=2\), and \(4m-J\) is 3 or 5 in the odd case and 2 or 4
in the even case. Hence \(h>16,\ H\mid D^2\), and every prime
of D divides H. Also \(-H\) is nonsquare, by the odd valuation
at \(\delta\) or the Gaussian unit i times a square. Unlike the
[earlier descent](grid_parallel_sqconstruct.md#gaussian-divisor-exclusion-by-descent),
the original D can be a multiple of H.

Suppose \(\alpha=(1+DX)(1+DY)\) with both factors nonunits.
Then \(X+Y=tD,\ XY+t=D^2/H\) for a ring element t.
The case \(t=0\) would give \(-H=(D/X)^2\).
For fixed nonzero t use the two root exchanges
\[
 X^2-tDX+D^2/H=t,\qquad
 X'=tD-X,\quad D'=HtX-D.
\]
These preserve integrality and \(H\mid D^2\). With both coordinates
nonzero, put \(v=|D|/\sqrt h,\ w=|X|\), both at least one.
If \(w\ge v\) and \(|X'|\ge w\), then
\[
 |t|\sqrt h\,wv/2\le|XX'|\le v^2+|t|\le wv(1+|t|),
\]
impossible since \(\sqrt h>4\). If \(v\ge w\) and \(|D'|\ge |D|\),
the same contradiction follows from
\(|DD'|/h\le w^2+|t|\). Thus the sum of the two squared magnitudes
strictly decreases until one coordinate is zero.

If this ends at \((0,D_0)\), reverse the exchanges. Both coordinates
remain multiples of \(D_0\), and \(D/D_0=\pm1\bmod H\). At the
original pair every prime of D divides H, so this quotient is a unit.
The D-coordinate could never have decreased. Only a single X
exchange was possible, making the original \(Y=0\), a contradiction.

Suppose instead this ends at \((a,0)\), where \(t=a^2\).
Reversing, the first D-coordinate is \(D_1=Ha^3\). Since the
exchanges are involutions, they must alternate. The successive
D-coordinates obey
\[
 D_{n+1}=(Ha^4-2)D_n-D_{n-1},\qquad D_0=0.
\]
Put \(z=Ha^4\) and \(C_n=(-1)^{n-1}D_n/D_1\). The recurrence gives
\[
 C_n=\sum_{r=0}^{n-1}(-z)^r {n+r\choose 2r+1}.
\]
At every prime above 2 or 3 normalize the valuation by
\(v_\ell(\ell)=1\). Then \(v_2(z)\ge2,\ v_3(z)\ge3/2\).
For \(r\ge1\), the numerator in the binomial product includes n,
while \(v_2((2r+1)!)\le2r-1,\ v_3((2r+1)!)\le r\).
Thus each later term has valuation strictly above \(v_\ell(n)\).
It follows that \(v_\ell(C_n)=v_\ell(n)\).
If \(D_n\) were the original D, all primes of \(C_n\) would lie
over 2 or 3, so \(C_n\mid n\). Yet \(|2-z|>14\) gives
\(|C_n|>n\) for \(n\ge2\) by the recurrence. Finally \(D=D_1\)
would make \(D/H\) a cube, impossible since
\(v_2(D/H)=b-3k\) is 2 modulo 3 and the ramification index at two
is at most two. This excludes both endpoints.

## Availability, cost and reduced checks

At prime N, \([\alpha]\) is Frobenius times a unit by the same
differential argument. For odd j both fix the full rational 2-torsion
and \((0,1)\), and only the identity unit does both. For even j
both fix \((i,1-i)\), a rational point of order four which only
the identity unit fixes. Thus
\(E(\mathbb F_N)=E[\alpha-1]\).
The torsion for a ring element dividing \(\alpha-1\) is a free
rank-one module over the quotient ring. Equivalently, the kernel
of each prime-ideal power has size its norm by separability, giving
the same generator count by removing each proper primary subgroup.

Write \(d=\mathrm{Norm}(D)\). Full generators of \(E[D]\) have
fraction \((1-1/4)(1-1/3)=1/2\) for odd j or
\((1-1/2)(1-1/9)=4/9\) for even j. Each abscissa pairs two signs.
No other abscissas pass, since Frobenius cannot act as minus one
on an exact D generator. The short verifier thus accepts exactly
\(d/4\) or \(2d/9\) supplied residues. Since \(d\le18(N-1)^{1/4}\),
uniform guessing succeeds with probability below \(2^{-249144696}\)
even conditional on a prime target.

Projecting a seed by \([2^{b-k}\gamma^{J-m}]\) instead produces a
valid certificate for exactly \((N-1)/4\) or \(2(N-1)/9\) seeds.
A seed surviving projection must lift to a rational point since
Frobenius minus the identity kills the projected point and a
negative sign would contradict its order. For rational points the
projection retains the required components precisely at generators
of \(E[\alpha-1]\). A failed projection can miss a prime.

| j | Verify products | Produce products | Both |
|---:|---:|---:|---:|
| 9 | 166,096,472 | 498,289,420 | 664,385,892 |
| 305 | 166,096,768 | 498,290,308 | 664,387,076 |
| 67,108,856 | 233,205,320 | 699,615,956 | 932,821,276 |

Counts include squares, excluding small coefficients, endpoint
comparisons and producer normalization. Production plus verification
takes more products than the [direct test](grid_parallel_pellprimitive.md).

The replay exhausted all abscissas at \(s=4,\ j=4,5,7,8\). At the
primes 1,297 and 3,889 it found 8 and 9 short certificates and
288 and 972 successful projected seeds. The two composites had
zero of each. At \(s=28,52,\ldots,412,\ 4\le j\le s/2\) it checked
459 even and 901 odd labels against FLINT. All 11 even and 19 odd
prime labels received a certificate from a seed at most 14. An
independent affine calculation checked every projection and both
order components. Removing either component failed all 60 controls.
One projection and four fixed abscissas failed on all 1,330 composites.

The 8,796 direct guesses on those primes used pairwise sums,
differences, products and defined ratios of small constants, the
four powers in the split and the visible square root of minus three
or minus one. None produced an accepting abscissa. These finite
checks and the exact uniform probability leave open a different
nonuniform construction.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellshortform.py
~~~
