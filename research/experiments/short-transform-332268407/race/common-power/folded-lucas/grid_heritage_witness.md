# A six-product signed doubling and a four-product second pass

For the [quartic list](grid_heritage_supply.md) the elliptic method
below prepares a proposed witness in at most **3,666,694 modular
products**. Its two verification passes use **825,899,330 products**
in their doubling loops, down 37.5% from 1,321,438,928 with the
[previous signed formulas](grid_reuse_construct.md#arithmetic-and-cost).
The direct quartic search needs only 332,192,811 squares plus short
corrections. The elliptic method therefore loses on total work.
[Reduced replay](grid_heritage_witness.py)

## Producing the witness

Take \(P=2^s-1\) prime, \(s\ge5,\ t=2^h v,\ h\ge1,\ v>0\)
odd and coprime to three. Require \(4t^2<P\). Put
\[
 D=2^s,\quad F=tP,\quad L=F^2,\quad n=1+L^2 .
\]
At \(s=82589933,\ h=458270\) this covers every multiplier in the
list through \(v<2^{27}\).

If n is prime the curve \(E:y^2=x^3-x\) has
\(E(\mathbf F_n)=E[L]\). Indeed \(i\) acts by
\((x,y)\mapsto(-x,Ly)\). The endomorphism \(1+iL\) has degree n
and differential zero. It is Frobenius times an automorphism. Both
Frobenius and this endomorphism fix \((L,1-L)\), an order-four point
since it doubles to \((0,0)\). Only the identity among the four
automorphisms fixes that point. Thus Frobenius minus one is \(iL\).

Use a seed abscissa \(a=4\) when \(5\nmid v\) and \(a=9\) otherwise.
The values \(a^3-a\) are \(60=4\cdot3\cdot5\) and \(720=144\cdot5\).
For prime n, three is a nonsquare since \(n=5\bmod12\), and five is
a square exactly for \(5\mid v\) since \(n=2\) or \(1\bmod5\).
Thus the seed lifts to E. Without finding the ordinate, take
\(R=(a,1)\) on the isomorphic twist \((a^3-a)y^2=x^3-x\).
Return the abscissa of
\[
                            Q=[t^2]R .
\]
This projects onto \(E[P^2]\). A nonzero Q has order P or \(P^2\).
For a uniform admissible seed abscissa the sole miss at a prime,
\(Q=O\), has probability \((t^4-4)/(F^4-4)<P^{-4}\). The numerator
and denominator count points excluding the four in \(E[2]\), with
two points above each admissible coordinate. The fixed seeds have
no such distribution guarantee. An identity output is inconclusive.

The [abscissa ladder](grid_reuse_construct.py) for \(v^2\) needs at
most 54 doublings and 53 differential additions. Follow with \(2h\)
doublings. These cost at most \(54\cdot4+53\cdot6+8h\) products.

## A proper divisor cannot support even order P

More precisely, for any proper prime divisor q of n, no quadratic
twist \(E_d:d y^2=x^3-x\) over \(\mathbf F_q\) has a point of
order P. Here q is one modulo eight because F has order eight.
Suppose there were such a point. Its i-image is independent since
\(-1\) has no square root modulo P. All \(E_d[P]\) would be rational.

As in the [Gaussian endomorphism argument](grid_parallel_sqconstruct.md#rational-torsion-and-a-gaussian-factor),
Frobenius at q is a Gaussian integer \(\rho\) of norm q. In detail,
choose \(a^2+b^2=q\) with \(a+bL=0\bmod q\). Then \(a+bi\) has
degree q and differential zero, so differs from Frobenius by a
Gaussian unit. Independence on \(E_d[P]\) forces
\(\rho=1\bmod P\). After conjugating if necessary, \(\rho\) divides
\(\pi=1+iL\) since its norm divides \(\pi\bar\pi\).

The complementary Gaussian factor is also one modulo P. Write
\[
 \pi=(1+P\mu)(1+P\nu),\qquad
 \mu\nu\ne0,\qquad \mu+\nu=0\bmod P.
\]
Since \(|1+P\mu|\ge(P-1)|\mu|\), we have
\[
 |\mu+\nu|\le|\mu\nu|+1\le\frac{1+P^2t^2}{(P-1)^2}+1<P .
\]
Thus \(\nu=-\mu\), forcing \((\mu/t)^2=-i\), impossible in
\(\mathbf Q(i)\). This rules out the proposed point at every proper q.

## Why only the first pass needs a sign

Normalize the supplied abscissa b and require \(d=b^3-b\) to be
a unit. Put \(Q=(b,1)\) on \(E_d\). Perform the following checks
modulo n, requiring units for all divisions.

1. Compute the signed point \(A=[D]Q\). If \(A=Q\), accept.
2. Otherwise require \(x(A)-b\) a unit and compute the abscissa
   of \(B=A-Q=[P]Q\) by the secant formula.
3. Accept if \(x([D]B)=x(B)\), using projective abscissas alone.

For a composite suppose q is a proper prime divisor. The first
acceptance gives a point of order P at q, impossible. The second
pass has \(B\ne O\) there. A positive sign gives \([P]B=O\), also
impossible. A negative sign gives \([P]([D+1]Q)=O\). Since the
group has no P-torsion, this implies \([D]Q=-Q\), contradicting the
unit condition in step 2. Thus either acceptance proves primality.
At a prime, order P passes the first comparison and order \(P^2\)
passes the second. In the latter case \(D\ne\pm1\bmod P^2\).

An unsigned *first* comparison alone admits the wrong local sign.
For \(s=19,\ h=1,\ v=79\), the prime 193 divides n. At this prime
the twist point \((40,1)\) has order three. Its image under D is
\((40,-1)\), checked independently by affine addition.

## Six products per signed doubling

On \(E_d\) set
\[
 u=2x/(dy),\qquad w=(x^2+1)/(x^2-1),\qquad
 w^2=1+d^2u^4/4.
\]
The inverse is \(x=2(1+w)/(du^2),\ y=2x/(du)\).
Substituting the tangent slope \((3x^2-1)/(2dy)\) into the group
law gives
\[
 u'=\frac{2uw}{2-w^2},\qquad
 w'=\frac{2w^4}{(2-w^2)^2}-1.
\]
Write \(u=X/Z,\ w=W/T,\ T=Z^2\). At \((b,1)\) start at
\(X=2,\ Z=b^2-1,\ W=(b^2+1)Z,\ T=Z^2\).
Each iteration uses two products and four squares.
\[
 J=W^2,\quad X'=2XZW,\quad Z'=2T^2-J,\quad
 T'=(Z')^2,\quad W'=2J^2-T'.
\]
Requiring \(XZ\) a unit at the end ensures every preceding X, Z
and W is a unit by the product for \(X'\). This validates the chart
at every step. A nonzero point of odd order never reaches order
two, so all these divisions are valid on intended witnesses.
The second pass uses the existing four-product unsigned doubling.
Setup, conversions, gcds and the secant are outside the loop counts.

Six products are minimal for one update using these exact outputs,
free linear combinations and weighted homogeneous gates with
\(X,Z\) of weight one and \(W,T\) of weight two. Work formally
modulo the two displayed curve and cache equations. Two independent
outputs each of weights four and eight require two gates each.
To create \(X'=2XZW\), a further gate of weight two or three is
necessary because products of W and T alone have only even powers
of X and Z. With only five gates, every weight-eight output would
therefore be a quadratic combination of \(X',Z'\). This cannot
give \(W^4=(Z^4+cX^4)^2\), \(c=d^2/4\). The cross term \(X'Z'\)
contains W, and \((X')^2\) contains \(X^2Z^6\). Both coefficients
must vanish, while \((Z')^2=(Z^4-cX^4)^2\) has the wrong middle
sign. The six-gate update attains this restricted bound.

## A limit for recognizing arbitrary proposals

Assume a prime label. All nonzero points in \(E[P^2]\) supply passing
abscissas. Translate each by \(T_0=(0,0)\). The resulting abscissas
are \(-1/x\), all still lifting to E. These points have even order,
so they fail the signed comparison and their P-multiples still have
even order. The latter cannot be killed by either \(D-1\) or \(D+1\).
The two disjoint sets each give \((P^4-1)/2\) distinct abscissas
after identifying opposite points.

Consider a universal implementation of this decision on variable
abscissas over the prime field. Allow free affine arithmetic,
constants, at most \(2^{64}\) adaptive equality tests including
denominator checks, and m products or divisions. A common denominator
representation gives degrees at most \(2^m\), doubling the degree
bound per operation. Follow the path for a formal variable, taking
equality only for identical rational functions. Each tested nonzero
numerator has at most \(2^m\) zeros, so at most \(2^{64+m}\)
abscissas can deviate. The path's constant answer misses one entire
set unless
\[
        2^{64+m}\ge(P^4-1)/2,\qquad m\ge4s-65=330359667 .
\]
This bound applies to exact recognition of supplied coordinates.
A program restricted to actual projected seeds, arbitrary bit
operations or a different primality test may use other information.

## Reduced checks

* All 3,444 chart checks against affine doubling agreed, including
  300 cases reaching the identity or order two.
* FLINT found 24 primes among 507 labels. All 24 produced order
  \(P^2\) from the fixed seed, six using nine. The other 483
  rejected the proposed witness and both raw seed abscissas.
* At \(s=521,\ h=38\), the three previously identified primes at
  \(v=373,845,2509\) passed independent Pocklington proofs and the
  mixed verification. All 27 primes also passed on the derived
  order-P points. Translating both orders by \((0,0)\) caused
  rejection in every case. The largest executed label had 2,282 bits.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_witness.py
~~~
