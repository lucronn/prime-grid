# Eight composite labels and the limit of a predicted endpoint

The 100,429,425-digit candidate based on 3159 is **composite**.
Its divisor **22,423,983,996,763** rules out seven additional
positions on the row with \(B=3^{197}(6i+5)\). The 101,892,358-digit
candidate \(1088^{2^{25}}+1\) passed the extended trial screen through
**281,474,976,710,657**. The [archived screen](grid_parallel_pelldiskmiddensequarter.md#reused-screening-work)
under the equivalent base \(1088^2=1,183,744\) extends through
**72,057,594,037,927,936**. Its primality remains open.

The [predicted powers](grid_parallel_pelldiskmiddenseskipseed.md)
save 24 and 25 binary squarings on the two candidates. Even a free
prediction using the full cyclotomic index saves at most 32 binary
squarings from the exponent \(N-1\) on any homogeneous cyclotomic
value in the 100 to 200 million digit range. This rules out increasing
the index alone as a way to obtain the required speedup.
[Replay](grid_parallel_pelldiskmiddenseconductor.py)

## The divisor and the row

Let \(K=3^{15},\ A=3159^K,\ N=A^2+A+1\). FLINT certified the prime
\(p=1+6K\cdot260461=22423983996763\). Repeated cubing gives
\[
  A=1724050890429\bmod p,\qquad
  N=16301510547365p\bmod p^2.
\]
Direct modular powering in Python and GMP and a separate fifteen-cube
Node calculation also gave \(N=0\bmod p\).
The long power and the proposed endpoint already disagree modulo p.
\[
 2^{(N-1)/3^{16}}=1029421709115,\qquad
 3159^{11463922}=20802342440976\pmod p.
\]
For the first evaluation compute \(N-1\bmod 3^{16}(p-1)\) before
dividing by \(3^{16}\).

The order of 3159 modulo p is exactly \(3^{16}\), since its
\(3^{15}\)-th power has order three. Put \(w=3159^{27}\bmod p\),
of order \(3^{13}\). On the row with \(D=3^{12}\) all solutions of
\(B^{2D}+B^D+1=0\bmod p\) are \(w^e\) for \(0<e<3D,\ 3\nmid e\).
These give \(2D\) distinct roots, exhausting the degree. The replay
walked the two progressions of e by multiplication by \(w^3\).
It retained \(d=3^{-197}w^e\bmod p\) in \(5\le d<6\cdot2^{27}\)
congruent to five modulo six, then checked the original expression
by direct substitution. This gives exactly seven zero-based indices
\(i=(d-5)/6\) in this family.

~~~text
27847594  31063402  33813140  102722161  116724177  120552045  127474537
~~~

The extended screen uses \(1+ct,\ 1\le t\le2^{22}\), with
\(c=2^{26}\) for 1088 and \(c=6\cdot3^{15}\) for 3159.
The order of B at each possible prime divisor forces this progression.
The sieve removes trial values divisible by primes through 65,535,
which are smaller than every trial value. This leaves 427,621 and
641,248 values respectively, including some composite trials. GMP
checked them all. All 7,015 and 10,323 primes from the original
prefix were present. The seven row exclusions concern the separate
ternary family and do not reduce the dense Proth survivor count.

## Maximum saving from knowing a cyclotomic endpoint

Take integers \(a>b\ge1,\ M\ge2\) and
\(N=\Phi_M(a,b)=b^{\varphi(M)}\Phi_M(a/b)\). Grant the predicted
value for the exponent \((N-1)/M\) for free whenever M divides
\(N-1\). Put \(L=\lfloor\log_2(N-1)\rfloor\). Binary powering with
the leading bit supplied takes L squarings at exponent \(N-1\).
Dividing the exponent by M saves at most \(\lceil\log_2 M\rceil\).
The bound below applies to this reduction, independently of how the
prediction is obtained.

For each primitive M-th root \(\zeta\),
\[
 |a-b\zeta|^2=(a-b)^2+2ab(1-\operatorname{Re}\zeta)
 \ge |2-\zeta|^2 .
\]
Taking products and using the Möbius formula gives
\[
 N\ge\Phi_M(2)\ge 2^{\varphi(M)}
       \prod_{d\ge1}(1-2^{-d}) >2^{\varphi(M)-2}.
\]
The first two factors contribute \(3/8\) and the rest at least
\(1-\sum_{d\ge3}2^{-d}=3/4\). Hence \(\varphi(M)\le L+2\).
The replay additionally checked 4,572 homogeneous values.

For at most 200 million digits, \(\varphi(M)\le664385622\).
Ten distinct primes would force
\(\varphi(M)\ge\prod_{p\le29}(p-1)=1021870080\).
Using the first nine primes maximizes \(M/\varphi(M)\), giving
\[
 M\le664385622\frac{223092870}{36495360}
       <2^{32}.
\]
For \(L\le350000000\) the same bound gives \(M<2^{31}\).

Going to an even larger number cannot reduce the remaining binary
squarings below **332,192,775** for at least 100 million digits, or
**332,192,778** for more than 100 million. For \(L\le350000000\)
use the preceding 31-bit bound with \(L\ge332192806\) or
\(L\ge332192809\), respectively. Above that cutoff,
\(M\le2\varphi(M)^2\le2(L+2)^2\), by multiplying the prime-power
bounds for \(M/\varphi(M)^2\). Only the first power of two can
contribute a factor greater than one. The function
\(L-1-2\log_2(L+2)\) is increasing there and exceeds 349,999,942
at the cutoff. This argument leaves methods that avoid binary
powering itself open.
