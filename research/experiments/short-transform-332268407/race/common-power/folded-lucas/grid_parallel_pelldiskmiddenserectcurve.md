# A fixed elliptic test for the whole rectangle

A single curve and point give a second way to test each surviving
[grid entry](grid_parallel_pelldiskmiddenserectangle.md) and a way to
return the product of the primes in a batch. A quadratic expression
can replace the last degree-four doubling. This saves part of one step
out of more than 187 million. On 96 smaller entries the individual
implementation took **10.820 ms**, the batch took **77.966 ms** and
[base five](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices)
took **1.313 ms**. These are CPU medians for seven runs of each method.

[Replay](grid_parallel_pelldiskmiddenserectcurve.py) ·
[Earlier curve with a variable parameter](grid_eisenstein_curve.md) ·
[Current exclusions](grid_parallel_pelldiskmiddenserectceiling.md)

## Fixed point and sign

Write \(n=1+2^{2x}3^b=1+3t^2\), where
\[
 x=83048203+2i,\quad b=104795165+4j,\quad
 y=(b-1)/2,\quad t=2^x3^y,\quad 0\le i,j<8192 .
\]
Then \(n=3\bmod5\) and \(n\bmod13\) is 0, 5 or 11. Remove the
multiples of 13. If n is prime, 5 and 13 are both nonsquares by
reciprocity, so 65 is a square. Use
\[
 E:\ 65Y^2=X^3+1,\qquad P=(4,1).
\]
Let \(\omega^2+\omega+1=0\) act by multiplying X by \(\omega\),
and put \(\delta=1+2\omega\), so \(\delta^2=-3\). With
\(\delta\mapsto3t\bmod n\), the endomorphism \(\pi=1+t\delta\)
has zero differential and degree n. Thus it is Frobenius up to a
unit, by factoring the purely inseparable map through Frobenius.
Both maps fix all the two-torsion since \(\pi=1\bmod2\) and the
three cube roots of minus one are rational. This leaves units
\(\pm1\). On the isomorphic curve \(v^2=u^3+1\), the rational
point \((0,1)\) of order three is killed by \(\delta\) and fixed
by \(\pi\). This forces the plus sign.

The rational points are therefore the kernel of
\(\pi-1=2^x\delta^b\), using even y. Its size is \(n-1\).
The full \(2^x\)-torsion is rational. Define
\(Q=[2^{x-1}\delta^b]P\). For a half R of P over the algebraic
closure, \(\operatorname{Frob}(R)-R=Q\). To determine which
two-torsion point Q is, take any \(e^3=-1\). On the untwisted
curve the function
\[
 h_e(u,v)=\frac{(u-e)^2-3e^2}{2v}
\]
satisfies \(h_e(R)^2=X(2R)-e\). The chord formula for translating
by \((f,0)\) sends \(u\) to \(f+3f^2/(u-f)\) and v to
\(-3f^2v/(u-f)^2\). Substitution preserves \(h_e\) for \(f=e\)
and negates it at either other root. Consequently
\(\chi(4-e)\) is positive exactly when Q is zero or \((e,0)\),
where \(\chi\) is the quadratic character. Since \(\chi(5)=-1\),
Q is one of the other two points. In particular the two-part of
the order of P is exactly \(2^x\).

For \(d=7+3t\) and \(\sigma=(d/13)\) the result is
\[
 X(Q)=(1+\sigma\,3t)/2\bmod n .
\]
Indeed, \(d=7\bmod12\), \(3n=d(3t-7)+52\) and \(n=1\bmod8\).
Quadratic reciprocity gives
\(\chi(4+\omega)=\chi(d)=(n/d)=(3/d)(52/d)=-\sigma\)
using Jacobi symbols. The root \(-\omega\) therefore occurs when
\(\sigma=-1\). Over the original rectangle 22,369,621 positions
are divisible by 13. The four predicted pairs of this sign and the
[base-five sign](grid_parallel_pelldiskmiddenserecttwist.md) occur
11,184,811 times each except \((+1,-1)\), which occurs 11,184,810
times. These counts follow from the six-step periods modulo 65.

## Excluding every proper prime divisor

Set \(s=55{,}379{,}604\), \(S=2^s\). Suppose a proper prime divisor
q of n allows a point of order S over \(\mathbb F_q\). All such q
are good primes and split in the Eisenstein integers, since \(3t\)
is a square root of minus three modulo q. The point and its
\(\omega\)-multiple form a basis of \(E[S]\). After multiplying
by \(S/2\) they are independent because \(z^2+z+1\) is irreducible
over \(\mathbb F_2\).

Choose the prime of the Eisenstein integers above q by
\(\delta\mapsto3t\bmod q\). Its generator divides \(\pi\) and has
degree q and zero differential, so again some associate \(\alpha\)
is Frobenius. Since it fixes the basis, its coefficients satisfy
\(\alpha=1\bmod S\). As \(S\mid t\), we can write
\[
 \pi=(1+S\gamma)(1+S\eta)
\]
with both \(\gamma,\eta\) nonzero Eisenstein integers. Each has
absolute value at least one, so
\[
 |\gamma|+|\eta|\le 1+|\gamma\eta|
 \le 1+\frac{\sqrt n}{(S-1)^2}=C .
\]
The last inequality uses \(|1+S\gamma|\ge(S-1)|\gamma|\)
and similarly for \(\eta\). Throughout the grid \(2C<S\) and
\(C<3^y\), using \(\sqrt n<2^{166138754}\), \(\sqrt n<2t\),
and \(4\cdot2^x<(S-1)^2\).

Real parts are half-integers. The equality
\(\Re(\gamma+\eta)=-S\Re(\gamma\eta)\) forces both to vanish.
Write \(\gamma=(u+v\delta)/2,\ \eta=(-u+w\delta)/2\). Then
\[
 u^2=-3vw,\qquad 2t/S=v+w+(S/2)u(w-v).
\]
None of u, v, w can be zero. Three divides u, and the sum of
the 3-adic valuations of v and w is odd. Their valuations differ,
so the second equation has valuation exactly the smaller one,
namely y. Both v and w are divisible by \(3^y\). This implies
\(|\gamma|+|\eta|\ge\sqrt3\,3^y>C\), a contradiction.

The replay also checked a separate necessary condition on every
position. From the factorization, \(2t/S^2\) differs from an integer
by at most \(2C/(\sqrt3 S)<2^{-54}\), by taking the coefficient of
\(\delta\). A 49,202-bit window at the first row suffices to follow
the fractional part by multiplying by nine per row and shifting by
two bits per column. The truncation error is less than
\(2^{-49202}36^{8191}<2^{-54}\) modulo one. No position had the
required 44 leading fractional bits all equal. This checks the bound
on possible order, without performing primality tests on the grid.

## Calculation and the last step

In projective x-coordinates the maps for \(\delta\) and doubling are
\[
 L(X:Z)=(-(X^3+4Z^3):3X^2Z),\qquad
 D(X:Z)=(X(X^3-8Z^3):4Z(X^3+Z^3)).
\]
The first follows by adding \([\omega]P\) and \(-[\omega^2]P\).
Both have good reduction at the primes under consideration. Start
at \((4:1)\), whose first L image is \((-17:12)\). For an individual
test compute
\[
 (U:V)=H D^{x-2} L^b(4:1),\qquad
 H(X:Z)=(X^2+2Z^2:2Z(X+Z)).
\]
Accept if \(U^2-UV+V^2=0\bmod n\). One may also check the predicted
sign with \(2U=(1+\sigma\,3t)V\bmod n\). Indeed for either root
\(e^2-e+1=0\) the polynomial identity
\[
 D_1-eD_2=(H_1-eH_2)^2
\]
preserves the chosen endpoint over each residue field. Acceptance
forces \(D^{x-1}L^b(P)\) to give a nonzero two-torsion point at every
prime divisor. Thus each would allow order \(2^x\ge S\), impossible
for a proper prime divisor. The argument applies under the cutoff
inequalities above. The checks on smaller individual examples outside
those inequalities are empirical.

For a batch let M be the product of the chosen entries, with
\(b_*,x_*\) the maximum b and x. Work modulo M. Take the gcd of M
with Z after \(D^{s-1}L^{b_*}\), then again after continuing to
\(D^{x_*}L^{b_*}\). **The second gcd divided by the first is the
product of the prime entries.** At a prime entry the first point is
finite and the last is infinity, since extra L steps preserve the
two-part of the order. Such a prime divides no other entry. A common
divisor would divide the difference of the two multipliers
\(16^i81^j\), smaller in magnitude than any grid entry. At a proper
prime divisor the first point has odd order. Doubling keeps a finite
point finite in this group, and at infinity the valuation of Z stays
fixed because \(4(X^3+Z^3)\) is a unit. This cancels repeated factors
as well.

## Limits and independent checks

For prime n consider all rational point seeds with
\(\chi(X+1)=-1\). The map \(2^{x-1}\delta^b\) onto the two-torsion
has equal fibers, and the character condition selects the two roots
above. Each root has \((n-1)/4\) point preimages and \((n-1)/8\)
distinct x-coordinates, since the map kills two-torsion and the
preimages pair under negation. A nonconstant rational function of X
giving both prescribed outputs on these seeds must have degree at
least \((n-1)/8\) by counting preimages of one value. The H formula
attains this bound. The bound concerns uniform rational functions of
the seed and allows further shortcuts specific to the fixed point.

Omitting h of the b applications of L reduces each of those fibers
by \(3^h\). Indeed \(2^{x-1}\delta^{b-h}\) has rational kernel of
size \((n-1)/(4\cdot3^h)\), and its image contains the two-torsion
because \(\delta\) fixes that subgroup. The acceptance fraction for
uniform qualifying rational seeds is \(3^{-h}\). On the untwisted
curves over 433 and 3,889 the exact counts of x-coordinates per root
as h increases were 54, 18, 6, 2 and 486, 162, 54, 18, 6, 2 respectively.

* The full and shortened individual tests and the signed test agreed
  with FLINT on 31 primes and 1,178 composites. Independent affine
  multiplication by \(3t/2\) on \(v^2=u^3+65^3\) from
  \((260,65^2)\) checked every prime endpoint after scaling X by 65.
  This works because \(\delta Q=[-3t/2]P=Q\). With the fixed seed
  18 primes required all the L steps. Nine allowed skipping one,
  three allowed two and one allowed four.
* Of 300 smaller panels, 291 met the sufficient inequalities for a
  common cutoff. All 291 prime products matched FLINT and the base-five
  test. The 2,328 positions included 478 distinct numbers, 70 prime
  occurrences and six panels with multiple prime entries.
* The timing panel used \(x=67+2i,\ b=93+4j,\ 0\le i,j<12\).
  Removing multiples of 13 left 96 entries and one prime at
  \((x,b)=(83,105)\). The two-gcd calculation used \(s=66\).
  Absolute timings depend on the implementation and operand sizes.
  A prize-size speedup remains unverified.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectcurve.py
~~~
