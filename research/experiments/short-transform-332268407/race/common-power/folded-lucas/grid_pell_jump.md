# What does the shorter prime certificate save?

A supplied witness cuts the final verification from 110,730,873 to **88,132,873 modular squarings** on the [Pell grid](grid_pell_six.md). Preparing the witness adds exactly the 22,598,000 squarings saved by the verifier. The complete base-five calculation takes **332,192,619** shift squarings plus three short powers, a modular inverse and a product. The standalone [sparse test](grid_pell_ladder.md) needs the same shift squarings and short powers and avoids the inverse and product. [Replay](grid_pell_jump.py)

The grid sieve again left 9,191,709 candidates of 100,000,001 digits. The estimated 6,461,975 trials for 50% probability would require 4.88 seconds each across one year, or 68.07 million full-size squarings per second in aggregate before overhead. These figures assume independent trials and the modeled prime density. The full-size throughput is unmeasured. The [separate grid selection experiment](grid_parallel_sqjointgoldsanity.md) gives no measurable ranking advantage.

## Accounting for witness generation

Set \(s=55\,365\,436,\ u=10^9+1+10i,\ 0\le i<2^{25}\). Write
\[
 b=2^su,\quad h=11u^2,\quad m=2s+2,\quad z=2^mh,\quad
 N=1-z+z^3/4.
\]
The base-five test compares \(5^{A^3}\) with \(-5^A\bmod N\) for \(A=2^{m-1}h\). Applying the power A three times costs \(3(m-1)\) shift squarings and three powers by h. Counting only the shifts in \(A=2^{2s}(22u^2)\) gives the earlier \(6s=332\,192\,616\) figure. Moving the factor two out of each short exponent adds three to that count.

Let \(k=22\,598\,000,\ g=m-k,\ G=2^g\). A witness w passes when
\[
 w^{2^{g-1}}\equiv-1\pmod N.
\]
Every prime divisor then has a multiplicative group containing an element of order G. The exclusion below proves N prime. Conversely a prime N is 3 modulo 5, so Euler's criterion supplies
\[
 w=5^{(N-1)/G}=
 \left(5^{h^3\,2^{2m-2}}/5^h\right)^{2^k}\pmod N .
\]
The three powers by h produce \(5^h\) and \(5^{h^3}\). The shifts in production cost \(2m-2+k=244\,059\,746\). The final check costs \(g-1=88\,132\,873\), down 20.41% from checking a supplied witness at \(k=0\).

These reduced primes passed both the supplied-witness check and independent Python modular powering of the ordinary Euler exponent. Adding one to each witness failed. The last case uses \(2^s u=1\bmod 5\) directly. Times are individual CPU measurements with FLINT, excluding independent checks.

| s | u | k | N bits | Check squares | Produce ms | Check ms |
|---:|---:|---:|---:|---:|---:|---:|
|252|11|80|1,548|425|0.425|0.154|
|360|11|121|2,196|600|1.125|0.412|
|424|21|143|2,585|706|1.789|0.662|
|1,394|9|561|8,398|2,228|42.493|15.414|

## Excluding a proper divisor congruent to one modulo G

Write \(r=2^kh,\ C=r^3/4\). A proper divisor congruent to one would give
\[
 N=1-Gr+G^3 C=(1+GA)(1+GB),\qquad
 1\le A\le B,\quad A+B=Gv-r,\quad AB=GC-v
\]
for some positive integer v. Here A and B denote factor coefficients. For \(G>r^3\) and \(r>2\), we have \(B>Gv/4,\ A<r^3/v,\ v<r^3<G\). Set \(\delta=Av-C\). Substitution gives
\[
 G\delta=A^2+rA-v,\qquad
 Gv^2\delta=(C+\delta)^2+rv(C+\delta)-v^3 .
\]
The first right side exceeds \(-G\). Equality \(\delta=0\) would give \(4(A/r)^2(1+A/r)=1\), impossible by the rational root test. Thus \(\delta\ge1,\ A>r\), and \(\delta<2r^6/(Gv^2)\).

### Two integer remainders

The following sufficient conditions cover every target and the last reduced example. Take odd \(h<2^{65},\ k\ge160,\ r^{3.90}\le G\le r^{3.91}\). Let
\[
 H=rC/G,\quad J=C^2/G,\quad L=2C^3/G^2,\quad M=5C^4/G^3 .
\]
Require \(a=4k-2-g\ge1\) with \(5\nmid a\). Then H is an integer of 2-adic valuation a, and \(J=Hr^2/4,\ L=H^2r/2,\ M=5H^3/4\) are integers. At prize size \(g=88\,132\,874,\ a=2\,259\,124\). The power bounds follow from \(10g-39(k+65)=4205\) and \(391k-100g=22\,530\,600\). The replay also checks the exact endpoints using integer bit lengths.

We have \(v<r^{1.1}\) since \(1\le\delta<2r^{2.1}/v^2\). The bounds
\[
 r^{2.09}/16\le J\le r^{2.1},\quad H\le r^{0.1},\quad
 L\le r^{1.2},\quad M\le r^{0.3}
\]
will suffice. Put \(x=r^{-1/20}<1/64\).

**Large v.** For \(v\ge r^{0.65}\), the integer \(D=\delta v^2-J-Hv\) satisfies
\[
 GD=(2C+rv+\delta)\delta-v^3,\qquad
 |D|<2x^2+x^{12}<1.
\]
Thus \(D=0\). With \(\lambda=\nu_2(v),\ \mu=\nu_2(\delta)\), we have \(\lambda<2k-2\) from \(v<r^{1.1}\). Consequently \(\nu_2(J)>\nu_2(Hv)\). Taking valuations in \(\delta v^2=J+Hv\) gives \(\mu+\lambda=a\). Since \(a<k\), the equation \(v^3=(2C+rv+\delta)\delta\) gives \(3\lambda=2\mu\). This forces \(5\mid a\).

**Smaller v.** For \(v<r^{0.65}\) use
\[
 R(y)=(C+y)^2+rv(C+y)-v^3-Gv^2y
      =(\delta-y)(Gv^2-2C-rv-\delta-y).
\]
Set \(y_2=J/v^2+H/v+L/v^4,\ y_3=y_2+M/v^6\). Both are at most \(2J/v^2\), since \(Hv+L/v^2+M/v^4<J\) by the displayed bounds. The second factor in R exceeds \(Gv^2/2\) since \(2C+rv<r^3\) and \(\delta+y_i<4r^{2.1}\).

For \(r^{0.2}\le v<r^{0.65}\) use \(2CJ=GL\) to get
\[
 R(y_2)=3rJ/v+rH+(2C+rv)L/v^4+y_2^2-v^3 .
\]
This is positive because \(v^4<3rJ\). Since \(2CL=4J^2\) and \(rvL/J^2=8v/r^2<1\), we have
\[
 0<v^4(\delta-y_2)<2v^2R(y_2)/G
 <6x^3+2x^{30}+20x^2<1.
\]
The left quantity is an integer.

For \(v<r^{0.2}\) use \(2CL+J^2=GM\) to get
\[
 R(y_3)=3rJ/v+rH+rL/v^3+(2C+rv)M/v^6+
          (y_3^2-J^2/v^4)-v^3>0 .
\]
Bound the parenthesized difference by \(3J(H/v+L/v^4+M/v^6)/v^2\). Now
\[
 0<v^6(\delta-y_3)<2v^4R(y_3)/G
 <6x^4+2x^{40}+14x^{30}+8x^{12}<1,
\]
again contradicting integrality. This exhausts v.

### Earlier exclusion used by the first three controls

The condition \(12r^6<G\) alone gives \(k\le15\,818\,640\) uniformly at the target. The following intermediate argument reaches \(k=21\,431\,580\). Suppose \(G>2r^4,\ g\ge3k\). Put \(P=2r^6/G<r^2,\ T=2^{3k-2}\). Then \(0<\delta<P/v^2,\ v<\sqrt P<r\). Since T divides C and G,
\[
 T\mid\delta^2+rv\delta-v^3.
\]
For \(v\ge t\), require \(P^2/t^4+rP/t+P^{3/2}<T\). The multiple vanishes. Then \(\delta/v\) is a positive rational root of \(X^2+rX=v\), hence an integer forcing \(v\ge r+1\).

For \(v<t\), require \(6k-4\ge g\). Write \(U=2^{6k-4-g},\ J=C^2/G=Uh^6,\ \omega=\delta v^2-J\). Then
\[
 G\omega=2C\delta+\delta^2+rvC+rv\delta-v^3.
\]
Using \(\delta<r^2,\ v<r\) gives \(0<\omega<a_0/v^2+b_0v\) with \(a_0=r^3P/G,\ b_0=r^4/G\). Multiply the T congruence by \(v^4\) and use \(U\mid T,J\) to see \(U\mid\omega^2+rv^3\omega-v^7\). If
\[
 (a_0+b_0t)^2+r(a_0t+b_0t^4)+t^7<U ,
\]
this multiple vanishes too. Now \(\omega/v^3\) gives the same contradiction. The replay checks the inequalities at the largest u with \(t=2^{k/6}\) for the target. For the first three controls t is 1, 64 and 64 respectively.

## Sharing a calculation across labels

For any prime in the grid, 11 is a fourth power. Indeed
\[
 \Delta=22b(z-1)(z/2+1),\qquad \Delta^2=-11\bmod N
\]
by the Pell identity. Each factor of \(\Delta\) is a square. Use \(N=1\bmod 8,11,u\) for 2, 11 and b, and quadratic reciprocity for the remaining odd factors. Substitution of \(z=1,-2\) in N gives \(1/4,1\) respectively. Since \(-1\) is a fourth power, the claim follows. Also \(2/z\) and \(1-2/z\) are squares, using \(N=1\) at \(z=2\).

Among 1,438 FLINT primes for \(s=4,8,12,\ u=100001+10i,\ 0\le i<8192\), all had the fourth-power property. Of these, 737 failed the eighth-power condition.

For \(3\le D\le k+1\), compute modulo a product of labels
\[
 W=11^{2^{m-D}},\qquad Z=W^{2^{2m-2}} .
\]
Reduce at each label and compute
\[
 Y=(Z^{h^2}/W)^h=11^{(N-1)/2^D}\bmod N.
\]
When \(Y=1\), use the base-five test. Otherwise accept exactly when \(Y^{2^{D-2}}=1\). Every prime passes by the fourth-power property. A nontrivial Y of power-of-two order stays nontrivial modulo some prime divisor q since reduction from an odd prime power has odd-order kernel. This forces \(2^{m-D+1}\mid q-1\), contradicting the exclusion for a proper divisor. For the small windows the elementary \(12r^6<G\) bound suffices with \(k=D-1\).

The replay uses \(s=128,132,136,140,\ u=1+10i,\ 0\le i<256\). FLINT, direct Euler and the shared tests agreed on **19 primes and 1,005 composites**. Fallback occurred on 12 primes at \(D=3\) and zero inputs at \(D=14\). Each method below uses three short powers by h. Median CPU milliseconds for the full set over four rotated rounds at \(D=14\) were as follows.

| Method | ms | Time relative to base five |
|---|---:|---:|
| Separate base five | 121.316 | 1.00 |
| Separate base eleven | 125.119 | 1.03 |
| Product of four | 374.070 | 3.08 |
| Product of sixteen | 844.392 | 6.96 |

A single general residue modulo the least common multiple also grows rapidly. The polynomials \(4-4hX+h^3X^3\) at distinct positive h have no common complex root since no two distinct roots of \(4-4z+z^3\) have a positive real ratio. Their resultant is a nonzero multiple of the gcd of the labels by evaluation at \(X=2^m\). Expanding the Sylvester determinant gives an absolute bound \(6!\,2^{1170}<2^{1180}\). Summing pairwise overlaps of prime valuations gives
\[
 \log_2\operatorname{lcm}(N_1,\ldots,N_n)
 \ge332192809n-1180\,n(n-1)/2.
\]
At 386 labels this exceeds 16 decimal GB per general residue. At 280,000 labels the bound exceeds 5.844 TB.

## Can a function of a checkpoint skip many squarings?

This test uses a fresh random mask at a true prime p in the grid. Take \(X=(5t^2)^{2^j}\) with t uniform and nonzero. X is uniform on one coset of the \(2^{j+1}\)-powers. Put \(Q=2^{j+d+1}\), \(j+d<m\). A replacement for the next d squares need only attain \(f(X)^{(p-1)/Q}=-1\).

Allow up to a million adaptive Legendre queries and 300,000 windows of at most 64 bits of canonical residues. Each query evaluates a rational function of X of degree at most \(2^{1000000}\). Advice is independent of the fresh t. Let every output considered be nonconstant after reduction over \(\mathbf F_p\), of degree at most \(2^R,\ R\le10^6\). Let \(P_m,P_o\) be the probabilities of reaching monomial leaves \(cX^a\) and other nonconstant leaves respectively. Their combined success probability is at most
\[
 P_m\min(1,2^{R-d})+P_o\min(1,2^{R-j-d})+2^{-15000000}.
\]
Constant leaves need separate treatment. The deterministic input 5 has no fresh mask.

To see this, expand the target indicator in characters of order Q indexed by n modulo Q. The coset indicator contributes powers of X with frequencies divisible by \(2^d\). Legendre indicators contribute frequencies divisible by \(Q/2\). A multiplicative character term can be exceptional only if the relevant divisor multiplicities are multiples of Q. For a finite nonzero zero or pole of f of multiplicity a, this requires \(2^{j+d}\mid na\). At the origin for a monomial it requires \(2^d\mid na\). Bound these frequencies before expanding each path by the original leaf probability times their fraction. Without Legendre queries the first divisibility becomes \(Q\mid na\).

For the other frequencies use the mixed multiplicative and additive Weil bound on the line. The number of distinct zeros and poles and the total additive pole degree are bounded by the number of functions on one path times their degrees, up to a constant. A nonconstant additive phase has pole degree below p, excluding Artin–Schreier exceptions. Include the exceptional inputs at zeros and poles in the error. With v denoting the Legendre symbol, the answer indicators \(1-v^2,(v^2\pm v)/2\) have total coefficient norm four. A bit window is a periodic interval on integers. Trim bits beyond the length of p and expand first on its period (at most \(2p\)), then on the canonical representatives modulo p. The geometric sum bound on each Fourier norm is \(3+2\log(2p)\) by summing reciprocal distances from the nearest frequency. Their product is below \(2^{60}\) per answer, hence below \(2^{124}\) summed over answers. Including the coset normalization, the log base two of the total error is bounded by
\[
 m+2\cdot10^6+124\cdot300000+10^6+40-\lfloor332192809/2\rfloor
 =-15165490.
\]

On the prime \(5\,994\,291\,104\,027\,246\,593\) with \(j=5\), 65,536 seeded draws gave the following counts. The normalized monomial has exact success probability \(2^{-d}\) here.

| Output | d=1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| X |0|0|0|0|0|0|0|0|
| \(X/5^{2^j}\) |32746|16503|8221|3989|2067|1001|538|231|
| \(X+1\) |518|256|116|67|23|14|8|6|
| \(X+1\), times 5 if nonsquare |1025|491|231|137|53|32|15|9|

## Fixed algebraic bases

There is a separate asymptotic statement for degree-one prime ideals in the [splitting field L](grid_pell_six.md). Its population is much broader than the finitely many grid labels. Let \(Q=2^D\), \(\alpha\in L^\times\), and \(e=\max\{j:\alpha\in\pm(L^\times)^{2^j}\}\), infinite for the two signs of one. In \(L(\zeta_Q,\alpha^{1/Q})/L\) the commutator subgroup acts by exactly the shifts \(2^h\mathbb Z/Q,\ h=\min(e+1,D)\) on the roots.

Indeed, write the commutator shifts as \(2^h\mathbb Z/Q\). Their slopes are one and h is at least one since every affine slope is odd. Then \(\beta=\alpha^{1/2^h}\) and \(\zeta=\zeta_{2^h}\) lie in an abelian extension. The only quadratic subfield of L is \(\mathbb Q(\sqrt{-11})\), so L is disjoint from the dyadic cyclotomic tower. Choose \(\tau\) inverting \(\zeta\), and write \(\sigma\beta=\beta\zeta^{c_\sigma},\ \sigma\zeta=\zeta^{a_\sigma}\). Commutativity gives \(2c_\sigma=(1-a_\sigma)c_\tau\), so \(\beta^2\zeta^{c_\tau}\in L\) and its \(2^{h-1}\) power is \(\pm\alpha\). Conversely a signed \(2^e\)-power admits the corresponding \(2^{e+1}\)-st root in a cyclotomic extension times a quadratic extension.

By Chebotarev, conditional on any fixed positive-density finite abelian Frobenius data over L including \(p=1\bmod Q\), the relative asymptotic density giving \(\alpha^{(p-1)/Q}=-1\) is at most \(2^{h-D}\). Each allowed coset contains the whole commutator range of shifts. Only the shift \(Q/2\) works. For 11, \(-11\) is a square in L and \(\sqrt{-11}\) has odd valuation above 11, so \(e=1\).

For a nontorsion element, absolute logarithmic height in bits is at least \(\log_2(\rho)/6>0.14652\), where \(\rho\) is the real fundamental unit computed in the grid proof. A nonunit has height at least \(1/6\) by the product formula. For a unit choose an embedding of magnitude above one. Multiplication by its complex conjugate gives a positive real cubic unit at least \(\rho\), and both embeddings contribute to the height. Thus height at most 332,192,812 bits implies \(e\le31,\ h\le32\). Applying the asymptotic bound to a sparse sequence of polynomial values would require additional distribution results.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_jump.py
~~~
