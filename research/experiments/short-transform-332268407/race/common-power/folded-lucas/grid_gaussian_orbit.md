# Counting Gaussian Mersenne primes with one elliptic recurrence

One initial value works across all **5,680,249 survivors** of the
[divisor screen](grid_gaussian_mersenne.md). Two endpoint gcds give
the product of the prime hits. A two-bit function of that product
counts hits modulo four. A nonzero count lets us locate a prime
with at most 23 more queries. The exact computation passed **455
reduced batches**. The direct implementation is slower than separate
Proth tests. At prize size even a single full-width residue needs
**277.59 TB** for the entire pool.

[Replay](grid_gaussian_orbit.py) · [Screened pool](grid_gaussian_mersenne.bits) · [Earlier common elliptic sequence for a different family](grid_gaussian_shared.md)

## Two endpoints

Write \(\eta=1+i,\ \pi_p=1-\eta^p,\ G_p=N(\pi_p)\), where N denotes
Gaussian norm. Use distinct prime exponents p with minimum \(a\ge13\)
and maximum \(t\le4a-7\). Let \(P=\prod_p\pi_p,\ M=N(P)\).
Start from \((X_0,Z_0)=(4-3i,1-i)\) and iterate
\[
 X_{j+1}=(X_j-Z_j)^2,\qquad Z_{j+1}=-4X_jZ_j .
\]
In \(\mathbb Z[i]\) choose every odd gcd primary, that is, congruent
to 1 modulo \(\eta^3\). Then
\[
 D=\frac{\gcd(P,Z_t)}{\gcd(P,Z_{a-1})}
   =\prod_{p:\ G_p\ \mathrm{prime}}\pi_p .
\]

For the computation, \(P=A+Bi\) and \(I=-A/B\bmod M\) give an ordinary
integer implementation by sending i to I. Every prime q dividing \(G_p\)
has order of 2 exactly \(4p\) by the divisor screen. Distinct labels
are coprime. Each \(\pi_p\) has coprime coordinates, so P contains at
most one Gaussian orientation above each q. Hence \(\gcd(B,M)=1\).
The ordinary gcd quotient gives \(N(D)\). The primary Gaussian gcd
of P and this integer recovers D.

## Why a prime reaches zero at the prescribed index

Over a field of odd prime order q containing i use
\(E_C:y^2=x^3-Cx\), \(C\ne0\), with \([i]\colon (x,y)\mapsto(-x,iy)\).
The addition law gives
\[
 x([\eta]Q)=-i(x^2-C)/(2x),\qquad
 u([\eta]Q)=-\frac{(u(Q)-1)^2}{4u(Q)},\quad u=x^2/C .
\]
The values 0 and infinity represent \((0,0)\) and the identity.
The two homogeneous coordinates never vanish together.

For q prime with \(q=G_p\) take \(C=\eta,\ x=2+i\) modulo \(\pi_p\).
Then \(u=(7+i)/2=X_0/Z_0\). Both \(x\) and \(x^2-C=i(3-2i)\)
are nonsquares. Indeed \(q\equiv1\bmod8\) makes i a square.
Gaussian quadratic reciprocity therefore allows unit factors to be
discarded, and exchanges the numerator with \(\pi_p\). Modulo
\(2+i\), \(\eta=-1\) and \(\pi_p=2\) is a nonsquare modulo 5.
Modulo \(3-2i\), \(\eta=9\) has order 3 and \(\pi_p\) is 5 or 11,
both nonsquares modulo 13. Thus \(x(x^2-C)\) is a square. This point
is outside the image of \([\eta]\) on rational points, since every
finite nonzero image abscissa equals \((-i/2)(y/x)^2\), a square.

Here \(\eta^p=1\), so C is a fourth power and \(E_C\) is isomorphic
over the field to \(E_1\). We use the standard complex multiplication
description of Frobenius. For \(q\equiv1\bmod4\), the \(j=1728\)
curve is ordinary and its endomorphism ring contains the maximal order
\(\mathbb Z[i]\), hence equals it. Frobenius is a Gaussian integer of
norm q. On \(E_1\) it fixes the kernel of \(\eta^3\), since the four
points of order dividing two and the four points with abscissas
\(\pm i\) are rational. Thus it is 1 modulo \(\eta^3\), so equals
\(\pi_p\) or its conjugate. Its difference from 1 is an associate of
\(\eta^p\). Consequently \(E_1(\mathbb F_q)=\ker[\eta^p]\).
This kernel is cyclic as a Gaussian module, isomorphic to
\(\mathbb Z[i]/(\eta^p)\). Equivalently it has \(2^p\) points and
each successive kernel doubles in size, with a one-dimensional kernel
at the first step. Our point lies outside the image, so has exact
\(\eta\)-depth p. It reaches \((0,0)\) after \(p-1\) updates and
infinity after p.

## A certificate from a supplied intermediate value

Take any prime q dividing \(G_p\). If any starting ratio reaches zero
after \(r-1\) updates, with \(r\ge13\) and \(4r\ge p+7\), then
**\(q=G_p\)**. A scalar congruence at a proper divisor would contradict
the Gaussian divisor bound below.

Indeed the starting ratio u must be finite and outside 0 and 1.
Set \(x=C=u\), \(c=x^3-Cx\). The point \((cx,c^2)\) is rational on
\(E_{c^2C}\) and has normalized ratio u. Its exact depth r forces
Frobenius minus 1 to be divisible by \(\eta^r\), since it kills the
point and its Gaussian multiples. Frobenius has norm q. Conjugation
preserves the ideal \((\eta^r)\), so a factor of \(\pi_p\) of norm q
is 1 modulo \(\eta^r\). If q is proper, the complementary factor is
1 modulo \(\eta^{\min(r,p)}\) too. This is impossible by the next
section.

Returning to the batch, any prime dividing the denominator for the
first time at step r divides the numerator at step \(r-1\). Once it
occurs in the denominator its valuation stays constant, by the
recurrence and coprimality at odd primes. Earlier occurrences therefore
cancel in the quotient. For \(a\le r\le t\) the certificate excludes
every proper divisor, while each prime hit enters at its own p.

The bound verifies a supplied checkpoint in about one quarter of the
updates. Producing the checkpoint by the displayed recurrence still
costs the preceding steps. A small example shows why the cutoff matters.
At \(p=17\), \(G_p=137\cdot953\), and the starting ratio 2,099 reaches
zero after just four updates modulo the whole composite.

## Gaussian divisor bound

Suppose \(\pi_p=\rho\sigma\) with both factors nonunits and both 1
modulo \(\eta^h\), where \(h\ge13,\ 4h-p\ge7\). Take h maximal for
this split. Put \(z=\eta^h,\ R=|z|\), and write
\(\rho=1+zu,\ \sigma=1+zv\). Since
\((R-1)^2>R^2/\sqrt2+1\), size excludes \(p<2h\).
Equality is impossible by parity. Expansion now gives
\[
 u+v=zc,\qquad uv=-\eta^{p-2h}-c .
\]
Both u and v are units modulo \(\eta\) by maximality of h. Also
\(c\ne0\), since otherwise \(u^2=\eta^{p-2h}\) with odd valuation.
For \(p<3h\),
\[
 |uv|\le(1+2^{p/2})/(R-1)^2<R-1 .
\]
This contradicts \(R\le|u+v|\le1+|uv|\). Since p is prime, \(p>3h\).

Put \(Y=\eta^{p-3h},\ E=z/Y,\ d=uc+Y\). Then \(u^2-c=zd\),
so c is a unit modulo \(\eta\). Squaring \(d-Y=uc\) gives
\[
 d^2-A dY+Y^2=c^3,\qquad A=2+Ec^2 .
\]
In the orbit of \((d,Y)\) under swaps and the involution
\((x,y)\mapsto(Ay-x,y)\), minimize \(|x|+|y|\), ordering
\(|x|\ge|y|\). The equation and \(c\mid x-y\) persist. Minimality
gives \(|Ay-x|\ge |x|\), so
\(|x|^2\le|y|^2+|c|^3\). Consequently
\[
 (|A|-2)|xy|\le2|c|^3,\qquad |A|-2\ge |E||c|^2-4>4|c|^2 .
\]
If both entries are nonzero, \(|x|+|y|\le2|xy|<|c|\), forcing
\(x=y\). Then \(-E x^2=c\), impossible modulo \(\eta\).

At \(y=0\), \(x^2=c^3\) and x divides Y by reversing the steps.
Thus x is a Gaussian unit. Every coordinate in the orbit of
\((x,0)\) is of the form \(\pm x U_j\), where \(U_0=0,\ U_1=1\)
and \(U_{j+1}=A U_j-U_{j-1}\), by applying the two involutions.
Here \(v_\eta(U_j)=2v_2(j)\) for \(j>0\). Odd indices are units
modulo \(\eta\), and \(U_{2j}=U_j V_j\) where \(V_0=2,\ V_1=A\)
and the same recurrence gives \(V_j=2\bmod\eta^3\). If Y is such
a coordinate, then \(|Y|=2^{v_2(j)}\le j\). But
\(|U_j|\ge(|A|-1)^{j-1}>j\) for \(j\ge2\), and \(j=1\) would
give \(|Y|=1\). This finishes the contradiction.

## Two bits for the first decision

Every \(\pi_p\) reduces to 2 modulo \(2+i\). Thus
\(D\bmod(2+i)=2^k\bmod5\) determines the number k of hits modulo 4.
For a nonzero count modulo 4, query one half of the set and subtract
to learn the other half. Continue in a half with nonzero count.
If D itself is available, the least winning exponent is
\(v_2(N(D-1))\) when \(D\ne1\), since the lowest power in the product
expansion occurs once.

With independent probabilities \(u_p=e^\gamma\log_2(8p+1)/p\) from
the previous heuristic, put \(F(s)=\prod_p(1-u_p+su_p)\).
The probability of a nonzero count modulo four is
\((3-F(-1)-2\Re F(i))/4\). In increasing p order the first prefix
crossing 50% contains **4,754,404** exponents through 430,687,819.
The entire mask gives **55.21%**. A positive multiple of four hits
is invisible to this first query. These probabilities assume an
unverified density and independence for the structured family.

### Why reducing the input can lose the answer

Take exponents 10,139 and 40,343 as endpoints. Add either 10,141
or 40,277. The two products P agree modulo the 20,138-bit integer
\[
 2^{5070}(2^{15068}-1),
\]
because \(\eta^{40277-10141}=2^{15068}\). All unreduced orbit
coordinates and endpoints agree as well. The two counts are 1 and 0.
The quarter-power Proth test proves the hit at 10,141. Divisors
9,125,101, 9,988,697 and 484,117 exclude 10,139, 40,277 and 40,343
respectively. Thus those projected data alone cannot recover the
count modulo four.

## Experimental and memory costs

FLINT and the orbit agreed for all 152 prime exponents from 5 through
899. The tests included 20 prime norms. The shared gcd quotient and
oriented decoder agreed with the individual results on 455 batches,
including 400 whose largest exponent exceeded twice the smallest.
The counts of batches with 0, 1, 2, 3 and at least 4 hits were
113, 147, 103, 45 and 47 respectively.

| Inputs starting at 151 | Last exponent | Separate quarter tests, ms | Shared gcd quotient, ms |
|---:|---:|---:|---:|
| 1 | 151 | 0.007 | 0.047 |
| 4 | 167 | 0.023 | 0.097 |
| 16 | 233 | 0.096 | 0.900 |
| 32 | 331 | 0.277 | 4.848 |

These are median CPU times over three repetitions on one thread.
The projected work below concerns explicit states, with no cost
charged for the final gcds. The entire pool requires over 277 TB per
ordinary residue. Writing just one such residue per iteration at
320 GB/s would take over 12,378 years.

### Can shorter fractions represent the orbit?

Allow any projective representation by Gaussian integers modulo P
whose coordinates generate the unit ideal modulo P. Put
\(L=\log_2 N(P)\) and define height \(H=\log_2\max(|X|,|Z|)\).
For a primitive rational pair before reduction modulo P, the maximum
absolute value of the two updated coordinates lies between
\(4(3-2\sqrt2)2^{2H}\) and \(4\cdot2^{2H}\). The lower bound minimizes
\(\max((1-t)^2,4t)\) on the unit interval. The common divisor of
the outputs divides 4. From the actual seed X stays odd and Z even
in \(\mathbb Z[i]\), so no cancellation occurs. Step 12 has height
11,952.45. Hence \(2.917\cdot2^j<H_j<2.919\cdot2^j\) for \(j\ge12\).

If a lift of height K represents that state, its cross product with
the primitive pair is a multiple of P and has magnitude at most
\(2^{1+H_j+K}\). Thus either \(K\ge L/2-H_j-1\) or the cross product
vanishes and \(K\ge H_j\). On even the shortest 4,677,123-candidate
schedule, step 47 forces more than **51 TB** for one real or imaginary
coordinate in dense binary. At step 36, granting a full 16 GiB to
each coordinate bounds a fixed resident batch by 2,035 candidates.
Even pricing an entire batch update at the fastest measured single
Mersenne step, the resulting fixed schedules would need over 185
T4-years at modeled 50% odds. This estimate assumes each batch
materializes step 36 and runs to its maximum exponent.

A second bound allows different lifts at every step. For two successive
lifts of height at most \(L/6-2\), the determinant with the update of
the first has magnitude at most \(2^{3+3(L/6-2)}<|P|\). Hence they
follow the exact rational map. After reducing common factors the height
increases to at least \(2H-\log_2(3+2\sqrt2)>2H-2.55\).
There are 6,470 distinct projective fractions with height at most 3.
Exhaustive traversal gives at most four consecutive distinct states in
that set. From height above 3, another 50 updates give height above
\(0.45\cdot2^{50}>L/6\) for any subset of the mask.

A batch with a prime cannot repeat a state before its first prime
endpoint, by reduction at that prime. Each block of 55 successive
states in the first 332,192,831 therefore needs one height exceeding
\(L/6-2\). For a successful single batch as large as the modeled
50% schedule, one coordinate then requires over **37 TB**. Writing
only that coordinate once per block at 320 GB/s takes over **22 years**.
This rules out dense lifting of the full sequence under that traffic
model. A method computing the two-bit result directly or skipping
states symbolically would require a separate analysis.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_orbit.py
~~~
