# Generating candidates from a quintic norm

Every prime \(N=1+127\cdot 2^j\) on the [current grid](grid_heritage_rebase.md) is the exact norm of an element with five integer coefficients of absolute value below \(3.07 N^{1/5}\). This provides one equation for searching across exponents without first supplying any prime label. A small enumeration generated **509 and 520,193**. At the target size, lifting the norm one binary digit at a time has exactly **16 possible next choices** at each step.

A second formulation uses five rows of regularly spaced signed coefficients. **64 bits of magnitude always suffice** for a prime in this representation, while **45 bits are impossible**. I verified 45 reduced examples with roots supplied. Finding the coefficients cheaply remains open. All proposed hits would still go through the [deterministic Proth proof](grid_heritage_binary.md#trial-screen-and-price-of-direct-testing).

[Offline replay](grid_heritage_quintic.py) · [Earlier cyclotomic norm search](principal_norm_pool.md) · [Separate aggregate count](grid_heritage_countcheap.md)

## The polynomial and the local test

Use
\[
 f(Y)=Y^5-Y^4-2Y^3+Y^2+3Y-1,\quad f(y)=0,\quad E=\mathbf Q(y).
\]
The polynomial is irreducible modulo two and its discriminant is \(127^2\). The power basis is integral and maximal, since a larger index would give field discriminant one, contrary to Minkowski's bound. Its signature is one real place and two complex pairs.

The replay constructs the Hilbert class polynomial \(H_{-127}\) with FLINT and checks the exact identity
\[
 H_{-127}(J(Y))=0\bmod f(Y),
\]
where the coefficients of J in ascending order are
\[
 (-2498978340797625,-228151545142500,1793693985906375,
    546885844320375,-808391288281500).
\]
The reduced positive forms of discriminant \(-127\) are \([1,1,32],[2,\pm1,16],[4,\pm1,8]\). By the main theorem of complex multiplication the Hilbert class polynomial is irreducible of degree five. Its root \(J(y)\) therefore generates E. The splitting field is the Hilbert class field of \(K=\mathbf Q(\sqrt{-127})\), with dihedral group of order ten over the rationals. The five ideal classes act by rotations on the roots and complex conjugation acts by reflection.

For any odd prime \(q\mid 1+127u^2\), the inverse of u squares to \(-127\bmod q\), so q splits in K. Its Frobenius on the five roots is a rotation. At a principal prime this is the identity, otherwise it is a five-cycle. An element of the maximal order with odd norm q has integer coefficients on \(1,\sqrt{-127}\), since \((a^2+127b^2)/4\) is even when a and b are odd. Thus
\[
 f\text{ has a root modulo }q
 \ \Longleftrightarrow\ f\text{ splits completely modulo }q
 \ \Longleftrightarrow\ q=x^2+127z^2 .
\]
Here \(q\ne127\) and the discriminant gives simple roots, so each lifts to every power of q. A root modulo N exists exactly when every prime divisor satisfies the representation condition. A prime N has \(x=1,z=2^{j/2}\).

Adding a root of \(X^4+1\) requires \(q=1\bmod8\) at every prime divisor. The joint requirement is equivalent to \(q=x^2+2032z^2\), by reducing \(x^2+127z^2\) modulo eight. Every target prime passes.

## What the experiments measure

The 284 smaller controls use \(1+127s^2 2^j\) with even \(8\le j\le34\), odd \(1\le s<96\) prime to three and \(127s^2<2^j\). FLINT and base-three Proth checks agreed on all 40 primes. Given the small prime divisors, I checked both their polynomial splitting and their quadratic form by Cornacchia. The quintic admitted 51 labels. Adding the eighth root admitted 41. The one composite was \(27998814209=27697\cdot1010897\).

I also tested a way to reject composites directly from N. At a prime, \(Y^N=Y\bmod(f,N)\) since f splits. In these controls the congruence rejected all 244 composites. An independent timed comparison for 32 consecutive even exponents starting at 1,024 took 193.53 ms with polynomial powering versus 5.99 ms with individual Proth tests. The root counts above used the small divisors as inputs. Those counts measure selectivity, while the timed calculation measures a specific algorithm.

For the [336,382 new trial exclusions](grid_heritage_rebase.md#additional-trial-primes) take the first divisor q above 689,261 in increasing order. The table tests that divisor alone, using the polynomial and an independent direct enumeration of \(q=x^2+127z^2\).

| Quintic splits at q | Eighth root at q | Distinct first divisors | Labels |
|---|---|---:|---:|
| No | No | 5,749 | 206,589 |
| No | Yes | 648 | 64,671 |
| Yes | No | 1,406 | 50,796 |
| Yes | Yes | 159 | 14,326 |

For 322,056 of these composites the first known divisor alone prevents the joint roots. This reuses exclusions already counted by the sieve. It measures divisors in this trial range. Extrapolating their frequencies to the 11,141,047 remaining labels would require assumptions on the unobserved divisors.

At the [borrowed rate](grid_census.md#costs-and-assumptions), a direct Proth proof at the last exponent takes about 3,120,250 T4 seconds. Reserving four such attempts and one repeat leaves \((31536000-5\cdot3120250)/11141047\), or **1.43 seconds per candidate**, for the whole selection process. This is an illustrative budget. The probability that four choices from a filtered list succeed is unknown.

## Exact norm equation for generating the labels

Seek a primitive integer vector \(a=(a_0,\ldots,a_4)\) with
\[
 F(a)=\operatorname{Res}_Y\left(f,\sum_{k=0}^4 a_kY^k\right)=1+127\cdot2^j .
\]
A vector is primitive if its coefficients have gcd one. This condition and the equation together are equivalent to the quintic root test for this family. An inert q dividing the norm would divide every coefficient by reduction in the field of \(q^5\) elements. Conversely, when all q split, take one prime ideal over each q with the same exponent as in N. Their product has norm N and has a generator, by the following check.

The ideal class bound in E is \((4/\pi)^2(5!/5^5)127<8\). Two is inert. At 3, 5 and 7 the factor degrees are 1, 2, 2. The unique ideals of norm 3, 5, 7 are principal, as the norms of \(-1-y,-1-y+y^2,-1-y+y^3\) are respectively \(-3,-5,-7\). These exhaust the prime ideals of norm below eight. Thus E has class number one. The generator is primitive since only one ideal over each q was used. Its sign can be chosen to make the norm positive.

For the coefficient bound take the norm-one units y and \(1-y\). The logarithms of their absolute values give two independent vectors in the plane of weighted sum zero. Subtract \(\log(N)/5\) from the generator's log sizes. Express the result in that basis and round both coordinates to nearby integers. Dividing by the corresponding unit powers bounds the absolute conjugate at each root z by
\[
 N^{1/5} \exp\big((|\log|z||+|\log|1-z||)/2\big).
\]
The replay checks independence and uses the inverse Vandermonde matrix on the five roots with ball arithmetic. The largest row bound after scaling is less than \(3.067 N^{1/5}\).

The enumeration used all 379,687 nonzero vectors in \([-7,7]^5\) up to overall sign. It selected absolute norms of the required form and then tested the labels. This took 0.26 CPU seconds. Among the 94 vectors for 509 was \((0,1,0,-1,2)\). Three vectors gave 520,193, including \((4,-5,-2,-2,-5)\).

A direct digit search would keep all \(F(a)=1\bmod 2^b\) for \(b\le j\). At one bit, every nonzero vector works by inertness of two. At a solution, Euler's identity \(a\cdot\nabla F=5F\) shows the gradient has a nonzero component modulo two. Each lift imposes one nontrivial linear equation on five new bits. Hence the number of surviving vectors is exactly \(31\cdot16^{b-1}\), verified for b from one through four by exhaustive evaluation. At 32 bits there are already more than \(2^{128}\) partial vectors. This rules out keeping an explicit list at each digit.

## A regular grid of words for a root certificate

For the actual interval put
\[
 t=\lceil(j+7)/320\rceil,\qquad B_i=2^{\lfloor ji/t\rfloor},\quad
 G(Y)=\sum_{k=0}^4\sum_{i=0}^{t-1} a_{ki} B_i Y^k .
\]
At any prime N and any root x of f modulo N, a nonzero vector with \(G(x)=0\bmod N\) and \(|a_{ki}|<2^{64}\) exists. Indeed \(2^{320t}\ge2^{j+7}>N\), so two choices of unsigned 64-bit words agree on evaluation. Subtract them. The resulting certificate uses 5,190,515 to 7,287,665 signed magnitudes. One can recover x with two four-by-four determinants. The lower bound below excludes magnitudes through \(2^{45}\).

To see both the lower bound and uniqueness write \(j=mt+r\) with \(0\le r<t\), and put
\[
 \alpha^t=-127\cdot2^r,\quad
 u_i=2^{\lfloor ri/t\rfloor}\alpha^{-i},\quad
 V=254\sum_{k,i}a_{ki}u_i y^k .
\]
The polynomial of \(\alpha\) is Eisenstein at 127. This prime is totally ramified in every subfield of \(\mathbf Q(\alpha)\), which cannot contain a root of f because a totally ramified quintic has discriminant valuation at least four there. Every intransitive subgroup of the dihedral group of order ten fixes a root. Consequently f remains irreducible over \(\mathbf Q(\alpha)\). The \(u_i\) form a rational basis of that field, so every nonzero vector gives \(V\ne0\).

The numbers \(254u_i\) are integral. Their possible denominators are supported at 2 and 127, where the valuations of \(u_i\) are greater than −1. Modulo N one may send \(\alpha\) to \(2^{-m}\) and y to x. This sends each \(u_i\) to \(B_i\). The rational norm of V is therefore a nonzero integer divisible by N when \(G(x)=0\). More explicitly multiplication by V in the power basis has denominator supported on 2 and 127. Every distinct root giving a zero yields an independent functional killing its image modulo a prime N. Two such roots would imply divisibility of its determinant by \(N^2\).

For the magnitude estimate give the real root of f weight 16, the two roots of modulus above 1.4 weight \(1/4\) each and the others weight one. Their product is one. For any real \(|c_k|\le1\), convexity and the replay's 32 corner checks give
\[
 \sum_{f(z)=0} w_z\left|\sum_{k=0}^4 c_kz^k\right|^2<98.
\]
Across the t conjugates of \(\alpha\), the phases of \(u_i\) are orthogonal and \(|u_i|\le127^{-i/t}\). The sum of their squared magnitudes over i is below \(1+t/(2\log127)<151000\). Apply the arithmetic-geometric mean inequality to the weighted squared absolute conjugates. For magnitudes at most \(2^b\) this gives
\[
 |\operatorname{Norm}(V)|^{1/(5t)}
 <254\sqrt{98\cdot151000/5}\cdot2^b<2^{18.75+b}.
\]
At \(b=45\) the norm is smaller than N, at \(b=64\) smaller than \(N^2\). The bounds hold throughout the interval using \(j\ge320t-326\).

To recover x, let row k of M contain the coefficients of \(Y^kG\bmod f\) for \(0\le k<5\). At a prime with one zero the right kernel is generated by \((1,x,\ldots,x^4)^T\). The left kernel is generated by the coefficients of \(f(Y)/(Y-x)\), with nonzero constant term. The first column of the adjugate thus gives x by dividing entry two by entry one. The replay checked all 45 roots at nine small primes with \(54\le j\le1098\), using an already supplied root to form a relation by FLINT basis reduction. These examples validate recovery. A generator at prize size must find a relation without being handed the target root.

## Arbitrary choices of a few binary shifts

Consider a direct root formula \(A/B\bmod N\), with B a unit. Let A and B be integer combinations of a union of h binary shifts \(2^{e_i}\) with \(0\le e_i\le j\). Let both sums of absolute coefficients be at most \(2^b\). Divide out the smallest shift so \(e_1=0\). The following are rigorous exclusions, even when every shift and coefficient can depend on j.

| Root equation | Excluded h, b = 32 | Excluded h, b = 64 |
|---|---:|---:|
| \(f(X)=0\) | 7 or fewer | 6 or fewer |
| \(X^4+1=0\) | 8 or fewer | 7 or fewer |
| \(X^2+1=0\) | 12 or fewer | 11 or fewer |

For a polynomial of degree d from the table put \(C=d(7+b)+\lceil\log_2\|f\|_1\rceil\), using the coefficients of the chosen polynomial. The sufficient condition is \(j>C(2d)^{h-1}\). In coordinates \((t,\epsilon_2,\ldots,\epsilon_h)\) take the lattice \(\epsilon_i=te_i-jk_i\) for integers \(t,k_i\), with \(\epsilon_1=k_1=0\). Its determinant is \(j^{h-1}\). The symmetric convex body
\[
 C|t|+d(\max_i\epsilon_i-\min_i\epsilon_i)\le j
\]
has volume \(2j^h/(C d^{h-1})\). A section of allowed spread R has volume \(hR^{h-1}\) by conditioning on the smallest coordinate, including zero. Integrating gives the claimed volume. Minkowski gives a nonzero lattice point, which must have \(t\ne0\) since d exceeds one. Change sign for positive t. The inequalities give \(0\le k_i\le t\).

Use the preceding construction of \(\alpha\) with this t, lifting \(2^{e_i}\) to \(2^{e_i-mk_i}\alpha^{-k_i}\). It specializes to the required shift modulo N. At infinity its absolute value is \(2^{\epsilon_i/t}127^{-k_i/t}\). The valuations at two and 127 are \(\epsilon_i/t,-k_i/t\). Apply the degree-d homogenized polynomial to the two lifted sums. The resulting element is nonzero. For the quintic use total ramification as above, and for the other two equations the residue field at 127 lacks a square root of minus one. The denominator B is nonzero under the lift because it is a unit after specialization.

The numerator of its rational norm must be divisible by N. The log base two of its absolute numerator is at most
\[
 tC+d(\max_i\epsilon_i-\min_i\epsilon_i)\le j.
\]
Indeed the denominator divides \(127^{dt}2^{-d\min_i\epsilon_i}\), and the archimedean product supplies \(2^{d\max_i\epsilon_i}\) times the coefficient bounds. This contradicts \(N>2^j\). The argument also works at composite N by taking the determinant of multiplication in the power basis after inverting 2 and 127, since evaluation has a coordinate equal to one.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_quintic.py --grid
~~~
