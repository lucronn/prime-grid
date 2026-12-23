# Can many precomputed points supply the prime certificate?

Two explicit points produce a short proof of 211. At prize scale, the proposed method would need to supply an element of order \(X=B^{2^{20}}\) by combining orders known before reduction. Under the hypotheses below, even arbitrarily many such points together can contribute **at most 295 bits of the required order** on the [shifted list](grid_phi10_shift.md) and **188 bits** on the [four-input list](grid_phi10_supply.md). The required orders have at least 83,048,204 and 83,049,056 bits respectively. The limits apply to these sources of symbolic orders. Points whose orders arise only after reduction and other proof methods require separate analysis.

[Calculation and controls](grid_phi10_nodes.py) · [Order certificate](../../phi10/uniform.md) · [Earlier rational-j bounds](auxiliary_orders.md)

## A small construction

Consider \(y^2+(1-c)xy-by=x^3-bx^2\) with the point \((0,0)\). Take \(b=c=t\) for order 5, or \(c=t(t-1),\ b=tc\) for order 7. For the smooth generic curves the chord law gives \(2P=(b,bc)\) and \(3P=(c,b-c)\). Thus \(3P=-2P\) in the first case. In the second \(x(4P)=t(t-1)=c\), so \(4P=-3P\).

On completing the square the equation becomes \(Y^2=4x^3+Ux^2+Vx+W\) with \(U=(1-c)^2-4b,\ V=-2(1-c)b,\ W=b^2\). The cubic discriminants factor as \(16t^5 f_5(t)\) and \(16t^7(t-1)^7 f_7(t)\) where
\[
 f_5=t^2-11t-1,\qquad f_7=t^3-8t^2+5t+1 .
\]
Their two indicated factors have resultant 211 and \(f_7\bmod f_5=39t+4\). Thus \(t=54\bmod211\) makes both curves singular. A common parameter in this particular formula forces the modulus to divide 211. The larger search allows independent curves.

At a double root r, choose a unit slope \(\delta\) satisfying \(\delta^2=12r+U\). The nodal multiplicative coordinate of \(P\) is \(u=(b-\delta r)/(b+\delta r)\). The small example uses exhaustive search for the slope.

| Order m | r | Slope | u | \(u^m\bmod211\) | \(\gcd(u-1,211)\) |
|---:|---:|---:|---:|---:|---:|
| 5 | 94 | 61 | 188 | 1 | 1 |
| 7 | 127 | 100 | 199 | 1 | 1 |

These last two checks alone certify both orders at every prime divisor q. Consequently \(35\mid q-1\), so a composite would exceed 211. FLINT confirmed the result independently. The direct comparisons protect against a loss of order at specialization.

## Bounding the orders available before reduction

Use \(M=2^{20}\), \(K=\mathbb Q(\zeta_{10M})\), \(X=B^M\), \(N=X^4-X^3+X^2-X+1\). The candidate specialization sends \(\zeta_{10M}\) to B. Allow any collection of elliptic curves over K with arbitrary j-invariant
\[
 E:y^2=x^3+(a/b)x+c/d,\qquad R=4a^3d^2+27c^2b^3,\quad bdR\ne0 .
\]
Here \(a,b,c,d\) are algebraic integers with all conjugates bounded in absolute value by \(2^H,\ H=332400000\). This allows, for example, each integer to have \(4M\) polynomial coefficients with absolute value below \(2^{H-22}\). A smooth curve over K can have singular reduction at a particular place.

Let L be the least common multiple of orders of any finite collection of torsion points on these curves. Each point may have its own quadratic extension of K. For a point P of prime-power order and the quadratic involution \(\sigma\), the points \(P+\sigma P\) and \(P-\sigma P\) lie on E and its quadratic twist over K respectively, after the usual twist identification. Their sum on E is \(2P\). One of the two retains the full odd prime power, or at least half the order for a power of two. The twist has the same \(j=6912a^3d^2/R\). This reduction to K costs at most one factor of two in L.

### What a split prime rules out

Each rational prime \(p=1\bmod10M\) splits completely in K. The completion at each place over p is \(\mathbb Q_p\). Since \(|\sigma R|<2^{5H+5}\), the norm bounds the sum of the finite valuations weighted by \(\log_2 p\). Put
\[
 I_p=[p+1-\lfloor2\sqrt p\rfloor,p+1+\lfloor2\sqrt p\rfloor],\qquad D=5H+5.
\]
For an odd prime \(\ell>4\) dividing L, if \(I_p\) contains no multiple of \(\ell\), every place over p on the curve contributing that order must have \(v(R)\ge\ell\).

* Good reduction would give a multiple in the Hasse interval. The kernel of reduction on the identity component has no torsion over \(\mathbb Q_p\) here, by the formal logarithm.
* The additive case has connected order p and at most four components. The multiplicative case has connected order \(p-1\) or \(p+1\). All three numbers occur in the interval.
* Thus the multiplicative component group must have order at least \(\ell\). Its order is at most \(-v(j)\le v(R)\). This applies also to a twist through the same j.

These are the formal group and reduction results in Silverman, *The Arithmetic of Elliptic Curves*, second edition, Chapters IV §6 and VII §§2, 3, 6, including Theorem VII.6.1. Summing over all \([K:\mathbb Q]\) places over each missed prime and dividing by the degree gives the necessary condition
\[
 \ell\sum_{I_p\cap\ell\mathbb Z=\varnothing}\lfloor\log_2p\rfloor \le D .
\]
A prime surviving this inequality may still be impossible as a torsion order.

At \(p_0=104857601\), at least one place has \(v(R)\le\lfloor D/26\rfloor=63923077<p_0\). Put \(U=\max I_{p_0}=104878082\). Good reduction bounds the order by U. In the bad cases the order divides the product of the component size and the connected order. Consequently
\[
 L\mid C=2(p_0^2-1)\prod_{\ell\ \mathrm{retained}}\ell^{\lfloor\log_\ell U\rfloor}.
\]
The product uses primes through U. For the multiplicative case the extra factor \(p_0^2-1\) covers the connected order. In the additive case the connected order is \(p_0\) and the component size is at most four, coprime to \(p_0\). Prime divisors of \(p_0^2-1\) lie below U. An excluded prime cannot occur in the symbolic order even if the extra factor retains it.

### Two calculations of the surviving prime orders

For the first 128 split primes, the replay sweeps intervals of possible \(\ell\ge760000\) by writing a hit as \(a_p\le i\ell\le b_p\) where \(I_p=[a_p,b_p]\). Each p has at most one matching i for each such \(\ell\). An independent C++ check instead sieved all 5,965,134 primes in this range and tested integer quotients. Both gave the same 130 primes, sum 503,446,590 and SHA-256 of sorted little-endian 32-bit entries abf978a3af14044b4f860c368161f64545f1d9d895ace26981fbc7a0cd2ef44a.

The largest remaining prime is 10,485,949. Above \(10485949^2/16\), every Hasse interval has at least that many consecutive integers. Sieving the progression up to that cutoff gives 57,686 split primes. The remainder check \(b_p\bmod\ell>b_p-a_p\) identifies misses. Both calculations gave 50,437 remaining primes and a **905,858-bit** C. Only 17 primes at least 760,000 survived. The clustering around 10,485,760 and its simple fractions comes from the progression used to choose p.

## How much can the search use?

For the proposed split nodal certificate a prime N can only use orders dividing \(N-1=X(X-1)(X^2+1)\). The order used by the [descent proof](../../phi10/uniform.md) is X. These overlap bounds grant the construction every possible order in C.

* A shifted B has at most nine distinct prime divisors including two, since the product of the first nine odd primes exceeds the upper multiplier. A four-input B has five. Hence \(\gcd(C,X)\le 2(p_0^2-1)U^r\) with \(r=9,5\) respectively. This gives **295 and 188 bits**.
* For an odd prime power dividing \(N-1\) coprime to B, B has power-of-two order modulo that whole prime power. The last two factors are coprime at odd primes. The order either divides 128 or forces the prime to be 1 modulo 256. Just 387 retained primes meet the latter condition. Multiplying their allowed powers by \(2(p_0^2-1)U^9(B^{128}-1)\), using \(B<2^{80}\), gives **17,446 bits** as an upper bound on \(\gcd(C,N-1)\).

Direct arithmetic on the first and last recorded survivors in each list gives the following bit lengths. The bounds above cover every base in both lists.

| B | \(\gcd(C,X)\) | \(\gcd(C,N-1)\) |
|---:|---:|---:|
| 694797704281480178434048 | 76 | 247 |
| 713374297265545983033344 | 146 | 308 |
| 695188946579838621618272 | 125 | 259 |
| 715211489719297003157248 | 122 | 285 |

## Allowing larger point extensions

Keep the curves defined over K and allow a point over an extension of degree d. If its order is divisible by \(2^k\), then
\[
                        k\le48+\lfloor\log_2d\rfloor .
\]
Use the same place over \(p=p_0\) with \(v(R)<2^{26}\). Let e and f be the local ramification and residue degree with \(ef\le d\). The formal kernel has no two-primary torsion since p is odd. For \(v(j)<0\) the curve has bad reduction even after extension. Its component order is below \(2^{26}e\), and the connected order is \(p^f\) or \(p^f\pm1\). The latter have 2-valuations at most \(22+v_2(f)\), giving the claim.

For integral j, good reduction is available after adjoining \(p^{1/12}\) to \(\mathbb Q_p\). Indeed \(v(A)\ge v(\Delta)/3,\ v(B')\ge v(\Delta)/2\) for the short coefficients \(A,B'\) by the j formula. Scale by \(u=p^{v(\Delta)/12}\) so the new coefficients are \(A/u^4,B'/u^6\) and the discriminant is a unit. This totally ramified extension gives a curve over \(\mathbb F_p\) on reduction. The compositum with the point field has residue degree \(f'\le12d\).

For every possible trace \(t\in[-20480,20480]\), the replay used \(t_3=t^3-3pt,\ t_{2n}=t_n^2-2p^n\). The maximum of \(v_2(p^{12}+1-t_{12})\) over all 40,961 traces is 48. Frobenius F satisfies \(F^6=1\bmod2\) on two-torsion, hence \(F^{12}=1\bmod4\) on four-torsion. Both independent points of order four are rational over \(\mathbb F_{p^{12}}\), so its group exponent has 2-valuation at most 46.

Embed the reduced point over degree \(\operatorname{lcm}(12,f')\). An odd-degree trace down to a field containing the four-torsion preserves the order of a two-primary point, as seen on its last nonzero double. A quadratic trace \(Q+F^mQ\) to degree m divisible by 12 loses at most one power of two, as seen by first doubling down to order four. Thus \(k\le46+\max(0,v_2(f')-2)\le48+\lfloor\log_2d\rfloor\).

A least common multiple gets its maximum 2-valuation from an individual order. Supplying the full 2-part of X this way requires at least one point extension of degree at least \(2^{51380176}\) for the shifted list or \(2^{4194256}\) for the four-input list. This is a degree bound for the specified symbolic construction. It gives no lower bound on arbitrary primality tests or on the cost of representing a field implicitly.

## Offline replay

Run from this directory with assertions enabled.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_phi10_nodes.py
~~~
