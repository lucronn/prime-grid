# How much of a two-base norm certificate comes from the bases?

For \(t=2^{23}\), every coprime pair \(912987\le B\le1210784,\ 1<C<B\)
gives
\[
 x=B^t,\quad y=C^t,\quad n=x^2-xy+y^2 .
\]
Write \(P(k)\) for the largest divisor of k with all prime divisors in
\(6BC\), counting every available power. The following bounds hold
simultaneously over the entire range.

| Quantity | Bound |
|---|---:|
| \(P(n-1)\) | \(<2^{308}\) |
| \(P(n+1)\) | \(2\) exactly |
| \(P(n+1-\tau)\) for each of \(\tau=\pm(2x-y),\pm(2y-x),\pm(x+y)\) | \(<2^{536}\) |

In the [single-base family](grid_affine_word_search.md), \(C=1\)
gives \(B^t\mid n-1\) and \(B^t>\sqrt n\). With \(C>1\) even the
[cubic order test](grid_circle_certified.md#an-order-test-from-the-spacing)
needs a known part exceeding \(n^{1/3}>2^{110730936}\). The six
orders in the last row are the possibilities for elliptic curves
with Eisenstein complex multiplication at a prime label. Their
known parts from the same primes also fall far short of the usual
elliptic certificate threshold \((n^{1/4}+1)^2\).
These bounds concern certificates using factors supported on \(6BC\).
They determine no individual candidate's primality.

[Finite verification and reduced controls](grid_affine_homogeneous.py)

## What carries over from the single base

Since \(0<y/x<1\), \(n\ge3B^{2t}/4>10^{100000000}\), checked with
interval logarithms. Every prime divisor p of n is coprime to BC
and distinct from two and three. In the residue field at p, \(B/C\)
has order \(6t\). Indeed its tth power is a root of \(Z^2-Z+1\),
hence has order six, and t is a power of two. The transform variable
\(X=B/C\) thus satisfies \(X^{2t}-X^t+1=0\bmod n\). The forced
order \(6t\) is already covered by the first row of the table.

Let \(\omega^2+\omega+1=0\). Then \(n=N(x+y\omega)\), with N the
Eisenstein norm. At a prime label, Frobenius for a j-invariant-zero
curve has norm n in this ring. By unique factorization it is
\(x+y\omega\) or its conjugate, times a unit. The six possible
group orders are therefore \(N((x-i)+(y-j)\omega)\) with
\[
 (i,j)\in\{(\pm1,0),(0,\pm1),(1,1),(-1,-1)\}.
\]
This gives the six traces in the table.
[CM argument](grid_eisenstein_curve.md#why-every-prime-passes-the-annihilation-check)

## Odd primes in either base

Fix \(M=1210784\). Suppose \(p\ge5\) divides one base, and let U
be the other. Modulo \(p^t\) the corresponding coordinate vanishes.
Thus \(n-1=U^{2t}-1\bmod p^t\). Also p cannot divide \(n+1\),
since \(U^{2t}=-1\bmod p\) would require order \(4t>p-1\).

Set
\[
 r_p=2^{v_2(p-1)}\gcd(3,p-1),\qquad
 E_p=\max_{2\le U\le M} v_p(U^{r_p}-1).
\]
The exponent \(r_p\) divides \(6t\), and every element of order
dividing \(6t\) modulo p has order dividing \(r_p\).
Since \(p\nmid6t\), whenever p divides \(U^{6t}-1\) the valuation
is the same as for \(U^{r_p}-1\), by the geometric series quotient.
In particular \(v_p(U^{2t}-1)\le E_p\).

The six CM orders reduce modulo \(p^t\) to one of
\[
             (U^t\pm1)^2,\qquad U^{2t}\pm U^t+1.
\]
Each unsquared factor divides \(U^{6t}-1\). Consequently their
valuations are at most \(2E_p\). All these upper bounds are below t,
so the valuations determined modulo \(p^t\) are exact.

### Computing all the local maxima

Let k be the least positive integer with \(p^k>M\). The value
\(U=p^{k-1}-1\) attains \(k-1\) since \(r_p\) is even and prime
to p. To exceed this bound U must be a root of
\(Z^{r_p}=1\bmod p^k\). Each residue has at most one representative
in the allowed interval. The unit group is cyclic. The replay picks
an element whose \(r_p/2\) power is minus one, and whose \(r_p/3\)
power differs from one whenever three divides \(r_p\), by raising
a unit to \(\varphi(p^k)/r_p\). Its powers list every root once.

Across all primes from five through M this visits **4,053,932**
roots. Only **2,344** fall in the interval. Successive higher powers
of p give the exact valuations for these. The entire list above four is

| p | 5 | 7 | 11 | 13 | 17 | 19 |
|---|---:|---:|---:|---:|---:|---:|
| \(E_p\) | 9 | 7 | 5 | 6 | 6 | 5 |

Hence
\[
 \prod_{\substack{p\mid BC\\p\ge5}} p^{E_p}
 \le (BC)^4\prod_{E_p>4}p^{E_p-4}
 \le M^8\cdot10941452396875=H<2^{205}.
\]
The CM orders take at most \(H^2\) from these primes.

## Powers of two and three

The exact maxima of \(v_2(n-1)\) and \(v_3(n-1)\) are respectively
**63** at \((1048577,1048575)\) and **25** at
\((1178759,861638)\). Since \(n=1\bmod 12\), the contribution to
\(n+1\) is exactly two.

If one base is even, lifting the exponent at the other odd U gives
\(v_2(U^{2t}-1)=24+\max(v_2(U-1),v_2(U+1))\le44\).
For two odd bases write
\[
                 n-1=(BC)^t-1+(B^t-C^t)^2 .
\]
The last term has valuation at least 50. The first has valuation
\(23+\max(v_2(BC-1),v_2(BC+1))\). For a total valuation at least
50 we must therefore have \(C=\pm B^{-1}\bmod 2^{27}\).
This gives only 1,961 admissible pairs. Direct evaluation modulo
\(2^{64}\) excludes zero and gives the stated maximum.

If three divides one base, the other U gives
\(v_3(U^{2t}-1)=v_3(U^2-1)\le12\). Otherwise \(x,y=1\bmod3\).
For \(3^{13}\mid n-1\) the equation in y has the unique branch
\[
                 y=(x+\sqrt{4-3x^2})/2\bmod 3^{13}
\]
where the square root equals one modulo three. The subgroup
congruent to one modulo three has order \(3^{12}\). Raising to
\((3^{12}+1)/2\) gives this root. Raising y to the inverse of t
modulo \(3^{12}\) and taking both signs gives every possible C.
Since \(3^{13}>M\), only 180,937 admissible pairs remain. The
replay keeps the matches modulo \(3^{20}\) and computes their
valuations modulo \(3^{32}\), again excluding zero.

For a CM order let \(A=x-i,\ D=y-j\). At two the norm's
valuation is \(2\min(v_2(A),v_2(D))\) by reduction modulo two.
At three it is at most \(2\min(v_3(A),v_3(D))+1\), since after
removing common powers the norm is \((A+D)^2-3AD\) and a multiple
of three is then divisible just once. At least one of i,j is
nonzero. For \(2\le U\le M\), lifting gives
\(v_2(U^t\pm1)\le43,\ v_3(U^t\pm1)\le12\).
This gives the final bounds \(P(n-1)\le2^{63}3^{25}H\) and
\(P(n+1-\tau)\le2^{86}3^{25}H^2\).

## Reduced checks

For \(t=128,\ 8\le B\le80\) all 1,875 admissible pairs passed
the direct order and local checks, including 20,508 valuations
across the six CM orders. Exhaustive powers for all \(2\le U\le80\)
agreed with the local root enumeration at every prime in range.
The complete one-thread replay took 0.89 CPU seconds in one run.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_homogeneous.py
~~~
