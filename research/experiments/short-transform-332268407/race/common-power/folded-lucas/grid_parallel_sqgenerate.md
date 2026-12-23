# A constant primitive root for a grid of 100-million-digit labels

For \(N=1+36U^4\) with \(U=3^r2^v,\ r\ge1,\ v\ge0,\ r+v\)
odd, **five is a primitive root at every prime label**. The proposed
witness is the integer 5. The endpoint is one of two explicit cubic
polynomials in U. The test still requires a large modular power.

A second grid uses \(U=3^{52397587}(1+15j)\) for
\(0\le j<16777216\). Of these labels, **2,877,235** passed trial
division through four million. The first,
\(1+36\cdot3^{209590348}\), has 100,000,012 digits and also
has the constant witness. Its primality remains open.

[One-threaded replay](grid_parallel_sqgenerate.py) · [Previous supplied certificate](grid_parallel_sqseed.md)

## Test and witness generation

Let \(U=3^r b,\ r\ge1,\ b>0,\ U=\pm2\bmod5\) and set
\[
 I=6U^2,\quad N=1+I^2,\quad Y=3^{4r+2},\quad
 N-1=4Yb^4,\quad E=(N-1)/12.
\]
Write \(\epsilon=+1\) at \(U=3\bmod5\), and \(-1\) at
\(U=2\bmod5\). For either \(b^4<4Y\) or b a power of two, the test is
\[
 \boxed{N\text{ prime}\quad\Longleftrightarrow\quad
   2\cdot5^E=\epsilon\,3U(I-1)-I\pmod N .}
\]

To prove sufficiency define modulo N
\[
 S=(I-1)/(2U),\qquad W=(\epsilon S-1)/2,\qquad L=I W .
\]
Here \(I^2=-1,\ S^2=-3\) since \((I-1)^2+12U^2=N\).
Every prime divisor q exceeds three, so W has exact order three
and L exact order twelve at each q. The displayed test asks for
\(5^E=L\). Since \(E=b^4Y/3\), a pass forces \(5^{b^4}\) to have
order exactly \(4Y\) at every q. Indeed, raising to \(Y/3\) removes
\(4r+1\) factors of three and leaves order twelve. Thus
\(q=1\bmod4Y\). For \(b^4<4Y\), \(N<(4Y+1)^2\) excludes a composite.

For \(b=2^v\), all prime factors of E divide twelve. Consequently
\(5^E\) of order twelve forces 5 itself to have order \(12E=N-1\)
at q, so \(q=N\), without a size bound on b. The condition on U
is exactly that \(r+v\) be odd since \(3=2^{-1}\bmod5\).

## Why the endpoint is forced at a prime

Assume N prime. For the cubic character use the Eisenstein element
\[
 \pi=1-6U^2+2U\sqrt{-3}.
\]
It has norm N and is 1 modulo three. Use \(-\pi\) to meet the
primary convention of the [ternary test](grid_record_ternary_witness.md).
Five is inert. Cubic reciprocity gives
\[
 (5/(-\pi))_3= ((-\pi)/5)_3=\pi^8\bmod5 .
\]
Since \(\pi=2+\epsilon\sqrt{-3}\bmod5\), this eighth power equals
\((\epsilon\sqrt{-3}-1)/2\bmod5\). The three cube roots of unity are
distinct there. Reducing the identified unit at \(\pi\), where
\(\sqrt{-3}=S\), gives \(5^{(N-1)/3}=W\bmod N\).

For the fourth-power character use the Gaussian prime \(1+Ii\),
choosing its primary sign. The two primary factors of 5 are
\(-1+2i\) and \(-1-2i\). Quartic reciprocity has the same sign for
each factor, so the signs cancel in the product. Changing the sign
of the Gaussian prime also cancels because each local exponent is
one. Since \(I=-1\bmod5\), reduce \(1-i\) at the two factors.
At \(i=3\bmod5\) it gives the unit i, and at \(i=2\bmod5\)
it gives \(-1\). Thus \(5^{(N-1)/4}=-I\bmod N\), using
\(i=I\bmod(1+Ii)\).

Divide the cubic power by the quartic power to obtain \(5^E=IW\).
Multiplication by two clears the denominator using
\(IS=3U(I-1)\). The full-size test needs no modular square root or
inversion.

## Two size choices

**Balanced grid.** Set \(H=83048203\). For \(1\le r\le52397582\)
let \(v=H-\lfloor r\log_2 3\rfloor\), adding one if necessary
to make \(r+v\) odd. Then \(H\le\log_2 U<H+2\). The resulting
52,397,582 labels are distinct by unique factorization. They have
100,000,003 to 100,000,005 digits. The direct binary computation of
\(5^E\) costs 332,192,813 to 332,192,821 modular squarings, with
the occasional multiplication by five folded into the reduction.

**Ternary row.** Take \(r=52397587,\ b=1+15j\). All positions
have \(U=2\bmod5\) and hence use the same negative sign.
The 16,777,216 numbers have 100,000,012 to 100,000,045 digits.
A binary computation of \(5^{b^4}\) takes at most 111 squarings
since \(b<2^{28}\). The remaining \(4r+1\) cubings cost
419,180,698 modular products. Fusing the two stages into the binary
power with base five uses at most **332,192,955 modular squarings**
including production. The full-width product count falls by 20.75%
relative to the staged cubing method, counting multiplication by
five as a shift and addition. This compares two implementations on
the new family. The binary count is still close to the bit length.

## Sieve and reduced tests

At \(p\mid N,\ I^2=-1\) and \(S^2=-3\) imply \(p=1\bmod12\).
Conversely, at each such prime p, choose \(i^2=-1\) and
\(t^2=i/6\bmod p\). The latter exists since
\[
 (i/6\mid p)=(-1)^{(p-1)/4}(2\mid p)(3\mid p)=1
\]
in both classes 1 and 13 modulo 24. The four possible values
of U are \(t,-t,it,-it\). Invert \(U=3^r(1+15j)\) for j at
each root. Through four million this gives 70,633 primes with four
roots each. The SHA-256 of the survival mask, one byte per ascending
j, is
~~~
d98d7c4ba486172bd56595980be80eda63cfda13ee7dccb38779de0214074ca6
~~~
The first surviving indices are \(0,8,10,15,17,21,25,32,35,38,43,47\).
The replay checked the central label separately at every prime
through four million. The two previous odd r values, 52,397,583 and
52,397,585, gave factors 4,261 and 13 respectively at \(b=1\).

The bounded test used \(1\le r\le34,\ 1\le b\le180,\ 3\nmid b\),
enforcing the sign and size conditions. It agreed with FLINT on
1,514 labels, including 81 primes. The smooth test used
\(1\le r\le24,\ 0\le v\le18,\ r+v\) odd. It agreed on 228 labels
including 12 primes. Their union has **1,650 distinct labels and
86 primes**. The replay checked the exact order of each generated
witness at every prime and compared both power algorithms with a
separate modular exponentiation at every label.

Median CPU milliseconds for one residue, six trials in alternating
order, with \(b=706\). Both paths include producing the seed. The
timing excludes the common label and endpoint construction.

| Bits | Binary base five | Staged cubing |
|---:|---:|---:|
| 316 | 0.0465 | 0.0490 |
| 975 | 0.3680 | 0.4330 |
| 2,598 | 4.0400 | 4.7275 |

## A bound specific to the fixed seed

On a prime of the balanced grid consider any computation starting
from 5 and twelfth roots of unity. Permit free inversions, copying,
multiplication by the roots, and up to B individual multiplications
by \(5^{\pm1}\). Count one product for any other multiplication or
square. Every value is \(5^e\zeta\), \(\zeta^{12}=1\), with
\(|e|\le(B+1)2^m\) after m counted products. This follows by adding
exponents at each product, since each free unit change to e can
contribute at most \(2^m\) to the final exponent.

As 5 has exact order \(12E\), an equality between two such values
with unequal integer exponents forces \(E\mid e_1-e_2\). Hence
\[
        2(B+1)2^m\ge E .
\]
Even with \(B=2^{35}\), the binary chain is within 36 counted
products of this bound. It applies to a successful nontrivial
power equality on the actual fixed seed. Field additions, other
bases, early failure at composites, and proofs using different
relations remain outside this bound.

## Why replacing five by two fails for algebraic binomial endpoints

Suppose \(f(X)=1+kX^d,\ k>0\) integral, is irreducible over the
rationals and its field contains a primitive cube root. This includes
any formal formula for such a root in X modulo f. Then either
\[
   2\mid d,\quad k=3c^2,
   \qquad\text{or}\qquad
   4\mid d,\quad k=36c^4
\]
with c integral. Indeed f becomes reducible over
\(K=\mathbf Q(\sqrt{-3})\). By the binomial irreducibility criterion
of Capelli, either \(-1/k\) is a p-th power in K for a prime
\(p\mid d\), or \(4\mid d,\ 1/k=4z^4\) for \(z\in K\).

For odd p the norm makes \(1/k^2\) a rational p-th power, so k
itself is a p-th power, contradicting irreducibility. For two, a
square root of \(-1/k\) in K is purely imaginary, giving \(k=3c^2\).
In the exceptional case \(z^4>0\) forces z real or purely imaginary.
Real z gives reducibility over the rationals by the same criterion.
For \(z=t\sqrt{-3}\), \(k=1/(36t^4)=36(1/(6t))^4\).
The coefficients 3 and 36 force c integral by taking valuations.

At any odd prime value with \(3\mid X\), the first family has
Eisenstein norm representation \(1+V\sqrt{-3}\),
\(V=cX^{d/2}\) even and divisible by three. The second has the
representation \(\pi\) above with \(U=cX^{d/4}\). Each element is
one modulo three and one modulo two. Cubic reciprocity at the inert
prime 2 therefore forces **two to be a cube** in both cases. A
fixed base-two power cannot have the required full three-part here.

For \(1\le d\le12,\ 1\le k\le144\), the replay found 1,696
irreducible binomials. Of these, 34 gave the first form, three the
second, and 1,659 neither. To check the classification independently
it factored \(f(Z+\sqrt{-3})f(Z-\sqrt{-3})\) over the integers.
All roots of f have magnitude at most one, so the two translates
are disjoint. Their union is one Galois orbit exactly when the
degree-d field does not contain K.

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqgenerate.py
~~~
