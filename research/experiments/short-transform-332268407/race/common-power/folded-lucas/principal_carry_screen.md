# A deterministic carry screen shared across three candidate lists

Take \(X=2^{250000000}\). One integer C given by **28 binomial coefficients and a power of two** satisfies
\[
 \operatorname{lcm}(1,\ldots,X)\mid C,\qquad
 q\mid C,\ q\text{ prime}\ \Longrightarrow\ q\le X.
\]
Thus every \(X<n\le X^2\) is prime exactly when \(\gcd(n,C)=1\). This interval includes the 7,630,497 current [Mersenne exponents](principal_mersenne_words.md), the 4,798,529 [small-multiplier Proth labels](principal_onenorm.md) and the 8,425,946 [primorial Proth labels](principal_factorial_batch.md). The same integer works on all 20,854,972 list entries. The construction also works at intermediate cutoffs to eliminate only the candidates with a factor below or at that cutoff.

The short description reduces the [full dyadic product](proth_dyadic.md) from 250,000,000 coefficients to 28. Direct construction still takes exponential space in the cutoff bit length. In a benchmark through \(2^{21}\), multiplying the primes was faster. A separate implementation of Hanson's factorial ratio achieved a smaller integer. [Reproducible calculations](principal_carry_screen.py) · [Related random signed binomial test](proth_eta_one.md)

## Doubling the number of scales covered

For \(X=2^b,\ b\ge1\), start with \(\binom X{X/2}\) and \(t=1\). While \(2t<b\), append
\[
 \binom{2^{b-t}}{2^{b-2t}}
\]
and double t. Write T for the final value. Multiply all the terms and shift left by \(b-T\) bits to obtain C. This uses \(\lceil\log_2 b\rceil\) binomials for \(b\ge2\), with \(b/2\le T\le b\). The sequence of upper and lower arguments is a telescoping chain, so the product before shifting is also a multinomial coefficient.

Fix any integer \(2\le d\le X\). A binomial \(\binom UV\) contributes at d when the least nonnegative residues satisfy \(V\bmod d>U\bmod d\). This contribution is exactly
\[
 \lfloor U/d\rfloor-\lfloor V/d\rfloor-\lfloor(U-V)/d\rfloor=1 .
\]
Whenever no term up to t contributes, the invariant is
\[
       2^t (2^{b-t}\bmod d)<d .
\]
The first term gives precisely the absence of a carry when doubling the residue of \(X/2\). In a subsequent term let \(U=2^{b-t}=2^t V\) and \(v=V\bmod d\). If the term also fails to contribute then \(v\le U\bmod d\), so \(2^t v<d\). Hence \(U\bmod d=2^t v\), proving the next invariant.

At termination \(2^{b-T}\le2^T\). If \(d>2^T\), the invariant now says \(X<d\), impossible. Otherwise it says \(2^{b-T}\bmod d=0\). Conversely any divisor of \(2^{b-T}\) misses every term. In particular every odd prime power through X has at least one contribution. Legendre's factorial valuation sums those contributions at \(d=q^j\) for a given prime q, supplying every needed power simultaneously. At two, the binomial with arguments \(2^u,2^v\) has valuation \(u-v\), so the chain gives exactly T before the shift. All factorial arguments are at most X, proving the upper bound on prime divisors.

## A historical comparison

Denis Hanson used the Sylvester sequence to bound the least common multiple in 1972. Put \(D_0=1,\ a_i=D_{i-1}+1,\ D_i=D_{i-1}a_i\), giving \(a_i=2,3,7,43,1807,\ldots\). Keep all k values at most X. His integer is
\[
 H=\frac{X!}{\prod_{i=1}^k\lfloor X/a_i\rfloor!}.
\]
For \(d\le X\), put \(y=\lfloor X/d\rfloor\ge1\). The valuation contribution is \(y-\sum_i\lfloor y/a_i\rfloor\ge1\) since \(\sum_i 1/a_i=1-1/D_k<1\). This proves the same LCM coverage and support. [Hanson, *On the Product of the Primes*, Canadian Mathematical Bulletin 15, pp. 33–37](https://doi.org/10.4153/CMB-1972-007-7)

One can compute H with \(k-1\) binomial coefficients by successively taking groups of size \(\lfloor X/a_i\rfloor\) from the remaining total. After the first \(k-1\) groups, divide the factorial of the remainder by the last group factorial via at most k ordinary factors. Indeed the total leftover is less than \(X/D_k+k\le1+k\). The proof that counts the terms needs only \(2^{43}<D_6<2^{44}\) and
\[
 D_6^{2^j}\le D_{6+j}<(2D_6)^{2^j}.
\]

| Cutoff exponent b | Dyadic chain | Hanson binomials | Last dyadic exponents \(u,v\) |
| ---: | ---: | ---: | ---: |
| 166,096,418 | 28 | 27 | 98,987,554 and 31,878,690 |
| 166,096,454 | 28 | 27 | 98,987,590 and 31,878,726 |
| 250,000,000 | 28 | 28 | 182,891,136 and 115,782,272 |

## Independent controls and practical cost

For \(b=1,\ldots,15\), direct integer binomials and FLINT agreed. The carry calculation checked 65,519 modulus positions, including composites. It matched the power-of-two exception exactly. Both constructions covered all 7,709 required prime valuations in these runs. The gcd decision agreed with independent primality classification on 1,559 primes and 9,983 composites. At \(b=21\) both integers were divisible by the 3,025,638-bit LCM assembled independently from 155,611 prime powers.

There is a prize-size control with a known divisor. Put \(q=2^{136279841}-1\) and \(n=q^3\), so \(2^{250000000}<n<2^{500000000}\). Since \(2^j\bmod q=2^{j\bmod136279841}\), exactly the last binomial contributes a carry at q. Its upper exponent reduces to 46,611,295 and its lower exponent to 115,782,272. This checks the decision using the supplied factor. Full integer arithmetic verified the analogous example at \(q=8191,\ b=21\). [Published Mersenne prime](https://www.mersenne.org/primes/?press=M136279841)

Median generation times over five trials in CPU milliseconds on one low-priority thread with Python 3.12 and python-flint 0.9.0.

| b | Short dyadic chain | Full dyadic product | Hanson | Primorial |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 0.699 | 0.524 | 0.461 | 0.218 |
| 19 | 8.207 | 7.977 | 7.568 | 3.448 |
| 21 | 45.699 | 43.065 | 37.915 | 19.355 |

At \(b=21\), these occupy 3,615,546, 4,194,180, 3,274,823 and 3,023,363 bits respectively. For both short constructions the first binomial is at least \(2^X/(X+1)\). Even that one term takes more than \(2^{b-4}\) bytes in dense binary at target b. Its lower factorial has \(2^{b-1}\) terms and includes every possible smaller prime through that point. Inverting it modulo an input cannot handle precisely the cases where it shares a factor. A viable shortcut would have to compute a projection of the binomial or of the resulting gcd without either expansion. The number of terms alone provides no search-time gain.
