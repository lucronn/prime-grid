# Shared prime indicators from an Euler product

A binary series with a quadratic equation supplies a shared calculation for all the Proth labels. Its direct implementation agrees with the [quadratic checksum](principal_xor.md) wherever both were run. Removing unwanted terms through their positions was much faster than expanding the product on small inputs. At exponent 17 it still took 573 times the CPU time of the direct Proth tests. Two explicit prime powers rule out a short linear recurrence for the entire resulting stream.

Testing a new interval of the calculation on the real list found **six new composite labels**. Ordinary trial division on the other residue class found **five more**. The complete prime cutoff is now **17,184,157,149**. Of the original 67,108,864 labels, 62,309,850 are proven composite, 440 are set aside and **4,798,574 are eligible**. No full-scale prime test was run.

[Reproduction and updated mask](principal_euler.py) · [Previous mask](proth_diffusion_cm.md)

## From one series to the whole list

Over the binary field put
\[
 D(X)=\frac{X^5}{1+X^6},\qquad G(X)=\sum_{j\ge0}D(X^{2^j}),\qquad F(X)=1+G(X).
\]
Thus \(G^2+G=D\), and \(XF'/F=D/(1+G)=G\). Write
\[
 F(X)=\prod_{d\ge1}(1+X^d)^{b_d},\qquad b_d\in\{0,1\}.
\]
The lowest remaining positive exponent forces its factor, so such a product exists uniquely. At odd n the logarithmic derivative gives
\[
 \sum_{d\mid n} b_d=[n=5\bmod 6]\pmod2.
\]
For n coprime to six the right side is the parity of the number of prime factors that are 2 modulo 3, counted with multiplicity. Hence the odd indices with \(b_d=1\) coprime to three are exactly the powers \(p^a\) of primes \(p=5\bmod6\). For all odd indices the additional terms are \(3p^a\) for those same powers. Indeed, on a multiple of three each listed prime power contributes twice to the divisor sum. Uniqueness follows by induction on n.

Take \(W=2^m,\ m=332192807,\ k=2+3t,\ n_t=1+kW\), with \(0\le t<2^{26}\). The existing sieve ensures each divisor greater than one exceeds \(2^{34}\). A proper divisor is below \(W/64\), and the [proper-power argument](principal_xor.md) excludes every proper power as a label. Thus at an eligible position the exact primality bit is
\[
 b_{n_t}=1+[X^{n_t}]R(X),\qquad
 R(X)=\sum_{\substack{q=p^a<W\\p=5\bmod6}}\frac{X^q}{1+X^q}.
\]
This removes all earlier odd Euler factors that can affect the coefficient. The terms at multiples of three never enter. For a prime the sum is empty. A composite has an odd number of selected prime powers among its proper divisors. The XOR of k over the positive positions agrees with the bits starting at m of the quadratic checksum combined across the labels, since a proper prime power contributes nothing to those bits.

## Skipping coefficients and trying shared products

One term at q toggles every position
\[
 t=(-2^{-m}-2)3^{-1}\pmod q .
\]
This computes all requested positions by a progression for each q. In the small checks the input sieve removed primes through three times the list length. Direct division of the formal series used the identity \(1/(1+X^j)=\prod_{a\ge0}(1+X^{2^a j})\). The odd indices obtained by formal division agreed through 47,105 with the prime powers and their triples. Combined checksums at exponents 7, 9 and 11 gave 12, 23 and 20, respectively, matching the independent square-residue sums.

| Exponent | Eligible | Prime | Expand F, CPU ms | Requested positions, CPU ms | Direct Proth, CPU ms |
|---:|---:|---:|---:|---:|---:|
| 7 | 3 | 3 | 0.611 | 0.019 | 0.00059 |
| 9 | 3 | 1 | 6.434 | 0.037 | 0.00082 |
| 11 | 3 | 1 | 80.250 | 0.105 | 0.00087 |
| 13 | 8 | 6 | — | 0.378 | 0.00302 |
| 15 | 11 | 5 | — | 1.334 | 0.00464 |
| 17 | 19 | 13 | — | 4.834 | 0.00844 |

All 47 eligible positions agree with Proth testing and FLINT primality. The projected calculation includes the small sieve for generating q. The direct test column averages 100 repetitions. All methods start with the same candidate selection.

For the fresh interval \(17183108573<q\le17184157149\), a prime power dividing an eligible number must have exponent one, because its prime base exceeds \(2^{34}\). The interval contains 44,553 primes, of which 22,356 enter R. Each is larger than every k. For a block of these primes with product Q, compute
\[
 A=((Q-1)/2)^m\bmod Q .
\]
As m is odd this is \(-2^{-m}\) at each q. The only possible k is the least residue of A modulo q. This shares a single modular power between all primes in the block.

| Primes per power | Median projection CPU ms, three runs |
|---:|---:|
| 1 | 6.742 |
| 2 | 12.548 |
| 4 | 9.614 |
| 16 | 7.228 |
| 64 | 13.234 |
| 256 | 30.821 |

All versions found identical positions. The added cost of constructing Q and reducing A exceeded the savings in the number of powers. The timing covers projection after generating the primes. The full replay with verification took 1.98 seconds elapsed on a low-priority CPU thread and peaked below 129 MB.

## Verified exclusions

The segmented sieve and a separate FLINT primality pass agreed on every prime in the interval. Independent positive powers \(2^{q-1-m}\bmod q\) reproduced all 175 raw matches. There were 90 at primes 2 modulo 3 and 85 at primes 1 modulo 3. Eleven were still eligible. Each had multiplicity one by a direct power modulo \(q^2\), and no raw hit was in the square special cases.

| t | Prime divisor q | q modulo 3 |
|---:|---:|---:|
| 63,810,049 | 17,183,138,867 | 2 |
| 239,469 | 17,183,266,159 | 1 |
| 36,290,396 | 17,183,297,267 | 2 |
| 55,994,971 | 17,183,306,891 | 2 |
| 2,240,531 | 17,183,347,231 | 1 |
| 64,606,323 | 17,183,447,819 | 2 |
| 22,400,905 | 17,183,578,499 | 2 |
| 54,010,988 | 17,183,618,197 | 1 |
| 56,079,033 | 17,183,650,961 | 2 |
| 33,586,703 | 17,183,802,121 | 1 |
| 38,786,243 | 17,183,942,011 | 1 |

The function euler_mask() reconstructs the new low-bit-first mask, checks the factors and verifies the SHA-256 digest
~~~text
1d47aeb9eaab40783b050cb537734637c79cfe913080a7a26016fc07bf25e51e
~~~

## Why an ordinary recurrence for the entire series is expensive

Consider the whole unbounded series after extracting the subsequence \(1+(2+3t)W\) of R. Each q gives an indicator of one class modulo q, hence a generating function \(Z^c/(1+Z^q)\) with \(0\le c<q\). For \(q>W/2\), each primitive q-th root is a simple pole that no other summand can cancel. The prime powers below use \(a=9491223\). The script verifies primality and the sizes by interval arithmetic.

| p | \(\log_2(p^a/W)\) | \(\varphi(p^a)/W\) | \(-2^{-m}\bmod p\) |
|---:|---:|---:|---:|
| 34,359,742,883 | −0.20069580 | 0.87013081 | 14,990,502,445 |
| 34,359,742,919 | −0.18634919 | 0.87882683 | 10,434,502,884 |

These poles force the reduced denominator degree above \(1.74W\). They also force the W ordinary sections \(\sum_{j\ge0}[X^{Wj+r}]R(X)Z^j\) with \(0\le r<W\) to be independent. A simple geometric term \(c/(1-\lambda X)\) becomes \(c\lambda^r/(1-\lambda^W Z)\). The power W permutes the odd-order roots. A dependency would give a polynomial in \(\lambda\) of degree below W vanishing on more than W distinct points.

Both last-column multipliers exceed the actual range, so both particular powers can be skipped on the finite list. The bound concerns the full sequence. A useful further reduction would need to skip whole classes of moduli before calculating their individual positions. Enumerating the entire range in R costs exponentially more than the direct tests.
