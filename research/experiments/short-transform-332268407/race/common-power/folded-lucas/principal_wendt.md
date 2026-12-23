# One resultant for a batch of Proth candidates

A single integer depending only on D certifies any prime it detects in the family \(N=1+2hD<(D-1)^2\). For the 100-million-digit search range the full criterion detects every prime by a character-sum bound. Its exact size is prohibitive. The tested version using six small factors of that integer certified **64 of 129 primes in 1,696 candidates**, with zero false positives. It took about 62 times as much CPU time as testing every candidate directly.

[Replay](principal_wendt.py) · [Coefficient experiment](principal_binomial.md)

## Shared criterion

For D a power of two at least 8, define a signed variant of Wendt's determinant
\[
 W_D=\operatorname{Res}_X(X^D+1,(1-X)^D+1).
\]
If \(\gcd(N,W_D)>1\), N is prime. Indeed a common prime divisor q gives \(x+y=1,\ x^D=y^D=-1\) over an algebraic closure modulo q. For composite N, \(q\not\equiv\pm1\bmod D\) by the cofactor bound. Some power of q is then \(1+D\bmod 2D\), so the corresponding Frobenius sends both x and y to their negatives and fixes 1, impossible in odd characteristic.

For prime p with \(p-1=2hD\), the D roots form a multiplicative coset of index \(2h\). The number of ordered pairs in this coset adding to 1 is at least
\[
 \frac{p-2}{4h^2}-\sqrt p .
\]
To see this, expand each coset indicator as the average of its defining characters, extended by zero at zero, with phases of absolute value one. The two trivial characters contribute \(p-2\) before division. Every other Jacobi sum has magnitude at most \(\sqrt p\). A positive lower bound forces \(p\mid W_D\). It holds throughout \(D=2^{332192806},1\le h<2^{30}\), though it can fail on much smaller inputs.

## Reducing the determinant

For each x with \(x^D=-1\), factor \((1-x)^D+1\) over all y with \(y^D=-1\). The ratio \(z=y/x\) ranges over the D-th roots of unity. Multiplying over x first gives
\[
 W_D=\prod_{z^D=1}(1+(1+z)^D)
     =(1+2^D)\prod_{B=4,8,\ldots,D} R_B^2 .
\]
Here B runs over powers of two. The terms at 1 and \(-1\) give \(1+2^D\) and 1. Pairing inverse roots of exact order B gives \(T=z+z^{-1}\), and
\[
 R_B=\operatorname{Res}_T\left(C_{B/4}(T), 1+\epsilon_B(2+T)^{D/2}\right),
 \quad C_1(T)=T,\quad C_{2j}=C_j^2-2 .
\]
The sign is negative for \(B=D\) and positive otherwise, from \(z^{D/2}\). The polynomial \(C_{B/4}\) has the \(B/4\) distinct traces as roots. For example, \(R_4=1+2^{D/2}\).

The replay builds \(C_{B/4}(T-2)\), then squares its roots \(\log_2 D-1\) times. For a monic degree-n polynomial \(F(X)=E(X^2)+XO(X^2)\), the monic polynomial of squared roots is \((-1)^n(E(T)^2-TO(T)^2)\). A final evaluation at \(-\epsilon_B\) with sign \((-\epsilon_B)^n\) gives \(R_B\). All of these operations work modulo the product of the batch candidates, including when some candidates share factors.

## One sufficient section

A primitive B-th root z with \(1+z\) of order \(2D\) suffices to give \(p\mid R_B\). Among nonzero field elements the primitive B-th roots form a coset of index \(2(p-1)/B\). Applying the preceding Jacobi estimate to \(-z\) and \(1+z\) gives at least
\[
 \frac{(p-2)B}{4h(p-1)}-\sqrt p
\]
such choices. For \(M=332192807,\ D=2^{M-1},\ 1\le h<2^{30}\) take \(B=2^{166096451}\). Indeed \(p<2^{M+30}\) and \((p-1)/(p-2)<1+2^{-20}\), which make the lower bound positive. Thus one section suffices uniformly. Its polynomial still has degree **\(2^{166096449}\)**. This is a sufficient choice from the estimate, with no claim of minimality.

The uncompressed integer is also enormous. For \(B<D\) all factors of \(R_B\) in the real trace product are at least one. Each odd \(1\le k\le B/6\) gives a distinct trace \(2\cos(2\pi k/B)\ge1\), hence a factor at least \(3^{D/2}\). There are at least \(\lfloor B/12\rfloor\) such traces. Computing residues avoids expanding that integer, but the tested polynomial implementation still needs the degree and the root-squaring chain.

## Scaled measurements

For \(D=8,\ldots,512\) over powers of two, test all \(1\le h<D/2-1\). The full expression found 70 of 98 primes over 494 inputs. All hits were prime. Every section agreed with an independent resultant calculation, and the full integer agreed with the original two-polynomial resultant through \(D=256\). For every prime, explicit enumeration of the D roots reproduced exactly the set of orders B contributing to the hit.

| D | Inputs | Primes | Full hits | Bits of \(W_D\) | Shared ms | Direct ms |
|---:|---:|---:|---:|---:|---:|---:|
| 32 | 14 | 6 | 3 | 478 | 0.038 | 0.009 |
| 64 | 30 | 8 | 5 | 1,910 | 0.075 | 0.022 |
| 128 | 62 | 13 | 9 | 7,637 | 0.219 | 0.044 |
| 256 | 126 | 24 | 18 | 30,546 | 1.131 | 0.095 |
| 512 | 254 | 44 | 32 | 122,182 | 7.982 | 0.192 |

The modular test used 53 batches \(D=2^t,\ 12\le t\le64\), each with odd \(1\le h<64\). This avoids counting the same integer twice. Each batch used one product modulus. Running cumulative counts over the 129 primes gave the following results.

| Highest order included | 1 | 4 | 8 | 16 | 32 | 64 |
|---|---:|---:|---:|---:|---:|---:|
| Primes certified | 0 | 6 | 15 | 28 | 45 | 64 |

FLINT primality and direct Proth tests agreed on all 1,696 labels. Direct evaluation at the small roots of unity reproduced the active orders at every prime. One low-priority CPU run took 105.3 ms for the modular batches and 1.71 ms for all direct Proth tests, excluding the independent checks. These timings compare the implementations at small sizes. Neither the timings nor the hit rates estimate prize-size performance. The small-order test leaves misses unresolved, and its power chain still requires about M steps at prize size.
