# A fixed point with one large order factor

The index **11,922,315** gives a **100,000,088-digit candidate** with no prime divisor through **1,073,741,824**. Its primality is open. An earlier candidate passed through 33,554,432 before the screen found the divisor **382,347,481**. The row symmetry gives an explicit candidate and a simple route to a proof. The remaining modular power still spans 332 million bits. [Offline replay](grid_parallel_pelldiagonal.py) · [Pell rows](grid_parallel_pellrows.md)

## Localizing the exchange

For odd \(Y>0\), take all positive odd \(z,x,y\) with
\[
 z^2+x^2+8y^2=2Y^2,\qquad z^2=9\bmod16.
\]
Then \(x^2=1\bmod16\). Of \((z+x)/2,|z-x|/2\) one is odd, say \(u\), and the other is twice an odd \(w\) since \(z,x\) are in different signed classes modulo eight. Thus
\[
 u^2+4w^2+4y^2=Y^2,\qquad
 \{z,x\}=\{u+2w,|u-2w|\}.
\]
The two recovered squares differ by \(8uw=8\bmod16\), so the residue condition selects \(z\) uniquely.

At fixed \(u\), swapping \(w,y\) pairs all points except the single possible solution \(Y^2=u^2+8w^2\). The full row parity therefore equals the positive odd representation parity of \(Y^2\) by that form. On 400 odd rows through 799, all 5,550 nonempty slices agreed with the fixed-point rule. Restricting to \(z<Y\) changed 147 row parities.

The same label can occur at another \(u\). For \(b=3\) or \(243\), take \(Y=2b^2+1,\ u=2b^2-1,\ z=u-2b\). The equation \(w^2+y^2=2b^2\) forces \(w=y=b\) by descent modulo three. At \(b=3\) the label is the prime 601. At \(b=243\) the label is \(673\cdot20{,}895{,}097\). Its two \((x,y)\) pairs are \((118583,243)\) and \((109513,16083)\). Only the first belongs to the selected slice.

## Choosing a primitive fixed point

In a primitive fixed solution, \(u^2+2(2w)^2=Y^2\). The coprime integers \((Y+u)/2,(Y-u)/2\) have product \(2w^2\), so they are an odd square and twice an odd square. Thus \(Y=a^2+2b^2,\ u=|a^2-2b^2|,\ w=ab\) with \(a,b\) odd coprime. This forces \(Y=3\bmod8\). On the companion row with coefficient 16 the direct \(z,x\) swap has the same fixed equation, but the selected rows there have \(Y=1\bmod4\). Their fixed points are imprimitive and give a common square divisor in the label.

For \(t\ge5,\ t=5\bmod8\), choose
\[
 a=t^3+4t^2-t-1,\qquad b=(t^3+7t^2-2t)/2.
\]
Then \(2a-3b=(t^3-5t^2+2t-4)/2>0\) and \(2b-a=3t^2-t+1>0\). Set
\[
 u=a^2-2b^2,\qquad z=u+2ab,\qquad x=2ab-u,\qquad y=ab .
\]
All are positive, \(Y-z=2b(2b-a)>0\), and \(a+b=0\bmod4\) gives \(z=(a+b)^2-3b^2=5\bmod8\). Expanding the coordinates gives two representations of the same label.
\[
 n=2Y^2-z^2=x^2+8y^2=[a(a-2b)]^2+[2b(a+b)]^2 .
\]

An odd common prime of \(a,b\) divides their polynomial resultant \(|\operatorname{Res}(a,2b)|=159=3\cdot53\). A common factor of \(a,b\) or divisibility of \(a+b\) by three makes \(n\) divisible by 3 or 53. Once these checks pass, the first imaginary representation has coprime coordinates and the second has gcd \(\gcd(3,a+b)=1\). Also \(\gcd(Y,z)\) divides six by the expression for \(Y-z\), hence equals one. Every prime divisor of \(n\) sees both \(-1\) and \(-2\) as squares. It is therefore 1 modulo eight.

## A power of five in the order

Writing \(T=a-b\) gives
\[
 n=T^4+2T^2b^2+16Tb^3+17b^4 .
\]
The terms of degrees one through three cancel. More explicitly,
\[
 4(n-1)=t^4(t^4D+E),\qquad
 D=9t^4+216t^3+1902t^2+6744t+5009,\quad
 E=-12288t^3+3068t^2+1360t-516 .
\]
In particular \(t^4\mid n-1\). FLINT checked the expansion and irreducibility of the degree-twelve polynomial \(4n\).

Take \(t=5^k\) with odd \(k\), \(t\ge4096\), and \(F=2t^4\). A certificate is a base \(c\) with
\[
 v=c^{(n-1)/5}\bmod n,\qquad v^5=1\bmod n,\qquad \gcd(v-1,n)=1 .
\]
For each prime divisor of \(n\), the order of \(c\) contains the entire five-part of \(n-1\). The divisor is odd, so it is 1 modulo \(F\). For \(t\ge100\), \(3t^6/2<Y<2t^6\), whence \(n<F^3\). A composite must therefore be \((1+iF)(1+jF)\) with positive \(i,j\). Then \(ij<F\) and \(i+j<F\) since \(i+j\ge F\) implies \(ij\ge F-1\) and \(n\ge F^3+1\).

Write \((n-1)/F=Fh+s,\ 0<s<F\). Here \(D=8\bmod16\), so
\[
 h=(D-8)/16,\qquad s=t^4+E/8,\qquad
 2s-1<4h<4s-4 .
\]
Indeed \(9t^4<D-8<10t^4\) and \(5t^4/8+1<s<t^4\) from \(t\ge4096\). Thus \(s^2-4h\) lies strictly between \((s-2)^2\) and \((s-1)^2\). A split would give the square \((i-j)^2\). For a prime, four fifths of nonzero bases work by cyclicity.

For the 636 reduced inputs \(t=21,29,\ldots,5101\), the replay uses the same [discriminant test](grid_circle_certified.py) with all prime divisors of \(t\) and tries bases 2 and 3. It certified the 20 primes identified independently by FLINT and accepted zero composites. At \(t=101\), base two certifies \(3{,}192{,}199{,}191{,}960{,}113{,}444{,}426{,}377\).

## Does the fixed point improve the yield?

For 16,384 new parameters \(t=5125+40i\) with \(0\le i<16384\), compare the diagonal label with its two neighbors \(n\pm16t^4\). All three are 9 modulo 16 and 1 modulo \(2t^4\). Remove labels divisible by any prime through 4,096. FLINT classified the remaining labels, and order certificates independently proved all 871 primes.

| Label | Survivors | Primes |
|---|---:|---:|
| \(n-16t^4\) | 3,117 | 306 |
| \(n\) | 3,095 | 284 |
| \(n+16t^4\) | 3,145 | 281 |

The diagonal yielded 9.18% against 9.37% for the neighbors combined. These measurements cover the reduced progression. The prize-size powers of five are a much sparser sequence and their yield remains unknown.

## Checking the first six eligible odd indices

The degree-twelve leading term is \(9t^{12}/4\). At the listed indices and the previous odd index the error in \(n/t^{12}\) is below \(10^{-30}\) by summing the absolute lower coefficients divided by \(4t\). Arb bounds on the logarithms put \(k=11{,}922{,}303\) below the threshold.

| \(k\) | Digits | First divisor found |
|---:|---:|---:|
| 11,922,305 | 100,000,004 | 17 |
| 11,922,307 | 100,000,021 | 382,347,481 |
| 11,922,309 | 100,000,037 | 53 |
| 11,922,311 | 100,000,054 | 17 |
| 11,922,313 | 100,000,071 | 17 |
| 11,922,315 | 100,000,088 | Clear through \(2^{30}\) |

The replay screens every odd prime through 65,536 and checks the product of the hits against an independent gcd with the odd primorial. Above that it sieves \(8i+1\) in blocks, accounting for 13,598,631 primes in this class through \(2^{30}\), including the small ones. It compares the polynomial and coordinate residues for every tested prime, repeats one modular power per block independently, and checks each reported divisor modulo its square. At \(k=11{,}922{,}307\), for \(p=382{,}347{,}481\) the residue is \(361{,}713{,}354p\bmod p^2\).

I also constructed the full integer from \([a(a-2b)]^2+[2b(a+b)]^2\) with GMP. Its 332,193,100 bits, gcd with the primorial through \(2^{20}\), and the discriminant inequalities checked directly. Its minimal big-endian byte string has SHA-256 fa9e99ed0a52058c501aec37844f294619ce9d33aa079bf04b9f486e8ab30401.

The exponent \((n-1)/5\) calls for 332,193,096 squarings and 166,091,909 multiplications by the base in ordinary left-to-right binary powering. The cost of multiplying by a small base depends on the implementation. The full modular power remains unevaluated.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with gmpy2==2.3.2 --python 3.12 python -B -u grid_parallel_pelldiagonal.py
~~~
