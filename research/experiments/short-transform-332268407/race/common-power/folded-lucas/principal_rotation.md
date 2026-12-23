# Rational chords in the prime search

Two checks found **11 distinct composites** among the 30,335,808 numbers that survived trial factors through \(2^{18}\). A shared polynomial calculation found the same eight cases as separate discrete logarithms and cost about 32 times as much CPU time for the tested packet. A second search exhausted all slopes whose absolute value is an integer power of two, including negative exponents. That accounts for exactly three cases after the original sieve. Neither result improves the discovery time estimate.

[Window and sieve](principal_window.md) · [Primality by representation counts](principal_shuffle.md) · [Shared products and coordinates](principal_rotation.py) · [Order search](principal_dyadic.py) · [Native kernel](principal_dyadic.cpp) · [Partial digit test](principal_rotation_arc.md)

## A factor from any second representation

Let \(A=332192807,\ T=3A-2=996578419\). Take odd \(A\le m\le T\) and write
\[
 t=2^{(m-1)/2},\qquad N=1+5\cdot2^m=1+10t^2 .
\]
The signed points on \(x^2+10y^2=N\) always include \((\pm1,\pm t)\). At any other point, set
\[
 (x-1,t-y)=w(v,u),\quad w=\gcd(x-1,t-y)>0 .
\]
Here \(u>0,\ v\ne0\) and \(\gcd(u,v)=1\). Both differences are even since \(N=1\bmod8\). Write \(D=v^2+10u^2\) and \(g=\gcd(D,10)=\gcd(v,10)\). Expanding gives
\[
 wD=2(10tu-v),\qquad D\mid10tu-v,\qquad D\mid10Nu^2 .
\]
Since \(\gcd(D,u)=1\), \(d=D/g\) divides N. The weighted squared chord length \(w^2D\) is strictly below \(4N\), since equality requires the antipode. Hence \(1<d\le D<N\). Conversely a slope giving this signed congruence and positive w recovers the point through \(x=1+wv,\ y=t-wu\). For composite d, testing divisibility alone can admit incompatible signs at different prime powers.

At a composite N the minimum D over all these signed points is
\[
 \min_{q\mid N,\ q\ {\rm prime}} c(q)q,\qquad
 c(q)=\begin{cases}1 &(5/q)=1,\\2 &(5/q)=-1.\end{cases}
\]
Indeed every q splits for discriminant \(-40\) and the two reduced forms give \(q=a^2+10b^2\) or \(q=2a^2+5b^2\). Reduction modulo 5 distinguishes the cases. Take \(u=b\) and respectively \(v=\pm a\) or \(\pm2a\). Choose the sign matching \(10tu\bmod q\), which also matches modulo D since the second case is even. These slopes have \(D=q\) or \(2q\) and give a positive chord because \(q\le N/7\). For the second case D cannot be q. Composite d costs at least the square of the least prime factor, more than twice that factor. The minimum over all q therefore follows. This argument allows imprimitive endpoints and presumes a composite N.

Euclidean descent recovered slopes for all 7,854 primes with a nonempty progression through the original cutoff. Of these 3,005 had \(D=q\) and 4,849 had \(D=2q\). For a supplied factor the recovered height is minimal for that factor.

## Share the work across a geometric sequence

Use the 14 primes q with \((-10/q)=1\) in \(2^{26}<q<2^{26}+512\). Their product H has 365 bits. Compute modulo H and put \(c=5\cdot2^A,\ r=4,\ w=16384\) with w now denoting a block width. Form
\[
 F_w(X)=\prod_{0\le i<w}(1+cr^iX),\qquad
 F_{2w}(X)=F_w(X)F_w(r^wX).
\]
Carry \(r\partial_rF\) through each doubling, holding X and c fixed. Evaluate \(F,X\partial_X F,r\partial_r F\) at \(X=(r^w)^k\) for 20,276 blocks by convolution, using \(Q=r^w,\ h_i=Q^{i(i-1)/2}\) and \(Q^{ij}=h_{i+j}/(h_i h_j)\).

A gcd with H identifies the factors present. At a simple hit the ratio \((r\partial_rF)/(X\partial_XF)\bmod q\) gives the offset i since only the derivative of the vanishing term survives. In the target packet \(q>w\), so the residue determines i. For smaller primes, an offset \(i\ge q\) would already repeat at \(i-\operatorname{ord}_q(4)\). Repeated roots trigger a scan of the block. Truncate the last block to the actual interval.

On 80 controls, including 1,927 repeated-root cases, the output matched direct powering. The full window gave 137 factor incidences with no singular blocks. Separate baby-step giant-step logarithms found exactly the same positions. CPU times were **233.332 ms shared** and **7.302 ms separate** for this factor packet, excluding the common follow-up checks. With fixed modulus and width near the square root of the interval length, polynomial work is quasi-linear in that square root. The modulus grows with the packet.

## Exhaust all slopes with \(u/|v|=2^s,\ s\in\mathbb Z\)

Coprimality gives just two families, with odd j. The table uses positive h as a shift variable.

| \(u,\lvert v\rvert\) | j | d | Positive r with \(2^r=1\bmod d\) |
|---|---|---|---|
| \(2^h,1\), \(h\ge0\) | \(2h+1\) | \(5\cdot2^j+1\) | \(m-j\) |
| \(1,2^h\), \(h\ge1\) | \(2h-1\) | \(2^j+5\) | \(m+j\) |

In the first case proper divisibility forces \(m>j\). In the two cases respectively write \(r=bj+a\) or \(r=bj-a\), \(0\le a<j\). Then
\[
 2^a\equiv(-5)^b\pmod d,\qquad b\ge1 .
\]
In the first case \(b=0\) would require \(d\mid 2^r-1\) with \(0<r<j\). Since the powers differ as integers, \(5^b\ge d-2^{j-1}>2^{j-1}\). Both cases satisfy \(bj\le T+2j\), so
\[
 j(j-1)<(\log_2 5)(T+2j).
\]
The exact inequality \(5^{100000}<2^{232193}\) excludes \(j=48107\) and all larger j by monotonicity. There are 24,053 positive odd shifts through 48,105 per family. Removing denominators with a prime divisor through \(2^{18}\) leaves 2,214 in the first family and 2,215 in the second. Composite denominators remain eligible.

For \(j<128\) use baby steps and giant steps. For larger j, take a single step of 24 powers of 5 at a time using GMP. Write \(d=H2^j+l\) with \(\{H,l\}=\{5,1\}\). Splitting the high part by H reduces the new residue using \(H2^j\equiv-l\). At the end of a block k, any match at \(b=k-s,\ 0\le s<24\) forces the canonical residue \(x=5^k\bmod d\) to satisfy
\[
 x+cd=(-5)^s2^a,\qquad |c|\le5^{23}.
\]
For \(a<64\) the residue is within \(2^{120}\) of an endpoint. Otherwise its low limb gives \(x\equiv-cl\bmod 2^{64}\), fixing c because \(|cl|\le5^{24}<2^{63}\). Check the whole lifted integer for a signed power of 5 times a suitable power of two. The kernel checks 79,920 synthetic matches at seven limb boundaries. FLINT independently verified the final low limb of every search.

The native run made 22,438,561 steps and 28,663 low-limb lifts in 1.288 seconds. The complete standalone run took 5.93 seconds including compilation and cross-checks. Exactly one denominator passed, \(j=25,\ d=5\cdot2^{25}+1=167772161\), a prime of order \(2^{24}\) for base 2. Direct powering gives \(2^{2^{23}}=-1\bmod d\). The resulting progression \(m=25\bmod2^{24}\) contains 40 exponents in the full interval. The last three rows below are exactly its survivors.

## Checkable witnesses

For each row, \(q\mid 1+5\cdot2^m\) and \(v\equiv10tu\bmod (v^2+10u^2)\). Independent trial checks through \(2^{20}\) found no smaller factor up to that cutoff in these eleven numbers.

| m | q | v | u |
|---:|---:|---:|---:|
| 580124773 | 67108957 | −9968 | 1867 |
| 796909405 | 67109023 | 10166 | 1757 |
| 414860545 | 67109171 | −5411 | 1945 |
| 750406395 | 67109171 | 5411 | 1945 |
| 817515565 | 67109171 | −5411 | 1945 |
| 344834139 | 67109209 | 363 | 2588 |
| 680380179 | 67109209 | 363 | 2588 |
| 747489387 | 67109209 | 363 | 2588 |
| 654311449 | 167772161 | 1 | 4096 |
| 704643097 | 167772161 | −1 | 4096 |
| 754974745 | 167772161 | 1 | 4096 |

At \(m=344834139\) the number has 103,805,421 digits. The replay streamed both entire coordinates from
\[
 x=(20uvt+D-2v^2)/D,\qquad y=((D-20u^2)t+2uv)/D.
\]
It verified exact division and two independent identities, \(u(x-1)+v(y-t)=0\) and \(v(x+1)-10u(t+y)=0\), which imply the norm equality. The signs were positive and negative respectively. In 157.492 CPU ms it processed 21,553,152 bytes per coordinate, as big-endian magnitudes padded to whole 32,768-bit chunks. The SHA-256 digests in x,y order were

~~~text
35027ab77f96b9e438f72b6ddd7b6d59f8bb1ad80c34278bebbc814b26868451
e70bcb13609aeffa1050c40d31c598947050160f37a287596437e3fbc07aae58
~~~

Run the two Python programs from this folder with Python 3.12, python-flint 0.9.0 and NumPy 2.5.5. The order search also uses a C++17 compiler and a 64-bit GMP build exposed by pkg-config as gmpxx.
