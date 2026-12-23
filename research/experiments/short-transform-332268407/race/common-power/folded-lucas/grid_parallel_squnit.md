# What a zero on the prime grid proves

The parity test below detects whether a group of grid labels contains a prime. The proof works at **62,877,110 ternary digits**, 10.44% below the original 70,207,768. Evaluating the parity cheaply remains open. Direct enumeration still visits as many positions as the product of the candidate numbers. [Single-threaded replay](grid_parallel_squnit.py)

On the four [address rows](grid_parallel_sqaddress.md), all four groups passed the much shorter level-12 test through a known composite. A targeted search identified 24 such composites among the [8,847,351 survivors through 84 million](grid_parallel_sqdepend.md). **8,847,327 labels remain unresolved**.

## What the grid measures

Use the installed [Prime Grid](<../../../../../../Explore Prime Grid.html>) for the addresses v. In the notation of the address construction let
\[
 a=70{,}207{,}768,\qquad Y=3^aK,\qquad
 A=(u^2+3v^2)/4,\qquad N=1-uY+AY^2 .
\]
Every chosen v is prime, \(v=1\bmod6\), and \(8718<v\le76{,}000{,}000\). The original construction verifies the trial screen through 76 million. Every prime divisor p of N is 1 modulo three. Indeed p exceeds v, cannot divide Y, and \(4N=(uY-2)^2+3v^2Y^2\) makes \(-3\) a square modulo p.

Let P be the product of any nonempty subset of the selected labels. For \(2\le h\le a\) put \(Q=3^h\). Form the binary vector
\[
 S_r=\#\{0\le x<P:\gcd(x,P)=1,\ x\equiv r\bmod Q\}\pmod 2
 \qquad (0\le r<Q).
\]
**The whole vector vanishes if and only if some prime divisor of P is 1 modulo Q.** A nonzero entry rules out every prime label at any of these depths, since \(N=1\bmod Q\). The converse for prime *labels* follows at all \(h\ge62{,}877{,}110\) from the divisor exclusion below.

Inclusion–exclusion in characteristic two gives one contribution per squarefree \(d\mid P\), the residues of \(dj\) for \(0\le j<P/d\). When \(p=1\bmod Q\) divides P, pair d coprime to p with pd. Their progressions agree modulo Q and the lengths differ by \((p-1)P/(pd)\), a multiple of \(2Q\) since p is odd. All contributions cancel.

For the converse take a primitive Q-th root \(\zeta\) in characteristic two. All denominators below are nonzero since \(3\nmid P\). Geometric summation gives
\[
 \frac{\sum_r S_r\zeta^r}{1+\zeta^P}
 = \sum_{d\mid\operatorname{rad}(P)}\frac1{1+\zeta^d}
 = \prod_{p\mid P}(I+T^{k_p})\,w,\qquad
 w=(1+\zeta)^{-1},\quad T(z)=z^4 .
\]
Here the product uses each distinct prime once, even at repeated factors. On \(\mathbb F_4(\zeta)\) the order of T is \(L=3^{h-1}\), since \(v_3(4^{3^i}-1)=i+1\). Thus powers of four give all residues 1 modulo three among the units modulo Q. Choose \(4^{k_p}=p\bmod Q\).

T is diagonalizable after scalar extension since \(X^L-1\) has distinct roots. If every \(k_p\ne0\bmod L\), any eigenvalue killed by a factor has order dividing \(L/3\). The kernel of the product is then contained in the fixed space of \(T^{L/3}\). This power moves \(\zeta\), hence also w. So the displayed sum is nonzero.

## Checking the shortcut on full-size labels

For the targeted test take only primes
\[
 p=1+2\cdot 3^{12}j,\qquad p>84{,}000{,}000,\qquad 1\le j\le 2^{20}.
\]
The progression contains 117,698 primes up to 1,114,512,556,033. This covers one residue class above the complete screen. For each p solve \(v=\pm(u-2/Y)/\sqrt{-3}\bmod p\). At most one sign is an odd address less than p. Rebuilding Y modulo every reported factor from \(K\bmod p\) and \(3^a\bmod p\) verified the divisibility in the original N. An independent pass tested every integer of the progression for primality, formed the square root as \(2w+1\) from a primitive cube root w, and checked both signs against the sorted rows. It recovered the same 24 addresses.

| Row | New composites | Unresolved | Example v | Verified p | \(v_3(p-1)\) |
|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 2,211,762 | 53,906,803 | 414,865,165,123 | 14 |
| 2 | 4 | 2,211,650 | 37,053,451 | 11,536,521,229 | 16 |
| 3 | 3 | 2,211,885 | 67,580,113 | 138,174,661 | 12 |
| 4 | 10 | 2,212,030 | 338,383 | 94,721,918,077 | 14 |

Each example by itself gives a zero at level 12. The four entire rows **before** deleting these factors therefore all have zero vectors at that level. The status of the shortened rows at level 12 is unknown. Under uniform row shifts the expected incidence count is \(8{,}847{,}351\sum_p 2/p=20.81\). The targeted pass eliminated 0.000271% of the previous set.

The replay reconstructs the four sorted arrays with its filtered_rows function. Their concatenated little-endian unsigned 32-bit SHA-256 is
~~~text
6f789af13cbcc9c356153db23085cb26ecabe3bab1c9f9239b99b9d810095635
~~~

## A shorter depth with a proof

Fix \(h=62{,}877{,}110\), put \(J=Y/Q\), and write
\[
 C=2^{166096410},\qquad s=C/Q,\qquad X=AJ^2/Q .
\]
Using the largest u and v, interval arithmetic certifies \(AY^2<C^2\), so \(uJ<2s\) and \(X<s^2/Q\). Also \(s>1,\ Q>4s\), and
\(16s^3/Q^2=16C^3/Q^5<2^{-70}\).

A proper divisor greater than one congruent to 1 modulo Q would force the complementary factor into the same residue. Write
\[
 N=(1+bQ)(1+dQ),\quad 1\le b\le d,\qquad
 b+d=tQ-uJ,\qquad bd=AJ^2-t .
\]
The integer \(t=AJ^2-bd\) is positive. Hence \(d\ge(tQ-uJ)/2>tQ/4\), giving \(b,t\le bt<4X<s\). Substituting for d now gives
\[
 \left|bt-X\right|=\frac{|b^2+buJ-t|}{Q}
 \le\frac{b^2+buJ+t}{Q}
 <\frac{16s^3}{Q^2}<2^{-70}.
\]
In particular X would be extremely close to an integer.

For every row the following exact calculation instead puts X farther than \(2^{-64}\) from any integer. Write
\[
 X=(A_0+i)z,\quad A_0=(u^2+3)/4,\quad i=3(v^2-1)/4,\quad
 z=K^2/3^{48{,}215{,}794}.
\]
The exponent is \(3h-2a\). Check **all** \(0\le i<n=4{,}332{,}000{,}000{,}000{,}000<2^{52}\), covering every address. With \(m=2^{128}\) use \(c=\lfloor m\{z\}\rfloor\) and \(e=\lfloor m\{A_0z\}\rfloor\), where braces indicate fractional part. The error in \((e+ic)/m\) modulo one is below \(2^{-76}\). Each e is computed directly after reducing \(A_0K^2\) modulo the power of three.

For \(w=m/2^j\) count the wraps by the Euclidean floor sum
\[
 \sum_{i=0}^{n-1}
 \left(\left\lfloor\frac{e+ic+w}{m}\right\rfloor-
       \left\lfloor\frac{e+ic-w}{m}\right\rfloor\right).
\]
Zero wraps at \(j=63\) give distance at least \(2^{-63}\) before rounding. The slope c is 217502041906180282879732556534362897834.

| Row | Offset e | Wraps at 52 | Wraps at 63 |
|---:|---:|---:|---:|
| 1 | 221925817269000944493597328145128165269 | 2 | 0 |
| 2 | 81623971933095847317604004115146937554 | 3 | 0 |
| 3 | 167209353948665011322871583371079241640 | 3 | 0 |
| 4 | 138399596394769973046025458481156866072 | 2 | 0 |

Direct fixed-point multiplication on all 8,896,048 selected pixels provided a second traversal using the same five coefficients. A first pass at 64 bits sent 4,372 close pixels to the 128-bit check. All passed. A separate calculation enclosed the fractional part of z in one interval of width \(2^{-26050}\). After multiplication by each row base the entire interval gave the reported 128-bit offset. The depth calculation took 0.85 seconds in one replay. Reduced controls checked 11,450 proper divisors across 949 certified instances, including 852 composite cases.

This excludes every proper divisor 1 modulo Q, and therefore every proper divisor 1 modulo a higher power of three. At any certified depth the all-zero answer now proves the presence of at least one prime. The full-size parity itself is still unknown. The separate final proof for a located label uses \(Z=2^{(N-1)/3}\bmod N\) and checks \(Z^2+Z+1=0\bmod N\) by the [cubic criterion](grid_parallel_sqaddress.md#one-predetermined-scalar-test).

## Compressing the answer

Expand r in base \(3^{23}\) with digits \(r_i\). With independent uniform \(\alpha_i\) in \(\mathbb F_{2^{128}}\) return
\[
 H=\sum_r S_r\prod_i\alpha_i^{r_i}.
\]
This sum can equivalently be accumulated over the units directly. Distinct residues give distinct monomials. A nonzero vector gives a nonzero polynomial of total degree at most \(\lceil h/23\rceil(3^{23}-1)\), so Schwartz–Zippel bounds a false zero by this degree divided by \(2^{128}\). A zero vector always yields zero.

For a subset known to contain a prime, test the first half, retain that half on zero and the second half otherwise, and finish with the individual proof. Conditional on a prime in the initial set, at most 24 queries with fresh independent weights give the following union bounds for missing it, excluding arithmetic errors.

| Depth | Blocks | Random bytes per query | Error bound for 24 queries |
|---:|---:|---:|---:|
| 70,207,768 | 3,052,512 | 48,840,192 | \(2.027\cdot10^{-20}\) |
| 62,877,110 | 2,733,788 | 43,740,608 | \(1.816\cdot10^{-20}\) |

Both bounds are below \(2^{-65}\). A failed final proof leaves open whether another member was prime. These bounds measure the compression error. They supply neither discovery odds nor a fast way to produce the sum. FLINT verified irreducibility of \(x^{128}+x^7+x^2+x+1\) for the reduced experiments, which use seeded pseudorandom weights for repeatability.

## Cost of producing the bits

Take P from one whole remaining row, \(R=\operatorname{rad}(P)\), and \(W=(P-1)/Q\). For every residue r the first W bits of
\[
 f_r(j)=[\gcd(r+Qj,P)=1]
\]
require a constant-coefficient binary linear recurrence of order greater than \(2^{58{,}200{,}000}\). For \(r=0\), forming \(S_0\) also includes the final unit at \(j=W\), namely \(P-1\). The rank bound only uses the prefix.

An order d recurrence bounds the rank of any matrix \(f_r(x_i+y_j)\) within the prefix by d, since each shifted row is a linear combination of the first d shifts. For a squarefree divisor A of R, the full cyclic matrix using A in place of P has rank \(\varphi(A)\). The Chinese remainder theorem decomposes it into prime blocks, each an all-ones matrix minus a permutation. Its rank in characteristic two is \(p-1\) for odd p. The replay verified 21 small ranks.

* If \(R\le P/(4Q)\), both indices can range from 0 through \(R-1\). The rank \(\varphi(R)\) is at least \(84{,}000{,}000^{2{,}211{,}650}>2^{58{,}200{,}000}\). Every label in the row supplies a distinct prime by pairwise coprimality.
* Otherwise split the row into two nearly equal halves and let A and B be the radicals of their products. They are coprime and \(R=AB\). Both exceed \(2^{360{,}000{,}000{,}000{,}000}\), since each label has at least 332,192,815 bits, \(P/R<4Q\), and \(Q<2^{111{,}276{,}680}\).

In the second case select rows \(x_i=Bi<W/2,\ 0\le i<A\). For each residue modulo A choose a column \(0\le y<W/2\) in it with \(\gcd(r+Qy,B)=1\). The available progression has at least \(B/(4Q)\) terms. Inclusion–exclusion leaves at least \(\varphi(B)/(4Q)-2^{\omega(B)}>0\) choices, since all prime factors exceed \(2^{26}\), \(\omega(B)<(\log_2 B)/26\) and \(\varphi(B)\ge B^{25/26}\).

These selected entries reduce exactly to rows of the cyclic A matrix. At least \(A/(4Q)\) consecutive multiples of B occur modulo A. At most \(4Q+1\) translates cover the full matrix, and row translation permutes the columns. Thus the selected rank is at least \(\varphi(A)/(4Q+1)>2^{346{,}000{,}000{,}000{,}000}\). The same obstruction holds for linear generation of a weighted unit stream by taking a fixed nonzero-weight residue subsequence. Direct evaluation of the aggregate could bypass this bound.

## Experimental checks

Direct unit enumeration and the squarefree-divisor expansion agreed on 304 small tables, including 14 repeated-factor cases. Of these, 214 were all zero. The tests on 47 singletons and five pairs agreed with the individual proof and independent primality checks, with 23 positive groups. Enumerating 23,033,896 positions took 0.90 CPU seconds against 0.000053 seconds for separate small powers in one run. Seventy bisections of triples returned 68 primes and two correctly empty outcomes.

| P | Nonzero bits at h = 2 | Nonzero bits at h = 3 |
|---:|---:|---:|
| 703 | 0 | 12 |
| 2,107 | 6 | 12 |
| 5,077 | 0 | 0 |
| 703 × 2,107 | 0 | 14 |
| 703 × 5,077 | 0 | 0 |

The new depth reduces the number of ternary digits and the random input length by 10.44%. Direct enumeration still traverses the full interval \(0\le x<P\). The [4.91-million-test projection](grid_parallel_sqdepend.md) is conditional on the model for the address rows. The [exponent sieve](grid_parallel_sqprimitive.md) applies to a different family.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_squnit.py
~~~
