# Four rows of prime pixels with a base-two test

I used 2,224,012 prime pixels in the [installed viewer](<../../../../../../Explore Prime Grid.html>) to generate **8,896,048 distinct candidates** of 100,000,002 or 100,000,003 digits. All pass trial division through 76 million by construction. The next four million integers supplied 109,810 relevant trial primes and eliminated **24,911** candidates. The remaining **8,871,137** have unknown prime status. [Single-threaded replay](grid_parallel_sqaddress.py)

At each row, 574 bits of the product of the primes give the exact prime count and up to 19 locations. Two complete methods for computing the product worked in reduced experiments. At 731 bits the faster shared method took 8.40 ms against 1.18 ms for independent tests. A pair of smaller examples demonstrates why retaining just 574 bits of the inputs, scaled down with the example, loses the answer. The product remains unavailable for the large rows.

## From a pixel to a candidate

Let \(B=76,000,000\), \(c=8719\), \(F=2^{521}-1\). Use all primes \(v\equiv1\bmod6\) with \(\sqrt B<v\le B\). The first and last pixels are 8,719 at (7665, 16383) and 75,999,997 at (3060, 14064) in the upper half. Reading the viewer in descending steps of six and independently striking multiples in ascending order gave identical masks on all 12,665,214 positions.

Use
\[
 K=c\prod_v v,\quad M=F\prod_{5\le p\le\sqrt B,\ p\ {\rm prime}}p,\quad
 a=70207768,\quad D=3^a,\quad Y=DK.
\]
K, M and Y have 54,806,819, 12,910 and 166,083,498 bits, respectively. The counter prime c occurs twice in K. Let \(u_0\) be the unique odd representative in \((0,2M)\) of \(2/Y\bmod M\). Use the first four \(u=u_0+2Mj,\ j\ge1\), with \(c\nmid u\). Define
\[
 A=(u^2+3v^2)/4,\qquad
 N(u,v)=1-uY+AY^2=\frac{(uY-2)^2+3v^2Y^2}{4}.
\]
The numerator on the right is divisible by four, and A is odd. The labels are increasing in each positive coordinate here. Successive u values differ by at least \(2M\), so the intervals for different rows are disjoint by \(4M^2>3B^2\) and \(u>2M\). Direct endpoint calculations enclosed the decimal logarithms between 100000001.39034 and 100000002.47476.

Every label is odd and 1 modulo three. At any prime \(5\le p\le\sqrt B\), \(4N=3v^2Y^2\bmod p\), a unit. Every larger prime through B congruent to 1 modulo three divides Y and leaves N equal to one. At the other primes, \(-3\) is a nonsquare, so divisibility would require \(p\mid vY\), impossible. In contrast every composite address \(v=1\bmod6\) in the interval has a divisor \(p\le\sqrt B\) dividing its label. This gives an exact role for the visible prime pixels.

Within any row the selected labels are pairwise coprime. A shared prime would exceed B and divide \(3Y^2(v-w)(v+w)/4\), while \(|v-w|/2\) and \((v+w)/2\) are both strictly below B for distinct addresses. Across rows only distinctness is required.

## Extending the screen

For each prime \(B<p\le80,000,000\) congruent to one modulo three, take a square root r of \(-3\bmod p\). The only possible addresses are
\[
                  v=\pm(u-2/Y)/r\bmod p.
\]
Only one of two nonzero representatives can be odd. Remainder trees supplied Y and u in all the small fields. I independently reconstructed Y from \(K\bmod p\) and \(3^a\bmod p\) for every hit, then substituted in the integer formula for N and verified primality of every reported p. The first pass took 0.983 seconds, including the additional viewer sieve. Constructing the original scale, including mask comparison, took 1.998 seconds.

| Row | Divisor incidences | Distinct exclusions | Example address | Verified divisor |
|---:|---:|---:|---:|---:|
| 1 | 6,236 | 6,227 | 185,923 | 76,000,231 |
| 2 | 6,353 | 6,337 | 23,756,611 | 76,001,287 |
| 3 | 6,185 | 6,175 | 61,865,467 | 76,000,063 |
| 4 | 6,179 | 6,172 | 53,038,891 | 76,000,153 |

## One predetermined scalar test

The replay verifies \(A K^2+uK+1<D\) using the largest possible A and u. Every label in the interval, including a label at a composite address, has no proper divisor greater than one congruent to 1 modulo D. Indeed the complementary factor would have the same residue. Writing the factors \(1+bD,1+dD\) gives
\[
 b+d+bdD=AK^2D-uK,\qquad
 0<b+d\le bd+1<AK^2+1<D-uK.
\]
This contradicts \(b+d=-uK\bmod D\).

For a selected address let \(Z=2^{(N-1)/3}\bmod N\). The following are equivalent.
\[
 N\text{ prime}\quad\Longleftrightarrow\quad
 vY(2Z+1)=(-1)^{1+(v-u)/2}(uY-2)\bmod N
 \quad\Longleftrightarrow\quad Z^2+Z+1=0\bmod N .
\]
For necessity take \(\omega^2+\omega+1=0\) and
\(\pi=1+Y((v-u)/2+v\omega)\) in the Eisenstein integers. Its norm is N, and \(-\pi\) is primary since \(3\mid Y\). At a prime label cubic reciprocity exchanges the base two and \(-\pi\). Two is inert. Its residue field has four elements, so the cubic character of \(-\pi\) is simply its reduction modulo two. This is \(\omega\) for odd \((v-u)/2\) and \(\omega^2\) for even. Modulo \(\pi\), \(vY(2\omega+1)=uY-2\). This gives the signed equality. Squaring it gives the cyclotomic equality because \(vY\) is a unit. [Cubic reciprocity convention](grid_record_ternary_witness.md)

Conversely if a prime p dividing any label divides \(Z^2+Z+1\), Z has order three there since \(p\ne3\). Its exponent contains \(3^{a-1}\), so the order of two is divisible by D. Thus \(p=1\bmod D\), forcing p to equal its label. This implication even allows Z to be taken from a different address in the same batch.

## Two actual joint computations

For a subset of the prime addresses in one row put \(P=\prod N\). Take
\[
 L=2^{Y/3}\bmod P,\qquad H=L^Y\bmod P,\qquad
 Z_v=H^{(u^2+3v^2)/4}L^{-u}\bmod P .
\]
In the first method sweep all addresses \(v=1\bmod6\) from the first position in the interval to the last. Start at the indicated \(Z_v\) with ratio \(H^{9v+27}\). On every step multiply Z by the ratio and multiply the ratio by \(H^{54}\). The desired prime product is exactly
\[
 G=\gcd\left(P,\prod_v (Z_v^2+Z_v+1)\right).
\]
The order argument excludes false hits even from extra addresses. A prime label cannot divide a different label by the same exclusion, since it is 1 modulo D. One can even include the composite addresses in P.

The second method reduces H and \(Z_1\) down a product tree. At each leaf compute \(Z_1 H^{3(v^2-1)/4}\) and take the individual gcd with its cyclotomic value. The leaf exponent has at most 52 bits. This avoids the full-width terminal sweep. It still requires both large initial powers.

On 24 smaller rows every method agreed with independent FLINT primality for 280 selected labels including 12 primes. All 136 composite addresses gave small divisors. The sweep passed with and without these extra addresses in all 48 trials. Median times include the individual labels or the joint product, starting from the common parameters, with three rotated orders on one low-priority CPU thread.

| Bits | Labels | Separate signed tests, ms | Sweep, ms | Tree, ms |
|---:|---:|---:|---:|---:|
| 427 | 8 | 0.188 | 1.047 | 0.941 |
| 584 | 12 | 0.548 | 4.074 | 3.542 |
| 731 | 15 | 1.180 | 9.720 | 8.399 |

At full size before the additional exclusions, one row takes at least 92.35 decimal TB for one explicit residue. Just the two binary powering loops use 332,166,992 squarings. Writing a complete residue per square at 320 GB/s takes over 3,039 years for that row, ignoring arithmetic, reads and extra multiplications. This precludes using the explicit pooled representation for the one-year objective.

## What 574 output bits would give

Set \(C=c^4F\), a 574-bit integer. Let k denote the prime count in the row. Since \(c^2\parallel Y\),
\[
 G=1-kuY\bmod c^4,\qquad
 k=\frac{1-G}{c^2}\left(\frac{uY}{c^2}\right)^{-1}\bmod c^2 .
\]
This recovers the count exactly since \(c^2\) exceeds even the number of positions. At F the equation \(uY=2\) gives
\[
 G(3Y^2/4)^{-k}=\left(\prod_{\text{prime labels}} v\right)^2\bmod F.
\]
For \(k\le19\), \(2B^k<F\). Raising to \((F+1)/4\) gives a square root, whose smaller sign representative is the integer product of the addresses. All its prime factors are the requested pixels. The program verified synthetic subsets of sizes 0, 1, 2, 7 and 19 on every row, plus count recovery at 20 and at the row capacity. Those checks used supplied subsets. The large G remains unknown.

## Why reducing the inputs early fails

Write \(T=4MC\varphi(C)\). Moving from u to \(u'=u+tT\) preserves every \(N_v\bmod C\) and every \(2^{(N_v-1)/3}\bmod C\). Indeed the difference of the two exponents contains \(\varphi(C)\) after cancelling the factor three against Y. The two rows also have identical \(u\bmod C\). The gcd output can change.

For \(B=73,\ c=13,\ F=127,\ K=47249767613581,\ a=204,\ M=4445,\ u=17607\) the program checked every reduced observation for \(t=0,25\). Both rows satisfy the size exclusion. The first contains zero primes, the second contains the prime at address 19. The two values of \(G\bmod3627247\) are 1 and 899250.

For the actual large parameters, one can prescribe a composite at **any 30,000 chosen addresses** in a companion row preserving these same observations. Assign distinct split primes p between 76 and 80 million, each coprime to T. At each p impose \(u+tT=2/Y+v\sqrt{-3}\bmod p\). The Chinese remainder theorem gives \(0\le t<2^{810000}\). Since \(T<2^{14062}\), the companion \(u'<2^{824063}\) still satisfies the proper-divisor exclusion. It keeps the original screen through 76 million. The program used 30,000 addresses from row one that passed through 80 million and independently verified every prescribed divisor in the new row. Its parameter had 799,753 bits. The original row is unaffected. The companion can be distinguished by its full parameter or the extended screen.

## Discovery model

For scale only, treat the 76-million survivors as independent integers conditioned to have no prime factor through B. Mertens' product gives the estimate \(e^\gamma\log B/\log N\approx1.40\cdot10^{-7}\) per label. It gives about 4.94 million tests for 50% and about 71% for the whole four-row set. The extended screen removes proven composites, so the event of a prime existing in the whole set is the same. This heuristic assumes favorable distribution and independence for a structured family. The small controls do not establish either assumption at prize size. In 19,096 additional reduced labels the model projected 310.37 primes and the exact test found 284, all consistent with the separate FLINT probable-prime check. The 71% figure concerns testing the entire set. Computing the necessary answers affordably remains open.

At 4,938,247 individual tests, a 365-day budget allows 6.39 seconds per candidate including its share of all overhead and final proof. A batch method could instead identify a small number of candidates for separate proof. It would need a cheaper way to obtain G or an equivalent signal.

[Alternative constant primitive root](grid_parallel_sqgenerate.md) · [Limit of the observable sign filter](grid_parallel_squnique.md) · [Elliptic sum after orbit reduction](grid_parallel_sqorbit.md)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqaddress.py
~~~
