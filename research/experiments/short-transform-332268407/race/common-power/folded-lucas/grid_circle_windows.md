# An unconditional search bound using only disk counts

Consider the [9,240-step prime grid](grid_circle_cube.md). In this version all positions within a window have distinct values. Choose up to **26** independent random starting positions. Each window contains **2,097,152** numbers. At most **73 bits** of cumulative disk counts suffice to return one genuine 100,000,001-digit prime with probability above **50.20%**, provided each bit is obtained exactly. A separate deterministic check verifies the returned number.

I tested the full window width on **16,777,216 distinct 13- and 14-digit numbers**. All 142 disk readings agreed in differences with independent enumeration. The direct sieve ran faster. At prize size even the [arc method](grid_circle_arcs.md) needs more than \(2^{110730937}\) blocks. This lower bound applies to that implementation. [Disk and probability replay](grid_circle_windows.py)

## The bit to compute

The [rational-direction calculation](grid_circle_rays.md) evaluated 20,869 angular regions of one full-size window. A different [random stride](grid_circle_stride.md) gives 30 progression queries, with a [single-row version](grid_circle_single.md) needing at most 28.

Set \(Q=9240,\ X=2^{332192797},\ H=X/64,\ L=2^{21}\). Choose A uniformly among the integers from X through \(X+H-1\). At index \(i=0,\ldots,L-1\), the number is \(17+Q(A+i)\). Define
\[
 D(g)=\#\{x,y>0:x\text{ odd},\ x^2+y^2\le17+Qg,\ 
                         x^2+y^2\equiv17\bmod Q\}\bmod2 .
\]
The parity of the marks on any integer interval \([a,b]\) is \(D(b)+D(a-1)\) modulo two. Test the endpoints of each new window. When they differ, evaluate one midpoint and retain the half whose endpoints differ. After 21 midpoint queries the remaining position has an odd representation count. Stop at the first such return. Its [three-form check](grid_circle_cube.md) is necessary since some marks are composite.

The direct calculation has 384 possible x residues modulo Q. For each, y has an even number of possible residues, in pairs \(y,-y\) with no self-pair. A precomputed prefix table gives the parity through \(\lfloor\sqrt{17+Qg-x^2}\rfloor\) using just its remainder modulo Q. The explicit implementation still iterates over the x coordinates. If half a year is reserved for the final check, the per-bit time budget is 216,000 seconds including all overhead.

## Probability that a window works

Use a, b and f for the [rigorous marginal bounds](grid_circle_cube.md) on the prime probability from below and above and the composite-mark probability from above. Write P for the prime count. For two positions separated by d, each prime \(p\nmid Q\) forbids one residue of A when \(p\mid d\), and two otherwise. Call this number \(\nu(p)\). Put \(z=H^{0.499}\) and
\[
 G=\sum_{\substack{r\le z,\ r\ \text{squarefree}\\(r,Q)=1}}
       \prod_{p\mid r}\frac{\nu(p)}{p-\nu(p)},\qquad
 C(d)=\prod_{p\mid d,\ p\nmid Q}\frac{p}{p-1}.
\]
The [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes) give a probability at most
\[
 \frac1G+\frac{z^2(1+\log z)^2}{H}.
\]
Indeed the two prime values both exceed z. Each pair of squarefree indices r,s contributes a residue count with rounding error at most \(\tau(r)\tau(s)\). The absolute weights are at most one and the sum of divisor counts through z is at most \(z(1+\log z)\). [Related two-row calculation](grid_record_normrank.md)

To lower-bound G, sum \(1/(uv)\) over \(uv\le z,\ (uv,Q)=1,\ (u,d)=1\). Group by the product of the distinct primes of uv and drop the size cutoff inside each group. The factor for a prime dividing d is \(1/(p-1)\), and otherwise it is \((1-1/p)^{-2}-1\le2/(p-2)\). Thus G dominates this sum. Restoring the part of u supported on primes dividing d costs at most \(C(d)\). The harmonic sum on integers coprime to Q through t is at least \((\varphi(Q)/Q)\log t\), by restoring the missing primes at cost at most \(Q/\varphi(Q)\). Summing once more, or integrating this bound against \(dt/t\), gives
\[
 G\ge\frac{(\varphi(Q)/Q)^2(\log z)^2}{2C(d)} .
\]

Expand \(C(d)\) as a sum of \(1/\varphi(r)\) over squarefree divisors r of d coprime to Q. At most \(L^2/r\) ordered distinct pairs have difference divisible by r, by counting multiples on each side of the first position. Therefore
\[
 \frac1{L^2}\sum_{i\ne j}C(|i-j|)
 \le\prod_{p\nmid Q}\left(1+\frac{1}{p(p-1)}\right)
 \le \exp\left(\sum_{\substack{13\le k\le100\\ (k,Q)=1}}\frac1{k(k-1)}+\frac1{100}\right).
\]
The tail uses all integers above 100 and telescopes. Including the Selberg rounding term, the replay bounds \(E[P(P-1)]\) by \(8.3 L^2b^2\). Since \([P=1]\ge P-P(P-1)\), the probability of one prime and no other mark is at least
\[
 s=La-8.3 L^2 b^2-Lf>0.02688811.
\]
The chance of returning a composite is at most \(u=Lf<0.00099717\). The [first-return bound](grid_circle_cube.md) across 26 independent windows gives
\[
 \frac{s}{s+u}\big(1-(1-s-u)^{26}\big)>0.50202887.
\]
Only the choice of starts is random. Primality at adjacent positions may be dependent.

## Control with distinct labels

For reproducibility, start at \(2^{30}\) and take eight adjacent disjoint windows of width L. For these controls the starts are fixed. An independent progression sieve gives the prime bits. Every possible extra mark \(p h^2\) is checked separately, using the one residue of the position modulo \(h^2\) and checking the exponent of p in h. Each difference from the initial disk reading in each window agrees with the corresponding prefix of those bits.

| Window | Primes | Marks | Disk readings | Prime verified |
|---:|---:|---:|---:|---:|
| 1 | 337,510 | 347,363 | 23 | 9,923,752,829,777 |
| 2 | 337,103 | 346,969 | 23 | 9,958,034,144,537 |
| 3 | 336,415 | 346,418 | 2 | Even |
| 4 | 337,231 | 347,175 | 23 | 9,987,454,914,377 |
| 5 | 337,268 | 347,215 | 23 | 10,007,118,262,697 |
| 6 | 337,692 | 347,524 | 2 | Even |
| 7 | 336,844 | 346,793 | 23 | 10,052,987,017,937 |
| 8 | 337,244 | 347,079 | 23 | 10,072,831,673,537 |
| Total | 2,697,307 | 2,776,536 | 142 | 6 |

The disk queries took 1.281 single-thread CPU seconds. The separate prime sieve took 0.174 seconds and identifying the extra marks took 0.195 seconds. Timings exclude verification of the six returns. All six had one solution in each of the three forms and agreed with FLINT. The fixed starts and much smaller numbers serve as a correctness check.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_windows.py
~~~
