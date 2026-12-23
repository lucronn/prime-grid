# Sanity check on the shared base-three prime test

The test classified every candidate correctly in 48 reduced batches. It took **10.0 times as much CPU time** as separate Proth tests. At full scale a conventional shared residue still needs over 36.5 T4-years of writes under the bandwidth assumptions below. I would drop this implementation from the one-year search plan. A separate small-divisor screen certified **214 composites** in the new 8,388,608-position grid. The remaining 8,388,394 positions are unresolved. [Test and decoder](grid_gaussian_scalar.py) · [Divisor screen](grid_gaussian_scalar_sieve.py)

## What the visualizer predicted

The spacing replay used the HTML viewer's own primeProgression function. Across 151,305 positions the largest overlap occurred at an exponent gap of 12 in both samples. The multiplier \(3^{12}-1=16\cdot5\cdot7\cdot13\cdot73\) makes both numbers in a pair hit the same forbidden residues at those four odd primes.

| Sample | Observed prime pairs | Expected before controlling for these primes | Expected after controlling | Adjusted ratio |
|---|---:|---:|---:|---:|
| First | 725 | 448.12 | 717.79 | 1.010 |
| Held out | 685 | 454.90 | 728.53 | 0.940 |

The excess disappeared on the held-out sample. The useful information here was which divisors to check together. [Spacing method](grid_proth_windows.md) · [Replay](grid_companion_powers.py)

I also checked the diagonal \(1+32768k\). All 2,731 pixels with \(k=1\bmod6\) were divisible by 3. For \(k=5\bmod6\) the viewer and FLINT agreed on 422 primes in 2,730 positions. Within each of 344 batches of up to eight labels, k was constant modulo 16. The common exponent \(16384\operatorname{lcm}(k)\) recovered exactly the product of the primes in that batch. Dividing the shifted result by the common k residue modulo 16 gave the count. All full eight-label **input** products shared the same low 19 bits, while the counts ranged from zero through four.

## A common test with a 24-bit count

Set \(r=15,\ T=2^r,\ B=328,\ R=2^B,\ s=235387244,\ F=2^s\).
Let \(W=\operatorname{primorial}(2^{26})/6\), \(L=FW\), and \(c=1+2^{24}\).
For \(0\le h<256,\ 0\le t<T\), write

\[
 \beta_h=1+3\cdot 2^{24+h},\quad
 c_t=c^{\operatorname{popcount}(t)\bmod 2},\quad
 u_t=\prod_{j\ \mathrm{set\ in}\ t}(1+R^{2^j}),\quad
 v_{h,t}=\beta_h c_t u_t,\quad N_{h,t}=1+Lv_{h,t}.
\]

The labels span **100,000,009 through 103,235,435 decimal digits**. They avoid all primes through \(2^{26}\). Indeed \(W=1\bmod3\), \(u_t=(-1)^{\operatorname{popcount}(t)}\bmod3\), and \(v_{h,t}=1\bmod3\). Thus every N is 5 modulo 12. Put \(A=c\operatorname{lcm}_h\beta_h,\ H=A u_{T-1}\). Every v divides H with odd quotient. The replay bounds \(WH<F\), so \(N<F^2\).

For any selection with product M the exact identity is

\[
 D=\gcd(M,3^{L H/2}+1)=\prod_{\text{selected prime labels}}N_{h,t}.
\]

At a prime label, 3 is a quadratic nonresidue. Euler's criterion still holds after raising its value of \(-1\) to the odd power \(H/v\). Conversely, any common prime divisor q has 3 of order with exact two-part F. Hence \(q=1\bmod F\). If q properly divided a label, its complementary factor would also be 1 modulo F, forcing \(N\ge(F+1)^2\). This is impossible. To prove distinctness, apply the decoder below directly to each raw singleton product \(N_{h,t}\). It recovers the single position \((h,t)\) regardless of primality. Every composite singleton gives \(D=1\). These facts exclude repeated copies of a prime in D even if some composite labels share factors.

Since \(u_{T-1}(R-1)=R^T-1\), the same test works with \(X=3^{LA/2}\bmod M\) and \(D=\gcd(M,X^{2^{BT}}+X)\). This multiplies the original exponent by the odd number \(R-1\) and introduces the unit X. Either calculation still requires arithmetic modulo M or an equivalent representation. One label can instead be proven prime directly by \(3^{(N-1)/2}=-1\bmod N\) using the same order argument.

Let \(f_{h,t}\) indicate membership in D. From \(s>BT\) all terms of order two and higher vanish in the shifted window

\[
 Z=W^{-1}\left(\left\lfloor D/2^s\right\rfloor\bmod 2^{BT}\right)
 \bmod 2^{BT}=\sum f_{h,t}v_{h,t}.
\]

Every v is 1 modulo \(2^{24}\), so the first 24 shifted bits after unscaling give the count exactly. For the complete bitmap define \(b_t=\sum_h2^hf_{h,t}\). Since \(u_t=\sum_{m\subseteq t}R^m\), digit m of Z is

\[
 X_m=\sum_{t\supseteq m} c_t(3\cdot2^{24}b_t+\operatorname{popcount}(b_t)).
\]

Every digit is at most \(Tc\sum_h\beta_h<2^{321}<R\). Subtract upper half blocks from lower half blocks for each index bit to invert the sums. Divide by \(c_t\), then by \(3\cdot2^{24}\). The quotient is the row mask and the remainder is its population count.

## What was actually computed

The ordinary diagonal above tests the shared exponent on real pixels. The following 48 batches exercise the new coefficient formula end to end with \(W=\operatorname{primorial}(19)/6\), four columns, and 16 consecutive odd s values per row of the table. Replace 24 by d in the formula for \(\beta_h,c\).

| r | d | B | Initial s | Candidates | Primes | Separate CPU ms | Shared CPU ms | Sparse shared CPU ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 6 | 24 | 137 | 256 | 6 | 1.60 | 8.79 | 9.80 |
| 3 | 6 | 24 | 233 | 512 | 8 | 8.27 | 92.34 | 92.17 |
| 2 | 24 | 64 | 347 | 256 | 4 | 8.63 | 84.11 | 89.10 |

The same single-threaded FLINT backend performed all three tests. Shared timings include the product and gcd. Timings exclude building labels, decoding and FLINT's independent primality decisions. The ratios only describe these reduced sizes.

For a direct counterexample to reading the answer off the input, take the third row at \(s=347\). The pairs of coordinates \((h,t)=\{(0,0),(3,3)\}\) and \(\{(3,0),(0,3)\}\) have the same product modulo \(2^{435}\). Their gcd products encode **zero and one primes** respectively. Exchanging columns cancels the quadratic term in their products, leaving the difference \(L(\beta_0-\beta_3)(u_0-u_3)\). This rules out using that input window alone.

For a full-width **decoder control**, the viewer supplied the primality flags of the odd numbers from 3 through 16,777,217. A separate sieve verified each one. Evaluating the weighted sum by a product recursion supplied a 1,343,488-byte window. Decoding recovered all 8,388,608 flags, including 1,077,870 set positions, in 0.076 CPU seconds. The output SHA-256 was 52cb0f470641afc72159aca77e545620cc8f2d1de11f1de9268b467ba59f6f45. Computing the prize-grid D that would supply its own window remains unresolved. [Earlier elliptic decoder](grid_gaussian_bitmap.md)

For the **actual prize-size labels**, the split sieve tested every prime in \((2^{26},2^{26}+2^{15})\). It matched 4,096 inverse products from twelve low bits against 4,096 combinations of three high bits, column and parity. Of 1,784 divisors tested, 198 struck 214 distinct labels. The simple uniform-residue expectation \(\sum_q 2^{23}/q\) is 222.95. The screen took 0.52 CPU seconds plus 0.77 seconds to form W and 0.07 seconds for verification and a control. Every strike passed a separate modular check. A direct scan at 67,111,381 recovered exactly \((84,12416),(205,15724)\). I also constructed the full 334,854,253-bit integer \(N_{0,8114}\) and divided it exactly by **67,108,933**. Sorted little-endian uint32 triples \((q,h,t)\) have SHA-256 a28bb5c200ef7331f0397fb623358e296507d13ec1d14c83fdcd12432a88b74e.

## Why a small answer still takes too long

The product of all labels occupies 353.964 decimal TB. The sparse chain uses 342,978,826 binary squares including the 96,843,680-bit prefix WA. Writing one full residue per square at a sustained 320 GB/s costs 12,022 device-years for that product, before reads or arithmetic. Even replacing products with least common multiples has a substantial cost.

Partition t into 256 blocks of 128 consecutive rows aligned at multiples of 128. Within one block the high factors of u are common. For each prime p dividing labels in the block, choose an anchor label of greatest p-adic valuation. Each other occurrence of \(p^e\) in the block contributes e copies of p to the product divided by the LCM. To bound these losses, compare that label with the anchor. Their multipliers v agree modulo \(p^e\) and are units there.

Order the two distinct low row indices as \(t>u\). Cancel common factors and set \(a=t\setminus u,\ b=u\setminus t\) on their bit sets. Let d be the difference of their full row parities. Then \(p^e\) divides the absolute difference

\[
 \left|\beta_h c^{\max(d,0)} u_a-\beta_g c^{\max(-d,0)}u_b\right| < 2^{328a+307}.
\]

Here \(a>b,\ u_a<2R^a,\ \beta_h<2^{281},\ c<2^{25}\). For equal columns cancel the common seed. For equal rows use the seed difference alone. For any one p and fixed anchor a class identifies the other label uniquely. The top differing bit determines which side contains the anchor, and the changed bits and ordered seed pair recover its partner. Thus all powers assigned to one class divide its fixed nonzero difference together. High row parity can flip d throughout a block, leaving all bounds the same.

There are 1,576 distinct triples \((a,b,d)\) and \(256\cdot255+1\) ordered column classes including the pooled equal columns. Adding \(\binom{256}{2}\cdot281\) for equal rows gives at most 2,287,537,404,776 lost bits. For any K selected labels one block contains at least \(\lceil K/256\rceil\) of them. Its LCM therefore exceeds

\[
 2^{332192809\lceil K/256\rceil-2287537404776}.
\]

| Selection | K | Minimum decimal GB for a common residue | One write per square at 320 GB/s, device-years |
|---|---:|---:|---:|
| All remaining positions | 8,388,394 | 1,074.7 | 36.50 |
| Independent model for 50% | 4,852,030 | 501.1 | 17.01 |
| Union bound for 50% | 3,500,000 | 281.7 | 9.57 |

The last two rows assume marginal prime probabilities at most one in seven million, a favorable rounding of the conventional rough-number heuristic \(e^\gamma\log(2^{26})/\log N\). The union bound permits dependence. Both rows are conditional on those marginal estimates. A better selector would need fresh evidence for its own rates. The byte estimates cover the specified binary chain with a full-width write each square, including implementations that distribute the same chain over several moduli. Algorithms avoiding those writes need a separate analysis.

The historical Mersenne projection of 110,663 T4-years uses different odds and a different test. The current experiments establish no reduction in that estimate. [Archived benchmark](<../../../../../eff-prime-search/README.md#L1130>)

## Replay

Run in this directory with Node, RTK and the cached Python packages.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_scalar.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_scalar_sieve.py
~~~
