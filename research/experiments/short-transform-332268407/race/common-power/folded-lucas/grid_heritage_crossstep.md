# Reusing a common power across 127·2ʲ + 1

Across the [Bernoulli grid](grid_heritage_binary.md), eight periodic strikes proved **55,007 additional candidates composite**, leaving **13,787,357**. Checking all primes through the largest of those eight divisors eliminated **2,309,928 more**, leaving **11,477,429**. [Gap replay](grid_heritage_crossstep.py) · [Full sieve and visual check](grid_heritage_sanity.py)

## Sanity check at the same divisor limit

The visualizer picked the same diagonal shift of 2,310 at width 150 among 9,818,625 placements. Its 60,179 matches comprised 30,702 above center, six on the fold and 29,471 below. The gap is divisible by 2, 3, 5, 7 and 11, so it preserves those divisibility tests away from the fold. The visible lengths and small divisors alone predicted the winning shift.

I held that choice fixed and extended both halves to indices 294,913 through 311,296, beyond the [previous sample](grid_heritage_menu.md). Of **4,915,200 new pairs**, 165,938 passed trial division through 719 on both sides. FLINT and a separate sieve agreed on 43,492 prime pairs. Randomly pairing within each signed diagonal and block of 256 indices gives a mean of 43,403.59 and a reference standard deviation of 98.82. The difference was +0.89 standard deviations. The [preceding panel](grid_heritage_menu.md) had a difference of −1.36.

| Selection rule after the joint screen | Picks | Prime destinations | Yield |
|---|---:|---:|---:|
| Pick when the source is prime | 85,029 | 43,492 | 51.15% |
| Screen destinations through 2,657 and sample with seed 2,310 | 85,029 | 51,595 | 60.68% |

The deeper screen retained 140,146 destinations. The comparison holds the number of picks fixed. It measures prediction on small numbers. The prize-size calculation below tests exact divisibility on a separate family.

For \(N_j=1+127\cdot 2^j\), keep all even \(332192804\le j\le466410530\). I compared the eight classes with every trial prime through 689,261, the largest divisor in their table. The last two columns cover the same exponents through 420,552,290, the endpoint of the [earlier modeled 50% schedule](grid_heritage_binary.md#trial-screen-and-price-of-direct-testing).

| Trial divisors | Candidates left in full interval | Full tests through endpoint | Projected T4-years |
|---|---:|---:|---:|
| Through 65,536 | 13,842,364 | 9,112,366 | 727,544 |
| Through 65,536 plus eight gap divisors | 13,787,357 | 9,076,204 | 724,656 |
| Through 689,261 | 11,477,429 | 7,555,680 | 603,260 |

The full sieve removed **2,364,935** from the first row, including all 55,007 gap exclusions. This cuts the projected work for that interval by 17.08%. The surviving prefix requires 2,843,741,486,203,846 updates. Each estimate uses the archived 6.689922 ms Mersenne update, extrapolated to this family. The candidate sets retain every possible hit in that prefix. The 50% figure comes from the original heuristic and the GPU rate on this family is unmeasured. The [Mersenne estimate](grid_census.md#costs-and-assumptions) is about 165,479 T4-years before confirmation.

For each odd trial prime \(q\ne127\), put \(j=332192804+2i\). A hit requires \(4^i=-(127\cdot 2^{332192804})^{-1}\bmod q\). The sieve tabulates short blocks of successive powers and checks offsets over the period \((q-1)/2\). Independently, the order \(d\) of four computed from the prime factors of \((q-1)/2\) gives an exact check. A hit exists precisely when \((-127)^d=1\bmod q\), since the nonzero residues form a cyclic group and the first exponent is even. All hits then lie in one class modulo d. The replay checked that equivalence, the complete class and the signed power \(2^{j+7}-2^j+1\). The primes 2 and 127 never divide a label.

The extension took 2.23 CPU seconds in one run including period checks. All 384 direct gcds against the primorial agreed at the beginning, middle and end. The SHA-256 of the packed mask in the format below is 2fdd5b3074d288577f89dc0c700ee42201dd1fe497118a611512b900c9dee1e7. Over the survivors, \(\sum(j+6)=4582955829997114\). The [LCM bound](grid_heritage_selector.md#why-the-lcm-enters-even-after-elimination) still requires over 571.83 decimal TB for the dense universal modulus.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_sanity.py --viewer --primorial
~~~

## What the eight gap classes share

One shared 844,272,449-bit integer supplied exact 64-bit words for all 13,842,364 entries of the preceding screen. Preparing it took 2.269 CPU seconds. Reading, hashing and counting took 0.388 CPU seconds. This shares 22 squarings from the seed \(3^{127}\). The full test needs at least 332 million. The adjacent-exponent calculation below explains where simple transfer becomes costly.

## Exact exclusions from gaps

For \(P=127,\ N_j=1+P2^j\) and even d,
\[
 N_{j+d}=2^dN_j-(2^d-1),\qquad
 \gcd(N_j,N_{j+d})=\gcd(N_{j\bmod d},2^d-1).
\]
Any nontrivial gcd gives a common divisor throughout the exponent class. For every even d through 6,144 and every even \(0\le r<d\), I checked this small gcd. The table lists classes that struck new entries in order, starting with the 65,536 sieve. FLINT verified all eight primes and independent modular powers at every newly excluded exponent checked \(2^{j+7}-2^j+1\).

| d | r | Divisor | Newly excluded |
|---:|---:|---:|---:|
| 3,736 | 3,548 | 597,761 | 5,135 |
| 4,126 | 1,936 | 165,041 | 6,685 |
| 4,342 | 238 | 91,183 | 6,494 |
| 4,820 | 3,170 | 689,261 | 9,937 |
| 4,868 | 1,018 | 116,833 | 7,405 |
| 4,994 | 3,712 | 344,587 | 5,816 |
| 5,494 | 4,870 | 65,929 | 5,239 |
| 5,832 | 2,566 | 139,969 | 8,296 |

A repeat gap census took 8.18 CPU seconds. The low-bit-first mask, bit i for \(j=332192804+2i\), has SHA-256 879cd1d2617f6bb105e623c6c1c6b0a88283d54f8fc738ca9e24cc36757b4d9d. The reduction is 0.3974% of the previous pool. The sieve now covers selected larger divisors with gaps in the range of tested primes.

## Shared checkpoint

Take \(A=3^{P2^{22}}=P^2X+g,\ 0\le g<P^2\). At \(b=2^j\) write \(X=S+bR+b^2Q\), with all three digits below b. Then
\[
 U=P^2S-PR+Q+g\equiv A\bmod N_j .
\]
Shifting j by two moves the three word offsets by zero, two and four bits. This extends the [shared Mersenne reads](principal_trace_fold.md) to alternating weights and a nonbinary coefficient.

Let \(F=2^{j-48}\), so \(Q<F\) by the bit length of A. Read
\[
 V=P^2\lfloor S/F\rfloor-P\lfloor R/F\rfloor,\quad
 D=P2^{48},\quad V=kD+r,\qquad 0\le r<D .
\]
Since \(-1\le k<P,\ 0\le g<P^2,\ F\ge2^{16}\), one has
\[
 -P-1<(U-kN_j)/F-r<P^2+2.
\]
Thus \(P+1\le r<D-P^2-2\) certifies the exact quotient k. Every survivor passed. The low word is \(U-k\bmod 2^{64}\). The reader also checked 3,072 reduced words directly. The 116,602,656-byte padded table and direct GMP remainders agreed at these exponents.

| j | Low word in hex |
|---:|---|
| 332,192,810 | 19e5b1e1a2374930 |
| 399,301,692 | 261a0429053e762f |
| 466,410,530 | f257ba5bcc47a681 |

The little-endian word stream in increasing j has SHA-256 3056551ceeee0f05e64343750b11cbd85694e02702186cd7f32639397b90e81b. The timings above exclude sieving and independent checks.

## Transferring a completed power

Let \(N=N_j,\ M=N_{j+2}=4N-3,\ E=(N-1)/2\). If \(3^E=r+Nq\), the next Euler test reads
\[
                  (r+3q/4)^4=-1\bmod M.
\]
The residue of q modulo M suffices. One power modulo NM produces r and the required quotient residue simultaneously. Among 125 smaller pairs this matched all direct values and all eight destination primes verified by FLINT. Median CPU times in six alternating trials for the two outputs were 0.855 ms with the shared power versus 0.905 ms directly at even \(8\le j\le256\). On eight pairs \(j=256,512,\ldots,2048\) the corresponding times were 13.233 and 7.192 ms.

At the first reduction of the actual integer \(A_t=3^{P2^t}\), let \(B=\lfloor\log_2 A_t\rfloor\), \(q=\lfloor A_t/N\rfloor\). The first t is 21 for 9,275,789 entries and 22 for 4,566,575. The two B values are 422,136,224 and 844,272,448. For
\[
 w=\min(B-j-7,\,2j+12-B)
\]
there is no representation \(q=u/v\bmod M\) with \(|u|,v<2^w,\ v>0\). Indeed \(2^{B-j-7}\le q<2^{B-j-5}\), so \(0<qv-u<2^{j+8}<M\). This gives \(w\ge64\) on 13,842,357 entries and \(w\ge10,000,000\) on 12,295,319. The bound concerns the height of the rational correction. Shared bit windows can still compute some of its digits cheaply.

## A limit on circular folding and sparse updates

Expand \(3^E\) in base N. The digit count \(T=\lfloor E\log_N 3\rfloor+1\) satisfies \(2^{j-23}<T<2^{j-21}\) in the grid. For a prime M, \(N=3/4\bmod M\) is a nonsquare because \(M=5\bmod12\). Its multiplicative order contains \(2^{j+2}\), so a repeat of weights \(N^a=\pm N^b\bmod M\) needs \(|a-b|\ge2^{j+1}\) for distinct positions. Even allowing a sign, every weight in the entire expansion is different.

This extends to successor pairs from the previous 13,842,364 survivors. For \(M=N_{j+d}\) use Jacobi reciprocity and \(N_j\equiv (2^d-1)/2^d\bmod M\) to compute
\[
                 (N_j/M)=(N_{j\bmod d}/(2^d-1)).
\]
There were 7,473,737 negative, zero vanishing and 6,368,626 positive symbols. All 2,408,567 pairs at distance two were negative. At each negative pair, primality of M forces order divisible by \(2^{j+d}\), giving the same distinctness.

For a reader accepting arbitrary T-digit inputs, grant any decoder and any baseline state. Suppose a single changed digit alters at most h out of at most \(2^{64}\) stored 64-bit words. There are at most \((1+2^{64}(2^{64}-1))^h\) possible changed states by listing addresses and new values with a padding symbol. Inputs having one unit digit at each possible position require T different states. Thus \(128h>j-23\), requiring at least **2,595,257 changed words** per update in the worst case at the first surviving exponent.

A second bound also holds at composite M for d equal to two. Any block of \(a=j/2+3\) adjacent base-N digits restricted to \(0,1,2,3\) has \(4^a\) different effects modulo M. Cancel the offset, a unit since \(\gcd(N,M)=1\), and multiply by \(4^{a-1}\). A collision would force
\[
 M\mid\sum_{k=0}^{a-1}e_k3^k4^{a-1-k},\qquad |e_k|\le3.
\]
The absolute value is at most \(3(4^a-3^a)<M\). Equality to zero forces every coefficient zero by repeatedly reducing modulo four from the high k end. Enumeration confirmed all block values at j equal to 2, 4, 6 and 8. These reader bounds allow a specialized algorithm to exploit restrictions on the actual power digits or seek only a primality bit.

## Replay

The default run verifies saved strikes and reduced transfers, and computes the successor census. The two flags repeat the full gap search and the common power.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_crossstep.py --rebuild --full
~~~
