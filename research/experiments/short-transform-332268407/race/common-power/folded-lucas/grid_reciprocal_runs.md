# Seven primes by division

Allowing the offset to move gives [18 straight lines of ten primes](grid_reciprocal_ten.md). The [translated search](grid_reciprocal_template.md) uses the same spacings across 1,100 rows.

Choose **7 primes by division** in the menu beside **Trace ×5 ray** and select a span. The arrows visit seven prime pixels in either half of the viewer. The chart lines up their neighborhoods and the eighth, composite pixel in each run. [Open Prime Grid](<../../../../../../Explore Prime Grid.html>) · [Full-size chart](<../../../../../figures/Seven primes by division.png>)

For a span T, read the numbers
\[
                         n_d=1+T/d,\qquad d=1,2,\ldots
\]
starting at 1 and stopping at the first noninteger or composite. Five spans attain the maximum length of seven in the viewer. The same relation gives a fast trial-division screen for a **new** set of 8,388,608 numbers with over 100 million digits. It established compositeness at 349,546 positions. The 8,039,062 remaining positions have unknown primality.

A [randomized version](grid_reciprocal_density.md) gives a prime-presence lower bound above 50% for 512 fresh rows. A [two-sum search](grid_reciprocal_score.md) uses 620 fresh rows to allow for ambiguity when more than two positions are prime. The cost of evaluating its sums is still open.

## What appeared in the viewer

| Span T | First prime | Seventh prime | Eighth number | Least factor |
|---:|---:|---:|---:|---:|
| 5,516,280 | 5,516,281 | 788,041 | 689,536 | 2 |
| 18,164,160 | 18,164,161 | 2,594,881 | 2,270,521 | 11 |
| 51,755,760 | 51,755,761 | 7,393,681 | 6,469,471 | 211 |
| 175,472,640 | 175,472,641 | 25,067,521 | 21,934,081 | 13 |
| 322,030,800 | 322,030,801 | 46,004,401 | 40,253,851 | 11 |

Seven integral quotients require T to be a multiple of 420. All seven exceed 1, so the prime condition requires even quotients and hence a multiple of 840. The viewer's progression sieve checked all 1,278,186 positive multiples of 420 through 536,838,144. A second scan used the 639,093 multiples of 840. FLINT agreed at all 6,760 pixels on the chart. Each upper pixel has a lower reflection carrying the same number. Chromium and WebKit passed the five tours in both the combined and individual views. [Scan](grid_reciprocal_runs.py) · [Chart replay](grid_reciprocal_runs_view.py)

The first eight-prime run outside the picture occurs at **T = 7,321,991,040**. Of the next 4,038,782 multiples of 1,680 through that value, 288 passed simultaneous trial division through 251. Exactly one passed all eight primality checks. Its ninth number is 813,554,561, divisible by 79.

## Can nearby hits predict the eighth?

Set \(T=1680k\). First take \(2^{26}<k\le2^{26}+2^{25}\). The smallest eighth number exceeds the preceding search range. The comparison rate uses all eligible targets, with a second reference computed within the same blocks of 4,096 k values as the predictions.

| Eighth number | All prime targets / eligible | First four prime, hits / eligible | Expected from local blocks |
|---|---:|---:|---:|
| Before screening | 6,225,300 / 33,554,432 (18.55%) | 2,649 / 17,041 (15.54%) | 3,162.26 |
| Passing primes through 251 | 6,225,300 / 14,733,227 (42.25%) | 2,649 / 6,355 (41.68%) | 2,686.41 |

The four-prime condition predicts a *lower* raw rate. For \(p>7\) the forbidden residues \(T=-d\bmod p\) are different for each d from 1 through 8. For uniform k modulo p, knowing the first j positions passed p leaves \(p-j\) residues, one of which eliminates the eighth. The ratio to the ordinary pass probability is
\[
 \frac{1-1/(p-j)}{1-1/p}=1-\frac{j}{(p-1)(p-j)}.
\]
The product for \(j=4\) and primes 11 through 251 is 0.83884 over a full joint period. The observed raw prime count divided by its local reference was 0.83769. After trial division the ratio was 0.98608.

Only twelve rows had the first seven positions prime. Five eighth numbers passed through 251 and all five were prime. A larger replication used \(2^{30}<k\le2^{31}\), keeping the numerical ranges disjoint. Of 1,073,741,824 new rows, 234 had the first seven prime, 75 eighth numbers passed through 251, and **31 were prime**. An independent wheel and deterministic Miller–Rabin implementation reproduced these counts. The 75 local comparison blocks contained 50,577 primes among 135,007 eligible targets. Sampling one eligible position per block uniformly and independently gives a reference mean of 28.10 with standard deviation 4.19. The observed excess of 2.90 is small on that scale. The data give little reason to prioritize the eighth position after screening.

## Compressing an entire row

In the [earlier grid](grid_radial_shift.md) the factors \(d=W/a\) put all screened candidates at addresses \(T+d\) in 62 intervals of combined length about \(1.50\times10^{30}\). Here the change of candidate family allows every consecutive d from 1 to B. It removes the 35-bit scale cap and uses a different primality certificate. The earlier probability bounds apply to the earlier sampling rules. The probability of a prime in this fixed row is unknown.

Take
\[
 B=2^{23},\quad L=\operatorname{lcm}(1,\ldots,B),\quad
 s=320090954,\quad T=2^s L,\quad 1\le d\le B .
\]
L has 12,101,880 bits. With \(N=332192810\), we have \(2^{N+23}\le T<2^{N+24}\). All \(n_d=1+T/d\) have 100,000,001 through 100,000,008 digits. The identity \(d n_d=T+d\) places the products in one consecutive interval and gives
\[
 \prod_{d=1}^B n_d = \binom{T+B}{B}.
\]

### At most one elimination per trial prime

For odd prime p let \(w=p^e\) be its largest power at most B, allowing \(w=1\) for \(p>B\). If w does not divide d, then \(n_d=1\bmod p\). Otherwise write \(d=wu\). The full set of possibilities is
\[
      1\le u\le\lfloor B/w\rfloor < p,\qquad
      p\mid n_d \ \Longleftrightarrow\ u=-T/w\bmod p.
\]
Thus one remainder determines the only possible address \(wu\). All labels are odd. The same argument for every p proves pairwise coprimality. The mask uses one bit per d, starting with d = 1 in the low bit of the first byte. Set bits survived trial division. [Screen and Proth bases](grid_reciprocal_proth.py) · [1 MiB mask](grid_reciprocal_proth.mask)

| Trial limit | Odd primes reached | Divisibility hits | Distinct exclusions | Survivors |
|---:|---:|---:|---:|---:|
| 8,388,608 | 564,162 | 339 | 339 | 8,388,269 |
| 16,777,216 | 1,077,870 | 357,132 | 349,546 | 8,039,062 |

The Python replay reduces T modulo the products of \(pw\) in a tree and divides the leaf remainders by w. An independent GMP implementation propagated products of sibling subtrees modulo the powers w, with ordinary remainders above B, then applied \(2^s\bmod p\). Both masks agreed bit for bit. Full-size spot checks include \(d=7,812,500\) excluded by 5 and \(d=6,505,028\) by 16,777,213.

One low-priority CPU replay used 0.086 seconds to generate the inputs, 3.133 seconds to screen the row, 0.342 seconds to select bases and 0.147 seconds for checks. These timings cover preparation only.

### A deterministic proof for each survivor

Write \(d=2^j u\) with u odd. Every label equals 1 modulo \(2^s\) and is below \(2^{2s}\). This is Proth form since its odd multiplier after extracting all powers of two is smaller than that power of two. For each survivor choose the first prime \(r>B\) with Jacobi symbol \((r/n_d)=-1\). Quadratic reciprocity gives
\[
      (r/n_d)=(n_d/r)=(d/r)((T+d)/r).
\]
The first base 8,388,617 covered 4,020,150 survivors. The first 23 bases covered all survivors. Only \(d=975138\) needed 8,388,953. Independent sign tables and Euler checks on samples reproduced the schedule. For each survivor, the exact prime condition is \(r^{(n_d-1)/2}=-1\bmod n_d\).

### Testing many positions with a common power

Group labels having the same r. Let M be their product. The following gives the product of **exactly the prime labels** in that group.
\[
 E=T/(2B),\qquad x=r^E\bmod M,\qquad
 G=\frac{\gcd(M,x^{2B}-1)}{\gcd(M,x-1)}.
\]
For a prime label, \(x^{B/2^j}=r^{u(n_d-1)/2}=-1\bmod n_d\) by Euler's criterion and the chosen sign. For a prime factor p of M to survive the quotient it must divide some \(x^{2^i}+1\), \(0\le i\le23\), by repeated difference of squares. Since \(v_2(E)=s-1\), the order of r modulo p is then divisible by \(2^s\). This forces \(p=1\bmod 2^s\). The cofactor of p in its label also equals 1 modulo \(2^s\), and their product is below \(2^{2s}\), forcing the cofactor to be one. Pairwise coprimality gives the stated product with each prime included once.

The [small-grid replay](grid_reciprocal_batch.py) compared both methods with FLINT on 3,224 screened entries across 180 rows. Both recovered the same 344 prime appearances. Timings are medians of five repetitions on one CPU thread, including product formation and recovery, with bases prepared in advance.

| B | Survivors | Primes | Separate Proth ms | Grouped ms |
|---:|---:|---:|---:|---:|
| 8 | 363 | 55 | 0.252 | 0.306 |
| 16 | 757 | 153 | 0.814 | 0.944 |
| 32 | 816 | 76 | 1.615 | 2.591 |
| 64 | 848 | 46 | 3.758 | 15.074 |
| 128 | 440 | 14 | 6.361 | 61.718 |

At full size, the group moduli together require over **333 TB** per dense residue set. For ordinary binary powering, E has N bits and needs \(N-1\) squarings. Assuming each squaring reads and writes a full dense residue once, the traffic is at least \(2\lfloor8039062N/8\rfloor(N-1)\) bytes. At 320 GB/s this costs over 21,977 years of bandwidth for the full scan, before arithmetic. This bound is specific to that implementation.

An alternative exact interval test first screens through B and then marks \(d=-T\bmod h\) whenever \(1\le d\le B\), for every integer \(B<h\le\lfloor\sqrt{T+1}\rfloor\). A surviving composite has a divisor in that range. For a prime label every divisor of \(dn_d\) below \(n_d\) divides d. The test agreed with all 36 positions at B = 8, 12 and 16. The 16-position example visited 1,229,398 steps. The prize-size upper endpoint is at least \(2^{166096416}\). Both implementations leave the primality search computationally impractical.

## Replay

Run these scripts from this folder. The chart additionally uses Matplotlib. The replay checks SHA-256 on the packed mask and the 8,388,608-byte array of one-based base indices with zero at exclusions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_runs.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_proth.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_batch.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --with matplotlib --python 3.12 python -B -u grid_reciprocal_runs_view.py
~~~

~~~text
mask   f1e7049e64fceba21aca4cf545bf6d549711c5c7e79ee88c22958f64b99663d7
bases  ac1904bb92ec8eab9765376831afa08eb1ec2ccdf9d7d7fcdc428468f74c458b
~~~
