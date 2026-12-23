# Reusing known factors and narrowing the final Proth test

The [wide progression](proth_cm58wraplogroot.md) has **45,791 additional
proven composites** in its extension. Reapplying deeper work on the old
prefix brings the full count to 246,208,575 proven composites and
**22,226,881 unresolved**. The [replay](proth_cm58wraplogreuse.py)
updates the mask in memory in 0.273 CPU seconds without repeating a
trial sieve.

For the one-measurement method, a rule using the local gap between
survivors permits **one test at s = 25** with a modeled recovery
probability above 50%. Previously the one-test case used s = 36.
The factor \((s-1)M\) in the precision requirement drops from
11,626,748,245 to 7,972,627,368 bits. Evaluating the root sum at that
precision remains open. The direct product still starts with \(2^M\)
entries.

## Actual transferred divisors

Use \(M=332192807,\ Q=2^M,\ Z=2^{28}\) and
\(n_t=1+(2+3t)Q,\ 0\le t<Z\). For each archived prime
\(Z<p<2^{30}\), compute \(h=-2^{-M}\bmod p\) from its source
index. The [paired records](paired_band.md) give two formulas.
For Riesel index i use \(-2(2^{30}+1+6i)\). For Proth index j
use \(5^{24}(1+6j)2^{-55}\). In the second case, multiply twice
by \(5^{12}\), dividing modulo p by \(2^{27}\) and \(2^{28}\)
respectively. For each division of v by \(2^b\), add
\(p[-v/p]_{2^b}\) to v and shift by b bits. The odd inverse of p
starts at \((3p)\mathbin{\mathrm{xor}}2\) modulo 32. Three Newton
lifts suffice for both shifts. This avoids powering at the target
exponent during the transfer.

The [old prefix](proth_eta_band.md) needed only \(h=2\bmod3\).
A multiplier in the extension may exceed p. Take
\(j=[(2-h)p]_3\) and \(t=(h+jp-2)/3\), using \(p^2=1\bmod3\).
This finds the only possible t because \(Z<p\). Keep positions
that survive the 28-bit trial mask.

| Source or result | Old prefix | Extension |
|---|---:|---:|
| Riesel records | 9,017 | 25,880 |
| Proth records | 6,811 | 20,490 |
| Distinct index and prime pairs | 15,669 | 45,846 |
| Distinct indices | 15,644 | 45,789 |

Of the 46,370 extension records, 20,851 used j = 0, 20,018 used
j = 1, and 5,501 used j = 2. Fifty-seven new indices have two
different factors. For example \(p=295712687\) divides
\(1+201344831\cdot2^M\) at \(t=67114943\). The replay checks
every distinct pair using FLINT primality and a direct positive
power of two at the target exponent. The SHA-256 of the extension
pairs sorted by t then p, each stored as two little-endian unsigned
32-bit integers in memory, is
~~~text
f65e1cbc56953a020f315e9f25ceeaf4f8ac79d20b0d5ea9de146b19a8f1bafc
~~~

Two further indices survive those screens with
\(2+3t=2\cdot625^3\) and \(2^7\cdot163^3\) respectively.
At \(t=162760416,184778538\), the exponents \(M+1,M+7\) are
multiples of three. Thus \(1+x^3=(1+x)(x^2-x+1)\) supplies
proper factors. The extension loses 0.26206% of its 17,473,554
original survivors. In the old prefix all translated records
overlap the [deeper results](proth_eta_band34.md), which already
exclude 1,028,046 of the 5,827,164 trial survivors.

| Quarter | Original survivors | Now unresolved |
|---|---:|---:|
| 1 | 5,827,164 | 4,799,118 |
| 2 | 5,823,923 | 5,808,562 |
| 3 | 5,825,172 | 5,809,953 |
| 4 | 5,824,459 | 5,809,248 |

Use the replay's refined_mask on the original wide bytes to obtain
the low-bit-first mask. Its SHA-256 is
~~~text
b7b6e1684a3bb8d52be1b2fa2fb12ef94431e5f135fce1ceab8e2d181fed8d3f
~~~

## A shorter list after the root measurement

Assume a positive estimate of the [original root sum](proth_cm58wraplogroot.md)
with relative error at most \(2^{-30}\). Put \(x=\widehat X_s^{-1/s}\).
Test, in increasing order, the first c surviving multipliers above
\(x-0.02\). Stop on a successful Proth proof, then verify it independently.
The replay calls this decoder shortlist. Its bound counts the event
that the very first prime falls in the list.

| s | c, before independent repeat | Modeled recovery floor |
|---:|---:|---:|
| 28 | 1 | 54.3396% |
| 25 | 1 | 50.2579% |
| 24 | 2 | 50.5081% |
| 23 | 4 | 50.5543% |
| 22 | 7 | 50.1544% |

These are prior-model calculations on the original 28-bit trial
mask, before revealing the deeper factors. The calculation uses its
original clean-label lower marginal \(l=149\cdot10^{-9}\),
survivor upper marginal \(h=151\cdot10^{-9}\), and shared-residue
bounds through joint order 13. The recovered deterministic factors
can only remove false candidates from the decoder. Updating those
marginals conditional on the newer screens would require a revised
model. The table also assumes the root measurement is available.

### Bounding the error by the local spacing

Use blocks of \(D=65536\) indices and \(N=Z/D=4096\).
Consider a clean first prime at i, with \(k=2+3i\),
\((a-1)D\le i<aD\), and \(a\le1728\). Write \(K=3aD\), so
\(k+1/Q<K\). Let d be the distance in indices from i to the c-th
previous trial survivor, clipped to 192. Use 192 if there are fewer
than c predecessors. If \(x-k<0.02\) and \(k-x+0.02<3d\), the
first c survivors above the decoding threshold include k. The
first inequality always holds, since with \(\epsilon=2^{-30}\)
\[
 x-k\le Q^{-1}+K\epsilon/(s(1-\epsilon))<0.02 .
\]

To control the other direction, exclude all other primes before
index bD for a chosen \(a\le b\le N\). Let R be the combined
weight of primes at indices bD through \(Z-1\), divided by
\((k+1/Q)^{-s}\). Write V for the corresponding relative weight of
all prime powers beyond the wide list. For any prime power
\(p^e=1+(2+3t)Q\), e is odd because the number is 2 modulo 3.
The odd power map is invertible on the units modulo Q, so
\(p=1\bmod Q\). In the wide list this forces e = 1.
Every contributing number also avoids divisibility by each of the
14 primes from 5 to 53, even beyond the list.

Let \(\rho\) be the product of \(1-1/p\) over those 14 primes.
In any interval of L indices, inclusion-exclusion bounds the
possible count by \(\rho L+2^{14}\), since each product of the
small primes excludes one residue. Applying this prefix bound to
decreasing weights from \(t=Z\) gives
\[
 (1+\epsilon)V
 \le (1+\epsilon)(a/N)^s[\rho(1+Z/(s-1))+2^{14}]
 < 0.41\,\frac Z{s-1}(a/N)^s .
\]
This uses summation by parts and the integral bound for the
sum of \((Z/t)^s\).

Write \(T=(a/b)^s\). If \(R\le 5T/4\), convexity of
\(y^{-1/s}\) at one yields
\[
 k-x\le \frac K s(\epsilon+(1+\epsilon)(R+V)).
\]
For each pair \((a,d)\) take the smallest b satisfying
\[
 0.02+\frac K s\left(10^{-9}+0.41\,\frac Z{s-1}(a/N)^s
                       +1.251(a/b)^s\right)<3d .
\]
When no b works the position contributes zero to the probability
floor. The replay uses integer comparisons to choose b.

### Controlling the remaining weights by pairs

Let \(C_b\) count trial survivors at indices below bD. In block
\([rD,(r+1)D)\) each remaining relative prime weight is at most
\(T(b/r)^s\). Define
\[
 G_b=\sum_{r=b}^{N-1}(C_{r+1}-C_r)(b/r)^s,\qquad
 \lambda_b=\tfrac{16}{5}(hG_b)^2 .
\]
Each individual weight is at most T. If the sum R exceeds
\(5T/4\), the sum over ordered pairs of distinct competing primes
of the products of their weights exceeds
\(R(R-T)>5T^2/16\). Indeed the ordered sum is \(R^2\) less
the sum of squares, and each square is at most T times the weight.

Let E require a prime at i and no other prime before bD. Write
\(u=C_b-1\), \(v=uh\) and P for the product of the u marginal
failure probabilities. Bonferroni through eleven exclusions
gives \(\Pr(E)\ge p_i(P-L)\), where
\[
 L=v^{12}/12!+\sum_{j=2,4,\ldots,10}
           \frac{v^j\binom{j+1}{2}}{j!(Z-j-2)} .
\]
For distinct later survivors j and k, Bonferroni through ten
exclusions gives
\(\Pr(E,\ j,k\text{ both prime})\le p_i p_j p_k(P+U)\), where
\[
 U=v^{11}/11!+\sum_{m=1,3,\ldots,9}
           \frac{v^m\binom{m+3}{2}}{m!(Z-m-4)} .
\]
The positive terms of this upper sum use the joint upper assumption.
The negative terms charge the stated joint losses. The first term
bounds the independent truncation error. The largest joint order
is \(3+10=13\).

Applying the ordered pair inequality costs at most
\(p_i\lambda_b(P+U)\). Since \(\lambda_b<1\) in every used block,
the probability of the qualifying event for clean i is at least
\[
 l[(1-\lambda_b)(1-h)^u-L-\lambda_b U].
\]
The replay checks positivity for every used b with interval arithmetic.
Events for different i are disjoint because each specifies the first
prime. Sum over trial survivors, then subtract \(689l\) to cover
all power exceptions in the first 1,728 blocks. This argument permits
arbitrarily many primes in the wide list.

The run used one low-priority thread, 1.688 internal CPU seconds,
2.03 seconds elapsed and 234,192,896 peak resident bytes. Transfer
and direct verification took 0.119 and 0.063 internal CPU seconds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogreuse.py
~~~
