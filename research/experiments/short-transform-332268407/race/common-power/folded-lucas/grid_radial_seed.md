# 573 double matches in Prime Grid

[Open Prime Grid](<../../../../../../Explore Prime Grid.html>) ·
[Full-resolution chart](<../../../../../figures/573 double matches.png>) ·
[Grid and holdout replay](grid_radial_seed.py) · [Plot](grid_radial_seed_view.py)

Use the dropdown beside **Trace ×5 ray**. Under **Shared span**, choose
**573 double matches**. The first 22 have the form \(1+2\cdot859\cdot919j\).
The first is 269,981,983 at \(j=171\). The readout identifies both factors
and the multiplier. The arrows navigate the sequence in either half.

## What the pattern predicts

Among the [351 primes](grid_radial_crowd.md) with \(r-1\mid367567200\),
nine are between 813 and 1,023. Their values are 859, 881, 911, 919, 937,
953, 991, 1009 and 1021. For each pair \(r<s\), take every
\(n=1+2rsj\) between \(2^{28}\) and 536,838,145. This gives 5,475 positions.
Since \(813^3>536838145\), three of these factors cannot divide one
\(n-1\). The viewer's own sieve and a separate FLINT classification
agree on 573 prime positions. The two mirrored coordinates count once.

The pair (859,919) led with 22 hits. It also ranked first by count in
the next equal-length interval, with 23 hits among 170 positions.
We then tested 256 additional intervals, from 805,240,836 through
69,516,329,475. It ranked 7th of 36 by raw rate and 12th after screening
by primes through 2,000. It produced 3,686 primes among 6,486 survivors,
compared with 113,619 among 200,768 for the other 35 pairs combined.
A progression sieve and FLINT agreed at all 1,401,144 fresh positions.

The strongest column was \(j=231\), with **11 primes in 36 rows**.
On the same 256 fresh intervals we tested multiples of that column index.

| Selection | Positions | Primes | Rate |
|---|---:|---:|---:|
| All | 1,401,144 | 117,305 | 8.37% |
| \(231\mid j\) | 6,068 | 966 | 15.92% |
| \(\gcd(n,231)=1\) | 727,865 | 117,305 | 16.12% |

Since \(231=3\cdot7\cdot11\), every number in the second row leaves
remainder 1 modulo each of those primes. Direct screening retains all
other allowed remainders too. We use that rule in the search and keep
all 573 seeds. The observed rates concern these small numbers.

## Turning visible steps into larger certified factors

[Sampler](grid_radial_seed.py) · [Full generation and verification](grid_radial_step.py) ·
[Probability checks](grid_radial_seed_bounds.py) · [Final order proof](grid_radial_order_tree.md)

Start each chain with an independent uniform draw from the 573 pixels,
allowing repeats. For a known c-bit prime r choose a uniform starting
index h in the entire integer interval
\(2^{b-1}\le 1+2rh<2^b\). Visit at most A consecutive indices from
that point, stopping at the right endpoint. Mark composites by small
prime congruences. The three triples \((c,b,A)\) are
\((29,60,256),(60,176,1024),(176,512,2048)\).

For a candidate \(n=1+2rh\), put \(x=2^{2h}\bmod n\). Require
\(x^r=1\bmod n\) and \(\gcd(x-1,n)=1\). Then each prime divisor is 1
modulo r. Since \(r^3>n\), a composite can only have two such factors.
The [discriminant check](grid_circle_certified.md#an-order-test-from-the-spacing)
rejects exactly that case. Take the first passing candidate. Exhaustion
falls back to uniform odd draws at that size until a prime is proven.
A failed base can skip a prime. Each accepted extension has a proof.
For the seed pixels themselves both r and s work separately as the
order in 572 cases, and one works in the remaining case.

At 1,024 generated 512-bit factors the structured sampler took 1.188 CPU
seconds and a separate Python-integer verification took 0.833 seconds.
Sampling 16 independent uniform 512-bit primes with FLINT's probable
prime filter and exact proof took 1.361 seconds. FLINT also proved
the first 16 structured outputs independently. The **73.4×** per-factor
generation ratio compares two distributions and two proof procedures.
The baseline is a short timing sample. The structured distribution is
sufficient for the search by the bounds below.

With the algorithm held fixed, 2,048 chains from the matched seeds took
2.228 CPU seconds. For 573 other uniformly drawn, distinct 29-bit prime
pixels in the same interval, 2,048 chains took 2.190 CPU seconds.
The matched and control pools respectively needed 52,884 and 52,103
top-level order attempts. The timing gain comes from constructing numbers
with a known factor of their predecessor and using the short certificate.
The special grid seeds gave no measurable advantage over ordinary seeds
in this comparison.

## Full-size run

The full draw took 236.945 CPU seconds to generate 216,697 distinct
512-bit primes on one low-priority thread. All 573 seeds appeared.
One chain reached its 2,048-position cap and used the independent exact
fallback at the final level. The other 216,696 completed all three
links. Verification and formation of the 110,852,886-bit product q
took another 14.345 CPU seconds. The verifier recomputed the Fermat
power directly, the gcd from a second power, and the discriminant at
each linked step. The [saved certificates](grid_radial_seed.cert)
contain one 99-byte record per factor. The first byte has bit i set
for a linked level i, numbered 1 through 3. The four unsigned big-endian
integers take 4, 8, 22 and 64 bytes.

The [row sampler](grid_radial_screen.py) saved the 62 even residues
described below in [11,754-byte big-endian records](grid_radial_screen.residues).
For each odd prime p and nonzero row coefficient \(u_i\bmod p\), the
[screen](grid_radial_screen.cpp) marks row i at \(a=-u_i^{-1}\bmod p\).
One 64-bit word checks 62 rows for each a. The table took 0.32 seconds
and the screen 3.94 seconds wall time, excluding compilation, scale
generation and verification.

The [random walk](grid_radial_walk.md) then fixed the remaining parts
of all 62 multipliers and extended this screen through 262,144.

| Prime cutoff | Positions left | Positions excluded | Left with \(231\mid a\) |
|---:|---:|---:|---:|
| Before screening | 57,074,844 | 0 | 6,278,802 |
| 67 | 28,756,979 | 28,317,865 | 3,990,923 |
| 4,096 | 14,932,291 | 42,142,553 | 2,074,154 |
| 65,536 | 11,220,215 | 45,854,629 | 1,557,230 |

Each excluded position has a small factor for every compatible completion.
Each survivor still needs the rest of k and a primality decision.
The screen used residues throughout. Two separate full-size arithmetic
controls used a deterministic compatible k in the first row. At \(a=1\)
the 332,192,812-bit label had gcd 1,765 with the screen product. At
\(a=2\) the 332,192,813-bit label had gcd 1.

An independent full replay generated the scales from prime powers and
used native division to look up rows by \(-a^{-1}\bmod p\) instead.
All three mask hashes agreed. Direct gcds also checked 744 positions.
The mask words are little-endian, ordered by increasing a with bit
zero for the first row. SHA-256 digests for the saved draw and final mask
are below.

~~~text
certificates  50b1721c80587fd0d5791c10ad9e58214ce26dd81f32aa97970e50f1491baaca
row residues  c425b43e33282274d84e0928453deed1db40864b9619d0fc46dbea219e01a1c0
final mask    1c273cb8ec1f4417ae2d98b7094529a4c26adc9e357fc45682dac14366fef1f4
~~~

## Distribution of the product

Draw \(F=216697\) independent chains. Abort on duplicate final factors.
Let q be the product of the 512-bit outputs on success. Write
\(N=332192810,\ X=2^N,\ H=2^{N+44},\ u=512F=110948864\).
Then \(2^{511F}\le q<2^u<H^{0.35}\) and \(q^3>H\).
This replaces the single giant prime step in the
[common-multiplier calculation](grid_radial_common_density.md).
The order proof uses all the certified factors of q.

Let \(m_b\) upper-bound the probability of any particular b-bit output.
We have
\[
 m_{29}=1/573,\qquad
 m_b\le \frac{2 A m_c}{2^{b-c-2}-1}+\frac{2b}{2^b}.
\]
At most two possible c-bit child primes divide a given output minus
one since \(3(c-1)\ge b\). For each child at most A starting indices
can visit the prescribed position. The denominator lower-bounds the
number of indices. The last term bounds the fallback using the
[modulus-120 prime count](grid_circle_vaughan.md) on each dyadic band.

The resulting \(m_{512}<2^{-454.16}\) gives a duplicate risk below
\(2^{-419}\). For a possible squarefree divisor d consisting of j
512-bit primes, sum over their injective placements into the F
independent chains. Then
\[
 \Pr(\text{success and }d\mid q)
 \le(Fm_{512})^j < 2^{-436.43j} \le d^{-0.85}.
\]
Other \(d>1\) have probability zero. This estimate includes the abort
by counting successful draws with their original probabilities.

### Discrepancy on the 920,562 scales

Use \(W=\operatorname{lcm}(1,\ldots,70)\), all \(a\mid W\) with
\(a\le2^{35}\), and \(m=2a\). Take the discrepancy \(E_m(q)\) of
the [density proof](grid_radial_common_density.md#prime-probability-for-one-scale)
and give it value zero on abort. In the
[maximal Vaughan estimate](grid_circle_vaughan.md#a-maximal-estimate-on-one-scale)
use H as the size and \(U=H^{0.11}\). The short terms use \(U^2\).
The long boxes have both sides above \(U/2\), so the mixed term
\(D H/\sqrt U\) becomes \(D H^{0.945}\). The prime-power correction
and the other terms still have their original upper bounds.
For each dyadic conductor scale \(2^{511}\le D\le H^{0.35}\),
the divisor inclusion bound multiplies by \(D^{-0.85}\). After
division by H the four terms are
\[
 D^{2.15} H^{-0.78},\quad D^{-0.85},\quad
 D^{0.15} H^{-0.055},\quad D^{1.15} H^{-1/2}.
\]
The respective upper bounds are \(H^{-0.0275},2^{-434.35},
H^{-0.0025},H^{-0.0975}\). There are fewer than \(2^{27}\) dyadic
scales, at most \(2^{36}\) character twists, a period enlargement
below \(2^{30}\), and a factor \(4096(2+\log(4H))^6<2^{180}\).
The correction for primes dividing q is at most
\(2^{36}H^{-0.65}\log H\). Thus \(\mathbb E E_m<2^{-159}\).
Markov's inequality and the union bound give \(E_{2a}\le2^{-100}\)
for all a except with probability below \(2^{-39}\).

### Drawing the batches

Set \(K=\lceil X/(2q)\rceil,\ R=255K\). For a good q, draw k uniformly
on \([K,256K)\) subject to \(\gcd(k,q)=1\). The frequency of excluded
values is below \(2^{-492}\) by summing \(1/p+1/R\) over \(p\mid q\).
Also \(q/\varphi(q)<1+2^{-492}\). Use labels \(1+2qka\).
The original marginal proof applies with the endpoint error
\(2H2^{-100}/(255X)<2^{-60}\). For the
[Selberg upper bound](grid_radial_common_density.md#correlation-between-two-scales)
each prime dividing q has zero forbidden residues, including those
below \(z=R^{0.499}\). Excluding those primes in both harmonic variables
costs at most \((q/\varphi(q))^2\). Use \(\log R>(N-u-1)\log2\).
The replay includes conditioning costs and obtains, for the prime count Y,
\[
 0.0140892591<\mathbb E Y<0.046784,\qquad
 \mathbb E[Y(Y-1)]<0.005771972,\qquad
 \Pr(Y>0)>0.01120327 .
\]
The upper mean uses Brun–Titchmarsh. The last bound uses
\(1_{Y>0}\ge Y-Y(Y-1)/2\). The 62 draws are independent conditional on q.

For the actual screen, put \(P=\prod_{p\le65536}p\) and shorten R
to the largest multiple of \(qP\) at most R. Before conditioning, all
pairs of residues modulo q and P now have equally many lifts. After
conditioning, \(u_i=2qk_i\bmod P\) is uniform on the even residues
because \(\gcd(q,P)=1\). We can draw those 62 residues first. To finish
a draw later, choose a uniform unit modulo q, one of the two compatible
residues modulo P for k, and a uniform lift in the shortened interval.
The joint total variation cost of truncation is at most
\(62qP/(R(1-2^{-492}))<2^{-100000000}\).
The prime-existence lower bound after all sampling losses is **50.2680778%**.
It averages over the entire random experiment, including the step and
the as-yet undrawn parts of k.

### Selecting and proving a hit

For [27 accurate fractional readings](grid_radial_multinomial.md), use
the unchanged mask and hash construction. The total second factorial
moment is below 8.636, giving a collision loss below \(8.636/128^2\).
Each \(p-1<H\) has at most 650,083 distinct 512-bit prime divisors.
Thus at most \(2^{650083}\) steps are possible at a fixed prime label p.
For each scale the joint mass of a specific q and the necessary k
is at most \(q^{-0.85}q/X\). The low-transition exception now has
base-two logarithm bounded by
\[
 1+2(N+44)H_2(0.1)+26+650083-N+0.15u<-3306400.
\]
Apply these estimates to the original untrimmed interval and charge
the joint truncation error once. For the selected label take an
independent uniform witness and apply the
[four-way order proof](grid_radial_order_tree.md). Witness failure
at a prime costs at most \(F/2^{511}\). With the required accurate
readings and completed verification the success lower bound is
**50.2138425%**. Computing those readings efficiently remains open.
The [oscillation estimate](grid_radial_multinomial_oscillation.md)
constrains rational arithmetic and comparison methods for doing so.

## Replaying the saved draw

From this folder, use the following commands. The first reads the
saved certificate file when it exists. The second rebuilds the masks
and the two controls. The third checks the bounds with Arb.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_step.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_screen.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_seed_bounds.py
~~~
