# A complete 13-number line without searching for a shift

**Every one of $10^{25000}$ boards** keeps all 41 marked
positions free of prime divisors through 115 million. Every
entry has exactly 100 million decimal digits. The 13-number
line and the magic square share three of those positions.
Primality at this size remains open.

[Keep just the 13](https://lucronn.github.io/prime-grid/magic/#only13)
· [Flip any of 41 positions](https://lucronn.github.io/prime-grid/magic/#wheel)
· [Compare the earlier twins](https://lucronn.github.io/prime-grid/magic/#collapse)
· [Prediction experiment](https://lucronn.github.io/prime-grid/magic/#prediction)

In a second construction step, the next 41 primes let us
assign a divisor independently to any subset of those 41
numbers. All **2,199,023,255,552** settings keep the first
and last 15,000 digits of each corresponding entry fixed.
The viewer shows a moving window just inside the fixed suffix.

## Protocol before reconstruction and outcome tests · December 24, 2026

The [viewer search](prime_thirteen_magic_lift.md#results-at-100000000)
found nine shifts out of a million clearing all 41 marked
positions through 100 million. Test a different affine family
that builds the clearance into its coefficients. Keep the first
and last eight digits of every seed, the original least factors
of the other 134 positions, length 100,000,000 digits, the
magic sums and a single large prime power in each predecessor.
The proposed cutoff is 115,000,000. The design check measured
165,893,209 bits for the primorial and over 28,383 decimal digits
of slack for rounding the multiplier.

Use $q=100000007$, $a=6250000$, $A=q^{4096}$,
$M=10^8\prod_{p\le4000}p$, $R=\prod_{4000<p\le115000000}p$,
$T=10^{99999992}$ and $r=A\bmod M$. Take the least integer v
at least $T/(q^a AR)$ such that $q^a ARv=1\bmod M$.
Set $F=q^a Rv$ and $N_n(k)=1+F(An-r+Mk)$ for
$1\le k\le10^{25000}$. Verify the same v with a segmented
prime stream and independent interval arithmetic. Require
the endpoints for every seed and test a forced common strike
with a changed slope as a negative control.

Test whether one board can predict its hidden center from
the first prime divisor above the cutoff on each of the other
40 marked positions, capped at $2^{96}$. Give a **finite**
bound over the actual k interval, even for rare transcripts.
Use elementary prime counts, CRT and inclusion-exclusion.
Compare the prediction with exact counts on tiny periods.
Price the change in trial supply and single-number odds,
distinguishing hard guarantees from the assumed prime density.
Use one low-priority thread, public inputs and no GPU.

## Reduced prime prediction protocol before labels

Test whether information from **which prime first hits**
each of the twelve other line entries predicts an actual
prime at the eighth entry. The reference is the original
step 30,030. Put $W=\mathrm{lcm}(30030,10^8)$, $f=b^e$,
$u=f^{-1}\bmod W$, $s=1+\lfloor10^{D-8}/(fW)\rfloor$,
$L=sW+u$. Use $1+f(Ln-u+Wk)$ at every line seed n. A
design check verified that L has no prime divisor through
97 in these three panels. Each number retains its original
eight digits at both ends. The panels have distinct lengths.

| b | e | Decimal digits D | First k |
| ---: | ---: | ---: | ---: |
| 10,000,019 | 4 | 55 | 1 |
| 999,983 | 5 | 58 | 262,145 |
| 10,000,019 | 7 | 77 | 524,289 |

Use 128 consecutive blocks of 1,024 shifts each per panel.
Select 256 centers per block. All centers pass through 13.
Process primes from 17 through 97. If m neighbors remain
alive, multiply a score initially one by $(p-m-1)/(p-m)$
on a miss, or remove the struck neighbor on a hit. Use
the largest exact scores rounded down to units of $10^{-9}$.
No fitted parameters. Compare with uniform order, with the
score randomly permuted inside each block, and with direct
center screening through 97. Also use the score to prioritize
the direct survivors. Break all ties with the same priority
permutation. Use NumPy PCG64 seed 20261224500 + D, drawing
the priority permutation then the shuffle per block.

Freeze the hashes of all five selections and all first-hit
masks across all three panels before labeling. Use the
single-power Pocklington criterion with independent replay.
Verify the neighbor data, exact score ordering, all selections,
center screens and outcomes separately. Treat unresolved
labels or a short direct quota as a failed experiment.

Require the first two panels each to show at least 5% more
primes than the blockwise uniform mean, more than the
shuffled control, upper shuffle tail below .025 and a 95%
whole-block bootstrap lower endpoint above one before
opening the last panel. Apply the same requirements there.
Use 19,999 conditional hypergeometric draws then 19,999
block resamples, PCG64 seed 20261224600 + D. The second
endpoint compares the score after direct screening to
uniform among those survivors, with a separate seed adding
100. Require the same evidence there and lower CPU cost
per proved prime than direct screening for a scheduling
advantage. Include generation, scoring, ordering, decisions
and independent replay of positives. Report false omissions,
retained fraction and costs with and without reuse of the
neighbor screens. Leave higher powers for future confirmation.

## Interactive follow-up after the screen

Test the first 41 primes above 115,000,000 as separate
controls, one per marked seed, assigning the first to row 8.
Use $k=1+10^{15000}j$. At each control p set j so that
either its assigned seed or the unused seed 1 gives residue
zero. Require all 41 controls to be units in the shift
coefficient, the first and last 15,000 digits to agree for
every corresponding entry, and only the specified strikes
through the last control. Recompute actual residues,
suffixes and a 24-digit internal window independently.
Check single switches, the full set, the middle column and
the original nine-entry square. If a prime divides v, skip
it and include the automatic clearance in the proof.

## Why every board works

Write $Q=115000000$. The [builder](prime_thirteen_magic_wheel.py)
uses a primorial and 110,000-bit directed MPFR arithmetic.
The second implementation sieves odd integers in blocks,
accumulates integer products modulo M and encloses the full
product by Arb intervals. Both checks pin down the same v
by verifying $v-M<T/(q^a AR)<v$ and the congruence. The
minimal unsigned big-endian representation of v has 99,960
bits and SHA-256

~~~
bc9af143f01b7359285b062a3bc59b123d2d38a058452af78c3002f7ed4de9d9
~~~

* Modulo M, $N_n(k)=n$ since $r=A\bmod M$ and $FA=1\bmod M$.
  This fixes the suffix and all tests through 4,000. The 175
  distinct seeds are below $4000^2$. Consequently all 134
  composite seeds keep their least divisor. The 35 prime
  seeds on the grid and six additional prime seeds in the
  square clear this range.
* Every other prime through Q divides R. All entries are
  one modulo each such prime. There are 6,572,650 primes
  through Q in total. The choice of q inside R adds one
  more copy of q to the known predecessor factor.
* Put $c=FA/T$. Then
  $N_n(k)/T-n=1/T+(c-1)n+c(Mk-r)/A$.
  This expression is positive and increasing in both n and k.
  At the largest seed and shift its base-ten logarithm is
  below −6061.41. Every entry starts with its seed followed
  by at least 6,060 zeros. Distinct seeds occupy disjoint
  digit intervals, and the shift strictly increases each
  value. The affine map preserves all eight magic sums.
* $q^a$ has base-ten logarithm 50,000,000.190003829…,
  so $q^a>\sqrt{N_n(k)}$. For each prospective winner N
  test $x=b^{(N-1)/q}\bmod N$. If $x^q=1\bmod N$ and
  $\gcd(x-1,N)=1$, the order of b at every prime divisor
  contains the full q-power of $N-1$. Such a divisor must
  exceed $\sqrt N$. This gives a deterministic proof path.
* If a prime above Q divides two entries, it divides
  $FA(n_1-n_2)$. It exceeds the seed span, and every prime
  of A already divides F. Yet N is one modulo any divisor
  of F. A large divisor therefore strikes at most one site
  on each of these boards. The [earlier twin](prime_thirteen_magic_lift.md#results-at-100000000)
  deliberately introduced a prime in the slope alone.

## Every combination of 41 switches

The next 41 primes run from 115,000,009 to 115,000,603.
All were usable. Denote their product by P. For a switch
assigned to prime p choose target h equal to its seed to
give it a divisor, or 1 to clear it. Solve

$$
j\equiv -[1+F(Ah-r+M)](FM10^{15000})^{-1}\pmod p.
$$

The Chinese remainder theorem gives one $0\le j<P$.
At p, every position has remainder $FA(n-h)$. The multiplier
is a unit and all seeds are distinct between 1 and p. This
proves the exact pattern and least divisors for every mask.
This family uses a small, deliberately chosen part of the
full shift interval.

P has 1,098 bits and $10^{30000}MP<A/100$. Substitution
in the prefix bound gives an excess below $10^{-15000}$
using $c-1<M/(v-M)<10^{-28000}$. Every change is a
multiple of $10^{15000}FM$ and M contains $10^9$.
The last 15,009 digits therefore agree. For the window
beginning at the 15,010th digit from the right, the offset
is $jFM/10^9\bmod 10^{24}$. The code checked all 41 sites
on 45 masks using direct residues, the actual suffix and
this interior window. Its browser coefficients come from
the same calculation.

## Prediction measured with proved outcomes

Each of the twelve neighboring positions has a distinct
forbidden k at each test prime $17\le p\le97$. Indeed
neither the slope nor step vanishes there, and no nonzero
row distance up to twelve vanishes. Under a uniform k
modulo the product of the test primes, learning the first
hits in order leaves two possibilities at p. A neighbor
hit rules out a center hit. A miss with m live neighbors
leaves $p-m$ possible residues, one of them bad for the
center. That gives exactly the score used in the experiment.
The short panels test its transfer to **primality**.

All three selection hashes were frozen in the [primary
script](prime_thirteen_magic_first.py) before any labels.
The [independent replay](prime_thirteen_magic_wheel_check.py)
used scalar gcds, integer products, stable sorts and a
different base for proof. All 27 hashes of masks, scores,
direct survivor lists, selected shifts and prime lists
matched. Each panel contributes 32,768 choices per policy.

| Digits | Proved in pool | Uniform mean | Random draw | Shuffled | Neighbors | Direct | Both |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 55 | 5,398 | 1,349.50 | 1,359 | 1,301 | 1,497 | 2,188 | 2,076 |
| 58 | 5,153 | 1,288.25 | 1,279 | 1,300 | 1,509 | 2,093 | 2,057 |
| 77 | 4,008 | 1,002.00 | 1,048 | 1,004 | 1,207 | 1,600 | 1,641 |
| All | 14,559 | 3,639.75 | 3,686 | 3,605 | 4,213 | 5,881 | 5,774 |

| Digits | Neighbor lift | Block 95% interval | Direct survivor mean | Both / mean | Block 95% interval | Upper tail after direct |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 55 | 1.10930 | 1.061–1.158 | 2,151.47 | .96492 | .933–.997 | .98580 |
| 58 | 1.17136 | 1.123–1.221 | 2,053.46 | 1.00172 | .968–1.035 | .46375 |
| 77 | 1.20459 | 1.146–1.263 | 1,597.05 | 1.02752 | .985–1.070 | .07795 |

Before direct screening the upper tail was .00005 on each
panel. The first two passed the prediction gate and the
77-digit panel replicated it. The pooled improvement over
the random mean was **15.75%**. After direct screening the
ranking achieved .99518 times its matched mean and missed
the incremental test on every panel. The shuffle assumes
exchangeability inside each block. Contiguous blocks share
arithmetic periods, so the intervals are diagnostics for
these panels. The experiment supplies no measured improvement
to the target search.

| Method | Proved primes missed | Recall | CPU ms / hit | With neighbor screens reused |
| --- | ---: | ---: | ---: | ---: |
| Random draw | 10,873 | 25.32% | .23282 | .23282 |
| Shuffled | 10,954 | 24.76% | .26413 | .26294 |
| Neighbors | 10,346 | 28.94% | .23718 | .23616 |
| Direct | 8,678 | 40.39% | .17340 | .17340 |
| Both | 8,785 | 39.66% | .19351 | .19277 |

The missed counts are proved primes outside the selected
quarter. No candidate was permanently excluded by a score.
The full label pass cost 2.261 CPU seconds plus 1.079 for
positive replay, including unselected labels.

## What transfers to the actual 100-million-digit family

Fix any marked target, draw k uniformly in $[1,10^{25000}]$
and observe the first hit through $Y=2^{96}$ at each other
marked site, or a pass. For **any** positive-probability
event determined by those records the relative improvement
in the target's chance of clearing this deeper sieve is below
**0.348 parts per million**. This includes every postprocessing
of one such board. The claim concerns finite sieve survival.
It does not bound true prime yield, selectors using the
actual k or policies that coordinate many shifts.

First consider a full period. Drop primes dividing F as
their replies are constant. At each specified hit the
center is safe, gaining a factor $p/(p-1)$. At every miss
with m live neighbors the conditional factor is at most
one by the same argument as on the reduced panels. There
are at most 40 hits, for a total factor at most
$(1+1/Q)^{40}$.

To transfer each record, its specified hits first place k
in a single progression of modulus at most $Y^{40}$.
This leaves at least $H=\lfloor10^{25000}/Y^{40}\rfloor$
terms. All other conditions are exclusions of at most 41
distinct residues per prime, including the target when
required. Write $\theta(x)=\sum_{p\le x}\log p$. The central
binomial coefficient gives $\theta(x)\le 2x\log2$ by
induction, using the two equal central terms for $2n+1$.
Partial summation gives

$$
\sum_{Q<p\le Y}1/p \le 2\log2
\left(\log\frac{\log Y}{\log Q}+\frac1{\log Q}\right)
<1.844716.
$$

The total excluded mass is below 76. For either exclusion
event compare the 719th and 720th Bonferroni bounds with
their complete-period counterparts. At order i each CRT
class count has error below one, and the full-period
720th term is at most $76^{720}/720!$. The absolute
discrepancy is at most

$$
2(41Y)^{720}/H+76^{720}/720!<10^{-389}.
$$

Both full-period probabilities exceed
$\exp(-76Q/(Q-41))>10^{-34}$, and the target alone exceeds
.158. Taking the conditional ratio and dividing by the
unconditional target probability therefore changes the
bound by less than $10^{-350}$. Mixtures preserve the same
bound. All 209 records on a small complete period of 17,017
shifts reproduced the conditional formula. Adding a prime
to the slope alone produced a simultaneous strike.

## How far can every pattern persist?

Keep any setting of the 41 switches fixed. There are more
than **$10^{663}$ different boards per setting** with matching
first and last 15,000 digits on which none of the 41 marked
numbers picks up an additional prime divisor from 115,000,604
through $2^{32}=4,294,967,296$. This counts solutions. The
specific version shown in the browser is verified through
115,000,603.

For its unique $0\le j_0<P$, shift along

$$
k=1+10^{15000}(j_0+Pt).
$$

Every complete block of $10^{15000}P$ consecutive k contains
one solution. For $k\le10^{16000}$ the preceding digit bound
still fixes the first 15,000 digits because $10^{31000}M<A/100$.
The suffix is invariant for every t. For each later prime
up through Y, the stride in k is a unit. Either the prime
divides F and all entries are safe, or exactly 41 residues
of t are forbidden. Apply the same Bonferroni calculation
to the joint event of avoiding all these hits.

Let H be $\lfloor(10^d-1)/S\rfloor$ for stride S. With
$L=82\log(2)(\log(\log Y/\log Q)+1/\log Q)$ and even h,
the count on the first H terms is bounded below by

$$
H \left[\exp(-LQ/(Q-41))-\frac{L^h}{h!}\right]-2(41Y)^h.
$$

| Condition | Y | d | S | h | Count exceeds |
| --- | ---: | ---: | ---: | ---: | ---: |
| All 41 clear from Q onward | $2^{96}$ | 25,000 | 1 | 720 | $10^{24967}$ |
| Any fixed setting, no later hits | $2^{96}$ | 25,000 | $10^{15000}P$ | 308 | $10^{9636}$ |
| Same, with 15,000 digits fixed at each end | $2^{32}$ | 16,000 | $10^{15000}P$ | 56 | $10^{663}$ |

The 256-bit interval check gave base-ten logarithms above
24,967.15285, 9,636.66419 and 663.78285. An independent
90-digit Decimal calculation rounded L upward to 75.63333
and 13.19033 and recovered the same integer exponents.
An initial order 60 in the last case had too much CRT
rounding error. At 56 the combined error in the fraction
is below $7.63\cdot10^{-13}$. The base replay with the three
counts took 5.12 M4 CPU / 5.17 elapsed seconds. Existence
of these large families leaves the task of locating and
proving a particular prime open.

## Search cost

The construction replaces searching for an intact pattern
with a formula. It supplies $41\cdot10^{25000}$ distinct
screened candidates. For each marked position, over 15.8%
of the shifts leave that position clear through $2^{96}$.
Finding those shifts still requires work.

The computed product of $1-1/p$ through 115 million is
.03025019000594338938. The simple sieve-density heuristic
uses the reciprocal of this product times $1/\log N$ for
the chance per candidate. Even crediting every possible
additional prime of v above the cutoff changes this by a
factor below 1.000033. At these two rates, independent
trials would require 4,827,866–4,828,022 attempts for half
odds. A single year would allow only about 6.54 seconds
per attempt even with free preparation and proof replay.
The interval illustrates two price assumptions. It is
not a confidence interval for prime density. No large
primality operation or discovery claim followed.

The separate fourth-power search model projects
**91,887.629500 T4-years** at .5000893166957486 conditional
probability with 1,545,020 primary tests and 3,077,925
retry grants. This December 24 estimate includes screening,
checks, proof and independent replay and assumes the
modeled supply, yield, dependence, field GRH and sustained
throughput. The earlier December 23 estimate was
93,490.705158 T4-years. The grid examples contribute
zero measured campaign savings. [Research activity](../README.md)
· [December 23 comparison](../../PROGRESS.md#december-23-estimate)
· [EFF rules](https://www.eff.org/awards/coop/rules)

## Reproduction

From this directory with Python 3.12, NumPy 2.5.5, gmpy2
2.3.2 and python-flint 0.9.0, run with one thread.

~~~sh
nice -n 19 python -B prime_thirteen_magic_wheel.py --viewer
nice -n 19 python -B prime_thirteen_magic_first.py
nice -n 19 python -B prime_thirteen_magic_first.py --labels
nice -n 19 python -B prime_thirteen_magic_wheel_check.py 55 58 77
~~~

The first base construction and independent reconstruction
took 5.32 M4 CPU / 5.39 elapsed seconds. The full viewer
replay including those calculations took 20.42 CPU / 20.61
elapsed seconds, peak 310,345,728 bytes. The ranking freeze
took .41 CPU seconds. The primary run took 4.80 CPU /
4.84 elapsed seconds and independent verification took
13.05 CPU / 13.10 elapsed, peak 88,326,144 bytes. No cloud
or GPU was used for these experiments.
