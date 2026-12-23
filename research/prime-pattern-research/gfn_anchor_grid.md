# A shared-prime grid with one large residual prime

## Design and pre-price checks · December 21, 2026

The [aligned carry](gfn_aligned_carry.md) saved 2.677823%
in virtual instructions after giving the original grid its
common optimizations. At the earlier T4 prices just 1.147%
extra screening cost would absorb the nominal saving. Try to
reduce the 5,120 key count to 4,800 and use at most 240
distinct starting primes while retaining the 50% model.

Keep \(N=B^n+1,\ n=2^{21},\ B=4096XY\). Number the eleven
transform primes in decreasing order from zero. Each axis
has two field primes and one composite residual coprime to
three. Permit factors of two in both residuals. Let
\(C_j\) be \(256\cdot3256033567\) and \(256\cdot3536515888\)
in endpoint order. Set
\[
 X=q_iq_j x\in[r C_0^2/64,r C_1^2/64],\quad 6\le i<j\le10,
 \qquad
 Y=q_kq_l y\in[C_0^2/(64r),C_1^2/(64r)],\quad 0\le k<l<6 .
\]
Take x with all prime factors at most H. Take y with exactly
one prime p above H occurring once. For a given p and ordered
field pair choose the least eligible y. Take the first 2,400
left entries by X and first 2,400 right entries by (p,k,l),
then sort the latter by Y. This fixes the order of the grid.

The pilot tested \(r=j/20,\ j=14,\ldots,24\). For each j
use the first feasible H in 53, 67, 79, 97, 109, 127, 139,
157, 173, 191, 211, 239, 271, 311, 353, 401, 443. Break
ties in number of distinct starting primes by smaller j.
The counts were 208, 212, 213, 211, 209, **207**, 207,
214, 215, 213, 213. The chosen pair was \(j=19,\ H=109\).
Only this one had any divisor positions examined. These
are engineering counts on the grid, with no prime labels.

The pilot counted every prime divisor position below
\(2^{32}\). The next test fixed Random(20261221561) for 2,048
ordered survivor ranks through the next four bits, sampled
without replacement. Use first further divisors in ascending
order and zero for survivors. Check the axis, bitmap and
trace hashes against independent construction. Use the same
one-sided 95% lower survival rule as the previous grid.
For price transfer retain the conditional mean of at least
.90 times \(32/b\) on the 32-bit population, at
\(b=81+\log_2(5/4)\). Require sufficient supply and both
adjacent score checks at nominal density and .99. Use
only the odd residual exponents in the covariance bound.
Grant only shifts and width discounts that hold for every
possible list drawn from the shallow survivors. Charge
both terminal trees including duplicated side factors.
Retain the old phase, boundary, recovery and screening fees
for a sensitivity and report the break-even screen price.
Do not credit any GPU speedup from these counts.

## Uniqueness, seeds and physical screen

The disjoint field index ranges and small residuals recover both
field pairs from B. After dividing out these four primes and
4096, the unique prime above 109 is p. The pair and p recover
the entire right value, including the small cofactor. Division
now determines the left value. This permits both residuals to
share small primes with arbitrary multiplicity. Each of the four
field primes occurs just once, excluding perfect powers. The
**5,760,000 distinct bases** lie inside the original carry strip.
The first and last grid products have 332,193,048 and 333,170,697
bits after powering, or **100,000,072 and 100,294,374 decimal
digits**. These widths use outward-rounded logarithms.

| Axis | Residual range | Distinct residuals | Prime factors excluding field primes |
| --- | ---: | ---: | ---: |
| X | 7,885–10,915 | 497 | 28 |
| Y | 7,658–9,607 | 292 | 186 |

There are 18 common primes including two. Thus 207 starting
primes cover both axes including all eleven fields. The key count
falls by 6.25% from 5,120 to 4,800. Actual products, inverse
preparation, hash probes, confirmations, and device throughput
depend on the chosen implementation.

The [replay](gfn_anchor_grid.py) sieves the progression
\(q=1+2^{22}k\) since a prime divisor forces order \(2^{22}\)
for B. For each prime form bitsets by the power of \(4096Y\).
A left power \(X^n\) removes every column in the bitset with
key \(-X^{-n}\). Zero keys cannot match. This uses one inversion
per nonzero row power. Through 32 bits there were 96 prime
positions, 3,361 zero axis keys and 1,203,117 strike events
counting repeats. **4,669,775 survived**. A separate pilot
iterated the progression with Proth certificates based on
the first Jacobi minus-one witness and constructed axes by
a separate factor table.

At 1,224 further prime positions, 2,338,591 candidate-first
scalar powers found 199 first divisors at 178 different primes.
The most frequent appeared three times. Python integer powers
independently checked every such hit. The remaining **1,849 of
2,048** give .90283203125 survival and one-sided 95% lower
value .8757879940 under uniform sampling without replacement.
The projection \(4669775\cdot.8757879940\cdot36/b\) is
1,810,464 rows at the proposed deep horizon. The sampling
bound applies to the shallow step alone. Nothing here gives
a prime label to a survivor.

SHA-256 in order of concatenated X then Y as unsigned 16-byte
little-endian integers, row-major uint8 live flags, and sorted
sample ranks as little-endian uint32 **raw** cell index and
uint64 first further divisor or zero.

~~~text
4f6c8ad596234e9a0c06469e1fd40349126e3568e08bb62468d2e29eebd1573f
64a96b522c338633b9d97e7be7286c8e38225888e597bf38bc1b49c00340cb12
5812056538b28086f16b3e3b6baee4447e6d2d9b17ef7975a3bb9cc994a8eb1d
~~~

### Variance after fixing all powers of two

As in the [signed lift model](gfn_sign_prefix.md), condition
on the shallow data and the signs at all later progression
primes. Allow all higher lifts of two to be fixed, even
dependently across primes. Assume fresh independent uniform
higher logarithm coordinates modulo k for every **odd** base
prime, conditional on these data, independently across q.
Also assume the stated mean floor conditionally. These
physical modeling assumptions require separate validation.

Consider the two equations for a simultaneous strike of distinct
grid cells. Different field sets yield a unit minor by the
differing field coordinates. For fixed fields and different
p, the two anchor columns also give a unit minor. Thus the
two strikes are independent at each q in these cases. With
both fields and p fixed, y is identical. Subtract the rows
and use p with coefficient one in the first equation. If g
is the gcd of the **odd** prime exponent differences of the
left residuals, the joint strike probability is at most
\(\gcd(k,g)/k^2\). This follows by counting the image of
the difference form modulo k. If either sign is incompatible,
the covariance is zero. If both are compatible, both marginal
strike probabilities are \(1/k\).

Distinct x for the same field pair lie in a ratio interval
of width less than two, so their quotient cannot be a pure
power of two. A nonzero odd exponent difference has magnitude
at most five since \(10915<5^6\) and three is absent. For each
\(h=2,3,4,5\), keep the same field pair and group x by their
odd exponent vectors modulo h. The numbers of colliding
unordered pairs are 642, 76, 4 and 0. Since
\(g-1=\sum_{h\mid g,h>1}\varphi(h)\), the sum of \(g-1\)
is \(642+2\cdot76+2\cdot4=802\). For comparison, retaining
two as an independent coordinate gives 211, 0, 0, 0.
Directly checking all 287,181 within-pair differences in
that latter case gave 286,970 with gcd one and 211 with
gcd two.

The covariance of survival equals that of strikes at each
position. Telescope the joint and product survival probabilities
across q, using at most one for the other factors in each
summand. Since \(k\ge1024\), summing \(k^{-2}\) even over
every integer k costs at most \(1/1023\). Thus the variance
of the deep count Z is bounded by
\[
 \operatorname{Var} Z\le4669775/4+2(2400)(802)/1023
 <1171206.800 .
\]
This uses all raw pairs even when already screened out.
At \(b=81+\log_2(5/4)\), the assumed lower mean
\(\mu_0=.90\cdot32\cdot4669775/b\) is 1,653,791.580582.
For quota \(j<\mu_0\) use the positive-part bound
\(E(j-Z)_+\le\operatorname{Var}(Z)/(4(\mu_0-j))\).

## Repeated side factors and proof budget

Write \(M=B^n,\ F=2^{(12+v_2(x)+v_2(y))n}\). For each
axis A separately take the product \(W_A\) of the smallest
powers \(w_r\ge2^{37}\) over the **distinct odd** primes
r in that axis. Keep both copies of \(w_r\) when r occurs on
both axes. Each \(W_A\mid A^{16}\) since \(5^{16}\ge2^{37}\).
Thus \(W=W_XW_Y\) divides M even with repeats. Compute
\(P=3^{M/(2W)}\bmod N\), require \(P^W=-1\) and
\(P^{W/w_r}\ne-1\) at every leaf. For repeated r, both tests
are identical and both are paid for. The full sign is necessary
at a prime since \(N\equiv5\bmod12\). A sign pass with any
failed side remains inconclusive.

The [full-order proof](gfn_aligned_carry.md#proof-and-independent-replay)
applies because a side fails after the sign exactly when
\(w_r\mid M/\operatorname{ord}_N(3)\), independent of the
multiplicity of \(w_r\) in W. The index therefore divides
the product of \(w_r/r\) over **distinct** r, bounded above
by the product including repeats. Separate axis maxima give
\(W<2^{515}\) and the index below \(2^{369}<\min(F^2,\sqrt N)\),
sufficient for primality. The worst uniform-nonsquare bound
on a side failure, with repeats, is below \(3.476\cdot10^{-11}\).
Transfer to the literal three after earlier misses still requires
the separate \(10^{-10}\) conditional allowance.

The [terminal tree](gfn_aligned_price.py) recurses within
each axis, finishing the full sign on X. Its root exponent
starts the opposite axis. The maximal separate counts are
1,036 squares, 489 products and 12 calls on X, and 790,
360 and nine on Y. Their maximum weighted costs are
12.520857142 and 9.390615479 seconds. Including setup,
round up to **31.911473 seconds per copy**. The previous
twelve-field deterministic replay bound and 41-column
table fit this strip. Implementation and measurement of
this replay on the new inputs remain open.

### Pricing the powers of two and coefficient width

The n-th power is exact even when \(d=xy\) is even. The
carry must use all of d including its powers of two. Only
the certificate and bit stream remove the two-part.
Each axis A contributes
\[
 u_A=\lceil n\log_2 A-\log_2 W_A\rceil,\qquad t_A=n v_2(A).
\]
The exponent of P has at most \(12n-1+u_X+u_Y\) steps
after its leading bit, and exactly \(12n-1+t_X+t_Y\)
trailing plain steps. Rounded interval logarithms give
332,192,605 to 333,170,299 total steps and at most
308,003,001 mixed steps. At least the first 316 spans are
full and the two possible final spans are plain. Keep the
old, larger interval-check charge. At 25,671,013 replay
windows including preparation, the independent replay costs
2,891,484.574222 seconds under the previous ordinary
arithmetic rates, including all three terminal copies and
the 10% margin.

For a mixed price m and plain price t, the maximum charge
per axis occurrence is \(m(u_A-t_A)+t\,t_A\), plus
\(t(12n-1)\) per job for the common suffix. Bound the
number of uses of each X or Y by the corresponding row or
column sum of the exact 32-bit bitmap. Sort the axes
**separately** by decreasing charge at those prices and
pay for the first j occurrences on each side, respecting
multiplicities. Every possible deep list of length at most
j is covered because each side's multiset is a submultiset
of the shallow one, all charges are positive, and dropping
the constraint that the selected rows and columns match is
a relaxation. This is a worst-case bound for each phase
price pair. Retry spans are charged at the more expensive
phase regardless of valuation.

## Conditional results at matched success

Use the [prior model](gfn_aligned_carry.md#matched-price-sensitivity)
for conditional prime rate, prefix fill, recovery, inflation,
three terminal copies, 41 paired recovery slots, 12,000 terminal
retries, 164 replays, audits and risk debits. The
[recovery replay](gfn_prefix_recovery.py) checks every prefix.
The screening transfer at the same upper raw k as the original
grid is 1,953.673724 T4-years, plus three days. Initial and
retry overheads cost 51,850.743688 and 4,708.239229 seconds.
The fixed reserve is 119.022451 T4-years.

| Density | Jobs | Retry starts | Expected shortage cap | Score at one fewer | Score |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,608,887 | 3,204,846 | 6.521 | .500088034101126 | .500088250044776 |
| .99 | 1,625,146 | 3,237,157 | 10.222 | .500088395460983 | .500088609177223 |

Each scenario must clear .500088250031 or .500088407582
respectively. The nominal threshold has only \(1.38\cdot10^{-11}\)
of numerical margin. This tests arithmetic at a conditional
crossing. Actual prime density and equipment uncertainty are
far larger.

The table uses T4-years. Direct transfer uses the
[earlier and slower paired tariffs](gfn_joint_exposure.md#repricing-at-a-slower-measured-control).
The ratio column multiplies only primary and retry phase costs
by \(8834664192/9077750272\), the previous
[virtual count ratio](gfn_aligned_carry.md#packed-transfers-and-matched-control).
Its transfer to these inputs needs a new arithmetic test.

| Density | Rates | Prior | Direct | Ratio | Projected saving | Speedup |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Earlier | 112,353.623 | 115,174.377 | 112,229.306 | .110648% | 1.001108× |
| 1 | Slower | 125,907.976 | 129,010.992 | 125,695.401 | .168834% | 1.001691× |
| .99 | Earlier | 113,470.930 | 116,316.643 | 113,341.829 | .113775% | 1.001139× |
| .99 | Slower | 127,163.444 | 130,293.056 | 126,943.978 | .172586% | 1.001729× |

At nominal density the arithmetic must save 2.564787% or
2.506138% to match prior totals. Under the virtual ratio
the screen can cost at most 1.063632 or 1.108808 times the
transfer before breaking even. A 25% price increase would
require 3.008885% or 2.900607% faster phases. The analogous
screen factors at .99 are 1.066081 and 1.112335. This grid
earns no timing credit. The next test should compare the
full cost of forming and matching the keys and confirming
strikes, then check repeated carry arithmetic on even d.
No large prime was labeled or tested.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_anchor_grid.py
~~~

The low-priority M4 construction pilot took .89 CPU / .91
wall seconds, peak RSS 47,185,920 bytes. The separate
sample and exponent census took 1.75 CPU / 1.77 wall,
peak RSS 42,450,944 bytes. Two digest and axis checks took
.21 CPU / .29 wall seconds. The saved screen, certificate
and price replay took 2.16 CPU / 2.40 wall seconds, peak
RSS 84,869,120 bytes. Together these used 5.01 CPU / 5.37
wall seconds. No GPU, Colab allocation or training.
