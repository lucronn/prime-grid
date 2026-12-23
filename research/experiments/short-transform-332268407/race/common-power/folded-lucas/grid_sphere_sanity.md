# Sanity check on the Prime Grid search

**The fixed grid has 5,712,316 unresolved candidates.** No two distinct
survivors can share a factor. On a separate grid with randomized rows,
even a free check of all shared factors removes less than **0.192%**
of positions on average under the sampling rule below.

The shared search took **10.9 to 14.6 times as long** as individual
tests in two timing runs on the same 64 fresh small grids. Both methods
recovered and proved the same 53 primes. The 100-million-digit search
still needs an efficient way to identify a prime in a large pool.
[Replay](grid_sphere_sanity.py) · [Viewer](<../../../../../../Explore Prime Grid.html>)

## What the pixels predict

Enter **172559269** in the viewer's **Go to number** field. This prime
at (8137, 11117) is 1 modulo 3, 31 and 37. Its diagonal steps are
32,766 and 32,768. Adding 32,766 or subtracting 32,768 lands on a
multiple of 31. Adding 32,768 lands on a multiple of 3. The fourth
neighbor, 172,526,503, is prime.

Following those two diagonals in the upper half, divisibility by 3,
31 or 37 predicts **5,946 distinct composite pixels**. An independent
coordinate walk and trial division confirmed every prediction. These
are exclusions among the ordinary numbers displayed by the viewer.
The [construction and diagonal counts](grid_sphere_autonorm.md)
give the exact offsets and a certificate for the center prime.

I reran the [viewer and overlap experiment](grid_sphere_liftcheck.md).
The JavaScript and independent sieves agreed on 36 million addresses
coprime to six. The upper and lower halves represent the same numbers.
After counting each address once, there were 5,715,127 prime pixels.
Extending the trial cutoff to 111 million proved 2,811 of their
associated large integers composite.

On smaller 365-bit targets, the 26,624 highest-ranked choices across
2,048 rows gave 695 primes, compared with 686 in the same number of
random controls. The estimated difference was +0.034 percentage points.
An approximate 95% interval using the paired standard error across
rows runs from −0.231 to +0.298 points. The experiment leaves small
effects unresolved.

For the fixed full-size example each surviving pixel a corresponds to
\(n_a=A+Da\), with \(D=2^{166096414}3^{16}\). Every such integer is
coprime to all primes through 110 million. If p divided two different
labels it would divide \(D(a-b)\), with \(0<|a-b|<108000000\).
This is impossible. Consequently a modulus preserving all 5,712,316
remaining candidates has at least \(5712316\cdot332192810\) bits.
A single dense residue spans at least **237.19 TB** in decimal units.
The [shared Euler implementation](grid_sphere_liftpower.md) would
spend over 15,616 device-years on 332,192,809 full reads and writes at
320 GB/s even if it could restrict its modulus to those survivors.

## Fresh small-grid experiment

I used the first two 60-bit primes from the [saved chains](grid_radial_seed.md),
starting at viewer pixels 517,636,837 and 391,583,741. Their product q
and \(W=173\#\) give \(q^2<n<q^3\), so the verification exercises the
cubic certificate. For each of 64 draws take a fresh 64-bit prime v,
a uniform shift z modulo W, the first four accepted tickets and four
columns per ticket. Freeze all 1,024 labels before any primality checks.
The replay uses seed 202612185715127. SHA-256 of the ordered 44-byte
big-endian labels is
`0cb0d29fa9d13b2d40036631fecf72343edde2fae1ffcae7b8f1c239d675a754`.

| Primes in a grid | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Grids | 26 | 24 | 13 | 1 |

FLINT independently checked every 346–349-bit label. All three searches
returned exactly the same primes, each with the [full order proof](grid_circle_certified.md).
Checking common factors excluded 14 composites, as verified by comparing
every pair. Counting 14 exclusions on these small grids gives an empirical
rate specific to the smaller wheel.

| Search from the same prepared inputs | First run, ms | Replay, ms |
|---|---:|---:|
| Separate order tests | 46.0 | 52.3 |
| Common-factor check then separate tests | 55.9 | 47.4 |
| Two shared products | 669.5 | 568.2 |

Each entry is the median of three interleaved one-thread CPU timings over
all 64 grids. Timings include initial powers, retrieving all hits and
proving them. Input generation and FLINT reference checks run separately.
The smaller difference for the common-factor check changed sign.
The [previous 34.4× result](grid_sphere_liftcert.md#planted-divisor-at-full-height)
measured one late computation modulo a known 545-bit divisor with
precomputed powers. That divisor was deliberately planted in a composite.

## How many candidates can common divisors eliminate?

Use the [randomized progression](grid_reciprocal_flat.md). Fix any
valid step q. Set \(N=332192810,\ H=2^{N+44}\), let W be the first
primorial with \(qW\ge 2^N\), and let y be its largest prime.
A row consists of \(T=5000\) labels
\[
 n_d(c)=1+q(c+Wd),\quad 1\le d\le T,\qquad 0\le c<W.
\]
Let \(U(c)=[\gcd(1+qc,W)=1]\) and \(a=\mathbb E_c U=1/M(y)\),
where \(M(x)=\prod_{p\le x}p/(p-1)\). Each accepted row is pairwise
coprime. Two distinct accepted labels sharing a divisor are both
composite because their ratio is below \(T+1<y\) in either order.
Repeated tickets require deduplication.

For each prime \(p>y\), define \(g_p(c)\) as the indicator that the
row is accepted and contains a multiple of p. Each p can strike at
most one column of a row. Put \(\mu_p=\mathbb E_c g_p\).
For a uniform 64-bit prime v and uniform z modulo W write
\[
 T_v f(z)=v^{-1}\sum_{0\le t<v} f((z+t)v^{-1}\bmod W),\qquad b=T_vU(z).
\]
Here the factor outside the sum is ordinary division. By the
[Fourier variance bound](grid_reciprocal_star_bounds.md),
\[
 \mathbb E_{v,z}(T_vg_p)^2\le\mu_p^2+\lambda\mu_p,\qquad
 \lambda < 5.937\cdot10^{-11}.
\]
On \(b\ge\tau a,\ \tau=0.99\), accepted rows conditional on v,z and
their proposal indices are independent. Each has probability
\(T_vg_p/b\) of containing p. Count ordered row pairs to charge both
positions. An upper bound for the expected fraction removed among
m rows, conditional on filling m within 50,000 proposals, is
\[
 \frac{\eta+(m-1)(\sum_p\mu_p^2+\lambda\sum_p\mu_p)/(T(\tau a)^2)}
      {1-\eta-\xi_m},\qquad
 \eta=\frac{\lambda}{a(1-\tau)^2},\quad
 \xi_m=\exp(-(L-m)^2/(2L)),\quad L=50000\tau a .
\]
The variance bound on b charges \(\eta\) for low acceptance. The binomial
lower tail charges \(\xi_m\) for shortfall at higher acceptance.
Counting repeated tickets as collisions only increases this bound.
The result measures expected removals as a fraction of all mT slots.

### Bounding the prime sums

If \(p\mid q\) then \(g_p=0\). Otherwise, for a subprimorial \(J=P_x\mid W\),
there are \(\varphi(J)\) admissible classes modulo J. In each class the
condition \(p\mid n_d\) fixes one residue of the lift modulo p. Hence
\[
 \mu_p\le \frac{T}{M(x)}(1/p+J/W).
\]
Take \(x=25000000\) up to \(S=\sqrt H\). The elementary \(P_x\le4^x\)
gives \(SJ/W<2^{-1000}\). Each label has at most one prime factor
above S. Using the logarithm of the Mertens product gives
\[
 \sum_p\mu_p\le T\left(a+
  \frac{\log(M(S)/M(y))+2^{-1000}}{M(25000000)}\right)<2726.
\]
For \(p>2^{60}\), use \(\mu_p\le T(2^{-60}+1/W)\) for one of the
two factors in the square. For smaller p take \(x=150000000\),
so \(J/W<2^{-1000}\). Write \(Y=153330000<y,\ h=\log Y\),
\(\epsilon=0.05/h^2\). Partial summation of \(1/(t^2\log t)\)
against \(\theta(t)\), with \(|\theta(t)-t|\le\epsilon t\), gives
\[
 \sum_{p>Y}p^{-2}\le
 (1+\epsilon)\int_Y^\infty\frac{dt}{t^2\log t}
       +\frac{2\epsilon}{Yh}
 \le \frac{(1+\epsilon)(1-1/(h+2))+2\epsilon}{Yh}.
\]
For the second inequality substitute \(t=Ye^u\), then use
\(\int_0^\infty ue^{-u}/(h+u)\,du\ge1/(h+2)\) by convexity.
The replay uses interval arithmetic and the same explicit theta
and Mertens bounds as the [wheel calculation](grid_reciprocal_flat.md).
[Dusart, Theorems 5.2 and 6.12](https://arxiv.org/pdf/1002.0442)

| Accepted rows | Positions | Mean exclusions below | Mean fraction below |
|---:|---:|---:|---:|
| 957 | 4,785,000 | 7,986 | 0.16690% |
| 1,098 | 5,490,000 | 10,498 | 0.19122% |

## Could the least common multiple shrink a shared calculation?

For any fixed q, v and all 50,000 proposed tickets, draw z uniformly
modulo W. Except with probability below \(2^{-103}\), **every subset**
of distinct accepted labels loses less than 2,048 bits per label on
replacing their product with their least common multiple. This bound
allows selecting the subset after seeing the entire draw.

To see this, fix one raw position \(i=(t,d)\) and form \(D_i\) by
multiplying both possible differences
\[
   (u-t)v^{-1}\bmod W + W(e-d-w),\qquad w=0,1
\]
for every different ticket u and column e. The residue in this
expression is the least nonnegative representative before the
addition. Each factor is nonzero since \(v<W\). There are fewer
than 500 million factors, each smaller than \(2^{221460684}\) in
absolute value, giving \(\log_2|D_i|<2^{57}\).
This product is independent of z. For any subset containing i,
\(\gcd(n_i,\prod_{j\ne i}n_j)\) divides \(D_i\), since q is coprime
to \(n_i\) and same-ticket columns contribute nothing. The two
choices of w cover both possible wraps of the shift.

Write \(B=2048,\ \alpha=1/10,\ \sigma=1-\alpha\). For any fixed divisor
f coprime to q the probability it divides \(n_i\) is at most \(1/f+1/W\).
A common divisor of at least \(2^B\) either has a prime at least that
large or contains a divisor in \([2^B,2^{2B})\). In the latter case
multiply prime factors up to the first crossing. For accepted i all
of them exceed y. Thus the probability per raw position is at most
\[
 2^{57}(2^{-B}+1/W)+2^{2B}/W+
 2^{-\alpha B}\prod_{\substack{p\mid D_i\\p>y}}(1-p^{-\sigma})^{-1}.
\]
The logarithm of the product is at most
\[
 \frac{2^{60\alpha}\log(M(2^{60})/M(Y))
       +(2^{57}/60)2^{-60\sigma}}{1-Y^{-\sigma}}<50.83 .
\]
This uses the harmonic sum through \(2^{60}\) and the bit budget
for all larger primes. Union over 250 million raw positions costs
less than \(2^{-103.57}\). Build the lcm by inserting labels one
at a time. Each logarithmic loss is bounded by the common divisor
just considered. The small-wheel replay checked this divisibility
on all 24,960 accepted positions across all 2,310 shifts, including
3,919 positions with actual overlap.

The chance of any repeated ticket among all 50,000 raw proposals
is at most \(\binom{50000}{2}/2^{63}<1.36\cdot10^{-10}\).
For the 5,490,000 distinct-label case, the maximum width saving
is below **0.000617%**. A dense residue still takes at least
227.965 TB. The two binary powers of the [shared algorithm](grid_sphere_liftcert.md)
require at least \(N-513\) squarings. At 320 GB/s for one full read
and write each, the corresponding traffic alone takes more than
15,008 device-years. This estimate applies to that representation
and squaring schedule. The cost of producing a short aggregate
directly remains open.

## Building a proof into the candidate

* On the [square family](grid_sphere_autoorder.md), choosing the
  base from the candidate made every reduced example pass the Euler
  check. Only 114 of 1,115 were prime. The separate certificate needs
  up to 111.3 million modular products to check and the initial residue
  needs another 258.4 million to produce in the tested schedule.
* A [fixed elliptic point](grid_sphere_autoec.md) removes the preliminary
  scalar multiplication. The test agreed with FLINT on 616 small
  candidates. At full size, the remaining path costs 830 to 997 million
  modular products per candidate, before other overhead.

## Baseline and eligibility

The [T4 record](../../broad-screen/cuda/summary.json) contains 4,096
timed steps for the leading exponent. The 26.11 days per test and
110,663 T4-years for 50% discovery are projections. The latter
assumes 1,546,929 independent trials all as favorable as the leader.
Thirteen such tests in one year give about **0.000583%** modeled
discovery probability before proof. To reach 50% in 13 independent
tests each would need 5.19% odds.

The December 16 [two-report sample](../../broad-screen/ranking.json)
contained 5,449 distinct exponents. I verified their primality, checked
the file hashes and recomputed the trial-factor and P−1 estimates for
each. The expected number of Mersenne primes in that sample is 0.001966
under the model. Independence gives **0.1964%** probability of at least
one across the sample. The two reports cover selected factoring depths
and prior work. [GIMPS heuristic](https://www.mersenne.org/various/math.php)

The [random-grid calculation](grid_reciprocal_flat.md) addresses the
chance a fresh sample contains a prime with a passing witness. Obtaining
its identity and proving it are additional computational tasks. EFF
requires a specific prime of at least 100 million digits, a reproducible
deterministic proof and publication in a qualifying refereed journal.
[EFF rules](https://www.eff.org/awards/coop/rules)

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_sphere_sanity.py
~~~
