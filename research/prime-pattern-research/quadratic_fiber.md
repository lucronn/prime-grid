# Prime probability with one complete start coordinate

## Protocol · 2026-12-18

The [reverse count](quadratic_reverse.md) controls representations.
Test actual prime **upper bounds** without assuming their distribution.
Give a selection rule the entire first coordinate \(A\), one of
\(2^{100000}\) equal bins in the permitted interval of \(\beta\),
and \(\beta\bmod 2^{100000}m\), where \(m\) is any fixed odd
integer below \(2^{25}\). Allow arbitrary nonlinear functions
of these inputs and any fixed slope. Compare the best possible
single-slot probability with ten times the original equal-rate
model. Require a finite bound below \(1.34\cdot10^{-6}\).
Charge gcd rejection even for an adversarial rough first coordinate.

* Apply an upper Selberg square in \(\beta\) supported through
  \(Y=2^{41000000}\) for split primes above the wheel. Account
  for primes dividing \(A\), the actual progression length and
  all endpoint errors.
* Lower bound its normalization with the odd divisor convolution
  of the character of two. Use coefficientwise domination and
  bound the excluded prime products from the previous integer
  wheel logs. Estimate the worst reciprocal sum on factors of
  \(A\) by a prime-count and first-moment quotient sieve through
  \(2^{28}\), secants above \(B\) through \(2^{27}\) and a
  cardinality bound on larger factors.
* Verify small Euler coefficients, the convolution identity,
  modular root multiplicities, Selberg majorization on toy
  progressions and the rational target bounds. Give a cost
  floor for a shortlist from the same observed data, with no
  independence assumption. Keep richer modular information
  and full-start methods outside this rejection test. One
  low-priority CPU thread, no prediction holdouts.

### Refinement before measurement

Also test \(Y=2^{42700000}\). Use the sum of the divisor
function to replace the worst-case endpoint count for every
pair. The prime-researcher review suggests compressing all
positive local exponents to a single radical, taking out one
geometric factor at primes of \(A\). Check a common limit for
every progression with a wheel-smooth step and length at least
\(2^{85500000}\). Report both cutoffs and the cost of replay.

### Unrestricted steps after the first run

The wheel-smooth progression cap was \(1.245\cdot10^{-6}\).
Remove the step restriction by charging all additional split
primes dividing the step to the Euler overhead. Bound their
reciprocal sum using the largest possible step in the original
interval. Test the same \(1.34\cdot10^{-6}\) threshold for
length at least \(2^{85500000}\). Also test a selection rule
given arbitrary adaptive residue queries and interval comparisons
leaving only \(2^{1000000}\) consecutive progression elements.
Try to exclude 1,000-fold enrichment and reprice nine direct
proof attempts. Include all nonempty final classes and state
how small exceptional leaves would affect the bound.

## A uniform cap for every rough first coordinate

Use \(A=F\alpha-1\), \(Z=hL\beta\) and
\(N_s=A^2-2(hLs\beta)^2\) as in the
[original sampling rectangle](quadratic_single.md).
Fix any \(A\) in it that passes the wheel. Suppose the
remaining \(\beta\)'s before the gcd check form a progression
of \(P\) consecutive terms of positive step \(b\) inside
the allowed interval. Give these terms equal initial mass
and condition on \((A,\beta)=1\). Exclude empty leaves.
The following are upper bounds for each prescribed slope,
even when the choice of slope depends on the observed data.

| Minimum \(P\) | Step | Sieve cutoff bits | Prime probability upper | Nine attempts, upper |
|---:|---|---:|---:|---:|
| \(2^{85500000}\) | Wheel-smooth | 41,000,000 | \(1.29653\cdot10^{-6}\) | 0.001167% |
| \(2^{85500000}\) | Wheel-smooth | 42,700,000 | \(1.24491\cdot10^{-6}\) | 0.001121% |
| \(2^{85500000}\) | Arbitrary | 42,700,000 | \(1.26385\cdot10^{-6}\) | 0.001138% |
| \(2^{1000000}\) | Arbitrary | 499,000 | \(1.32288\cdot10^{-4}\) | 0.119059% |

A wheel-smooth step has all prime factors at most \(B=2^{25}\).
In particular the protocol's two observations on \(\beta\)
leave a progression of length above \(2^{85500000}\) by
the [start size certificate](quadratic_single_bounds.py).
The upper bounds exclude even tenfold concentration in
the first three cases relative to the equal-rate model
\(1.7870636/R\), and thousandfold in the last case. The
bounds on absolute probability are independent of that model.

### Scope of the observation

Fix the random coins of a predictor. Exact residue answers
about \(\beta\) intersect by CRT to give one residue class
whenever consistent. Comparisons of \(\beta\) with thresholds
intersect to an interval. Both the moduli and thresholds
may be chosen from \(A\) and earlier answers. Every terminal
transcript therefore gives a progression before the gcd
check. The conclusion also applies to unions of such
progressions when each nonempty component meets the length
condition and the component mixture uses the original
conditional weights. A list of \(t\) slots chosen from the
transcript hits a prime with probability at most \(t\)
times the per-slot bound, by the union bound. The list may
be ordered adaptively on simple binary test outcomes by
taking its all-fail path. Extra arithmetic information
returned from failed tests requires a new analysis.

If short exceptional leaves have total conditional probability
\(\epsilon\), the upper bound becomes
\(\epsilon+(1-\epsilon)\min(1,t\,\mathrm{cap})\).
A rule that deliberately samples only short leaves needs
its own conditional bound. A general nonlinear statistic
of all digits need not have progression fibers.

### Gcd and worst-case losses

Let \(n=166096422\), so \(A<2^n\) has at most
\(K=\lfloor n/25\rfloor=6643856\) distinct prime divisors,
all above \(B\). The worst reciprocal sum is bounded by
taking all primes in \((B,2^{27}]\), then charging \(2^{-27}\)
each for the remaining allowance. On a quotient interval
\((a,b]\), the secant of \(1/x\) gives
\[
 \sum_{a<p\le b}1/p\le
 \frac{(a+b)(\pi(b)-\pi(a))-\sum_{a<p\le b}p}{ab}.
\]
Use the six adjacent intervals with endpoints
\(\lfloor2^{28}/i\rfloor,\ i=2,\ldots,8\).
The existing [prime quotient sieve](cf_sieve.py) counted
5,539,864 primes in the range and yielded
\(C=\sum_{p\mid A}1/p<0.086219609\). An independent
prime-researcher bound used partial summation with
\(\pi(x)<x/(\log x-1.5)\), obtaining \(C<0.088\).

For \(p\mid A\) dividing the step, every term passes the
gcd condition at \(p\) on a nonempty leaf. Other factors
remove at most \(1/p+1/P\) of the terms each. Thus at
least \(1-C-2^{-100}\) survive. All the numerical upper
bounds include division by this lower fraction.

### Selberg square and endpoint errors

Use split primes \(B<p\le Y,\ p=1,7\bmod8,\ p\nmid b\).
In the progression index the number of forbidden residues
where \(p\mid N_s\) is \(r_p=2\) except that \(r_p=1\)
if \(p\mid A\). Indeed \(p\nmid hLs\), the change of
variable is invertible, and 2 is a square. These primes
are all below every candidate. Dropping primes dividing
the step can only increase the upper bound.

Use the [Selberg square](quadratic_prefix.md) supported
on squarefree \(d\le Y\) with these primes. The product
density is \(1/G\) where
\[
 G=\sum_{d\le Y}g(d),\qquad
 g(d)=\prod_{p\mid d}\frac{r_p}{p-r_p}
\]
on the support. Its coefficients have magnitude at most
one before squaring. Each ordered pair \(d,e\) costs
at most \(2^{\omega([d,e])}\) endpoint errors in the
progression. For \(Y=2^{41000000}\), the crude total
\(Y^{2+2/25}\) already suffices. More generally
\[
 \sum_{d,e\le Y}2^{\omega([d,e])}
 \le\left(\sum_{d\le Y}\tau(d)\right)^2
 \le Y^2(1+\log Y)^2 .
\]
This is below \(2^{-1000}P\) for each cutoff used above.

### Lower bound on the sieve normalization

Let \(\chi_2\) be the character of two on odd integers,
zero on even ones. The nonnegative coefficients of
\(f=\mathbf1_{\rm odd}*\chi_2\) are \(e+1\) on split
prime powers \(p^e\) and \([2\mid e]\) on inert ones.
For these even integer \(Y\),
\[
 \sum_{d\le Y}\frac{f(d)}d
 =\sum_{\substack{a\le Y\\a\ {\rm odd}}}\frac1a
  \sum_{v\le Y/a}\frac{\chi_2(v)}v
 \ge0.3115\log Y-1 .
\]
The inner tail is bounded by \(2a/Y\) by partial
summation since character interval sums have magnitude
at most two. The first 100,000 terms give
\(L(1,\chi_2)>0.623\) including the tail. The odd
harmonic sum is at least half the logarithm by integration.

Map local exponents to a divisor on the Selberg support,
allowing all removed factors to range freely. At a split
sieve prime outside \(A\), all positive powers collapse
onto one copy of \(p\), with combined mass
\[
 \sum_{e\ge1}(e+1)p^{-e}=(2p-1)/(p-1)^2\le 2/(p-2).
\]
At a split sieve prime dividing \(A\) write \(e+1\)
as the convolution of two constant sequences. Remove
one geometric series at cost \((1-1/p)^{-1}\).
Compress the other onto either 1 or \(p\), giving
positive mass \(1/(p-1)\). Each compressed divisor
is at most the original integer and still at most \(Y\).
The inert series and the two full geometric factors
for split wheel primes cost at most
\(\zeta_{\rm odd}(2)P_1P_7\) in the notation of the
[reverse count](quadratic_reverse.md). The extra loss
at factors of \(A\) is at most
\(\exp(CB/(B-1))\). Thus
\[
 0.3115\log Y-1\le G\mathcal H,\qquad
 \mathcal H\le 10.487833
\]
for a wheel-smooth step, by the [finite certificate](quadratic_fiber.py).
Here \(\zeta_{\rm odd}(2)<1.234\) by summing through 2,047
and integrating the remaining decreasing terms. At the
larger smooth cutoff the certificate gives \(G>879065.21\).

### Arbitrary steps

A missing split prime \(p>B\) in the step costs at most
\((1-1/p)^{-2}\) for its whole series. The wheel contains
1,031,727 primes, of which at most \(\pi(2^{20})\) are
below \(2^{20}\). Hence \(\log_2 L>18900000\). The original
interval has length \(X2^{-55}/(hL)\), so \(P\ge2^u\)
implies
\[
 \log_2 b<n-\log_2 h-55-18900000-u+1=:b_*.
\]
At most \(b_*/25\) distinct primes above \(B\) divide
the step. Multiply \(\mathcal H\) by
\(\exp(2b_*/(25(B-1)))\) for either unrestricted row.
The resulting cap is
\((1/G+2^{-1000})/(1-C-2^{-100})\) using the lower
bound on \(G\).

### Verification and projected work

Run [quadratic_fiber.py](quadratic_fiber.py) with the
[one-core Python command](quadratic_prefix.md).
It covered 79,166 pairs of a residue and a trial root,
also checking invertible and singular step changes,
1,024 odd divisor coefficients and 4,608 Selberg
comparisons on short progressions. The quotient sieve
uses only floor quotients and small integers.

In the 1 ms doubling model, one proof path costs 28.285
T4-days. After 75 reserve days, 1 ms per slot and a
replay, nine full attempts fit. The 50% union-bound
requirements at the larger smooth cutoff and the two
arbitrary-step cutoffs are at least 401,637, 395,620
and 3,780 tests respectively. At the modeled cost per
full test with one replay these correspond to at least
31,124, 30,657 and 293 T4-years. They are resource
floors for the indicated restricted shortlists. The
direct equal-rate projection remains 400,722 T4-years.
No full-cost discovery improvement has been measured.

## Interleaved digits · protocol before measurement

A single long progression omits predictors reading scattered
digits. Start from a block of \(2^{85500000}\) progression
indices inside the permitted interval. Give the predictor
arbitrary adaptive bit reads on the index, as long as the
unread positions hit every \(g\) consecutive places at a
leaf. Try \(g=2,3,4\), allowing arbitrary step and fixed
\(A\). Include the gcd again. Test whether nine attempts
can be ruled below 50% after reading as many as two of
every three bits. Do not extend a bound to \(g=4\) if
its numerical margin fails.

For odd \(d\le 2^{2w}\), bound the absolute error in each
residue class by the largest nontrivial digit Fourier
product. Try one factor at most \(\cos(\pi/(2^g+1))\)
per \(2w+2g\) consecutive bits. Verify no-wrap by exact
small residue paths for **all** permitted small masks,
and compare actual histograms against the Fourier envelope.
Start with \(w=2450,1280,660\), respectively. Include
all ordered sieve pairs, singular steps and large common
prime loss. Use only integer powers of small exponents
for the numerical comparisons.

### First result and a stronger test

The individual-frequency bound for \(g=2,3,4\) gave
19.862%, 38.083% and 74.111% respectively for nine
attempts. The third missed the rejection threshold.
Keep the same initial progression, data and metric. Try
all gaps through **eight** at \(w=1100\). Use high moments
of disjoint digit blocks and sum over reduced frequencies
by the large sieve. For \(k=8192\) compare the collision
probability of two sums of \(k\) copies with a digitwise
bound on the incoming carries. Require a full accounting
of repeated denominators, the \(6^{\omega}\) cost of
sieve pairs, discarded positions, the unused digit tail,
gcd normalization and the unrestricted step.

Before applying the bound, verify binomial residue counts
by exact integer arithmetic, and compare the digit product
with exhaustive small collisions for all masks through
eight bits. Check the actual frequency sum over small odd
denominators against the high-moment bound. Require total
additive error below \(2^{-20}\).

## What scattered bit reads can reveal

Take \(n_0=85500000\) and a full block of \(2^{n_0}\)
consecutive progression indices, known to the predictor
including its endpoints. Write the index relative to the
block in binary. Querying individual bits adaptively leaves
a fixed mask at a terminal leaf. Before the gcd check the
unread bits are independent fair coins under the original
uniform measure. Require every \(g\) consecutive positions
to contain an unread bit, jointly for the whole shortlist.
The proof also applies after revealing which of many such
blocks contains the sampled index. Charge any truncated
endpoint blocks separately.

### The direct digit bound

Let \(\Phi(x)\) be the mean of \(\exp(2\pi i x t)\)
for the relative index \(t\) in a leaf. Its modulus is
the product of \(|\cos(\pi 2^i x)|\) over free positions.
If \(x=a/d\) is nonintegral with \(d\le2^j\) odd, each
run of \(j+2g\) bits contains a free position with
\(\|2^i x\|\ge1/(2^g+1)\), using distance to the nearest
integer. Otherwise across a gap of length \(l\le g\)
the signed distances would multiply by \(2^l\) exactly:
the integer correction has magnitude less than one.
The first to last free bit span at least \(j+1\) places.
Starting at distance at least \(1/d\) is impossible.

For the ordered pairs of Selberg divisors through \(2^w\),
each individual congruence therefore has absolute probability
error at most
\[
 \cos(\pi/(2^g+1))^{\lfloor n_0/(2w+2g)\rfloor}.
\]
This follows by finite Fourier inversion, including a
translated progression of invertible step modulo the lcm.
Sum the errors over at most \(2^{2w}(1+w\log2)^2\) residue
classes as before. The numerical checks bound the cosine
by \(2^{-3/10},2^{-1/12},2^{-1/41}\) for \(g=2,3,4\).
For \(p\mid A\) up to \(2^{2w}\), use the same individual
estimate for a forbidden gcd residue, with fewer than
\(2^{23}\) primes. For larger primes the lowest 512
positions contain at least 128 free bits and their different
values are distinct modulo \(p\) when the step is invertible.
Combined excess gcd loss is below \(2^{-100}\). A step
divisible by \(p\mid A\) either rejects the entire leaf
or incurs no gcd loss there.

### High moments for gaps through eight

Take \(g=8,\ w=1100,\ Y=2^w,\ k=8192\). For a squarefree
lcm \(t\le Y^2\) supported on eligible primes, at most
\(3^{\omega(t)}\) ordered pairs give this lcm and it has
at most \(2^{\omega(t)}\) simultaneous forbidden residues.
The total error of the Selberg square is at most
\[
 \sum_t\frac{6^{\omega(t)}}t\sum_{a=1}^{t-1}|\Phi(a/t)|.
\]
No contribution occurs at \(t=1\). Reduce each fraction,
writing \(t=du\) for reduced denominator \(d\).
The sum of \(6^{\omega(u)}/u\) through \(Y^2\) is at most
\((1+\log Y^2)^6<2^{66}\) by domination by the sixfold
divisor function. Also \(6^{\omega(d)}\le d^{13/125}\)
since every prime is above \(2^{25}\) and \(6^5<2^{13}\).
For \(2^{j-1}<d\le2^j\), the cost multiplier on the
sum of the Fourier moduli is therefore at most
\(2^{66+1-j+13j/125}\), for \(26\le j\le2200\).
The estimate includes repeated fractions. In bounding the
remaining sum, enlarge to **all** reduced fractions in the
bin with odd denominator.

Use \(2k\) disjoint consecutive blocks of \(2j\) bits each.
They use \(4kj<n_0\) bits. Write \(F\) for the normalized
Fourier polynomial of one such local block, shifted to
begin at position zero. Its \(k\)-th power has degree below
\(k2^{2j}\). By Parseval the integral of \(|F|^{2k}\)
is the probability that two independent sums of \(k\)
copies of the local block agree.

Process free positions from low to high. At each one,
condition on earlier digits of the two sums. Up to the
next free position, or to the block end, the incoming
carry fixes a residue modulo \(2^l\) of the fresh
difference, where \(1\le l\le8\). Its law is
\(\operatorname{Bin}(2k,1/2)-k\). Summing the exact
binomial coefficients in residue classes modulo 256
and folding down, the maximum numerator \(b_l\) satisfies
\(b_l^8 2^{7l}\le2^{16k}\) for all eight lengths.
Thus each step costs at most \(2^{-7l/8}\). At most
seven places precede the first free bit, so
\[
 \int |F|^{2k}\le2^{-7(2j-7)/8}.
\]
Ignoring any final carry constraint is safe for this upper
bound.

The reduced fractions are separated on the circle by
\(2^{-2j}\). For a polynomial \(P\) in the exponential
of degree \(D\), sum \(|P|^2\) at these points using
disjoint arcs of this length. Each value is at most its
arc average plus the integral there of the absolute
derivative of \(|P|^2\). By Cauchy and Parseval the total
is bounded by
\((2^{2j}+4\pi D)\int |P|^2\).
For \(F^k\) the coefficient outside \(2^{2j}\) is below
\(1+13k<2^{17}\). Shifting positions back
multiplies the argument by a power of two, permuting
the reduced fractions of each odd denominator. Hölder
on the \(2k\) blocks now bounds the sum of their products
of moduli by \(2^{17+7+j/4}\).

On the remaining \(n_0-4kj\) consecutive bits use the
direct estimate with
\(\cos(\pi/257)\le\exp(-\pi^2/(2\cdot257^2))<2^{-1/10000}\).
Combining everything, the base-two exponent for the
weighted error in a bin is at most
\[
 66+1-j+13j/125+17+7+j/4
 -\frac{\lfloor(n_0-4kj)/(j+16)\rfloor}{10000}.
\]
The maximum is **−44.4809** at \(j=99\). Summing fewer
than \(2^{12}\) bins costs less than \(2^{-30}\).
The gcd errors at \(B<p\le Y^2\) have the same bound:
they are a subset of the enlarged reduced-frequency sums,
with only \(1/p\) as multiplier, including inert primes.
Above \(Y^2\) use 1,024 low bits as before and charge
less than \(2^{-100}\). The arbitrary-step overhead is
the same as in the long progression row.

The resulting upper bound per selected slot is
**0.04926743**, or **44.341%** for nine and **49.268%**
for ten. Even with zero extra cost for doubling, ten
attempts and a replay fit the original 365-day scenario.
The estimate rules out reaching 50% in that scenario
using a shortlist from this observation model. Reading
the whole index or using a joint function of its unread
digits could change the conclusion.

The [replay](quadratic_fiber.py) checked 412 masks,
3,150 exact small phase paths, 2,060 histograms, 336
small collision masks and 9,840 reduced-frequency
comparisons. The floating trigonometric checks are toy
controls. The target collision and error certificates
use integer arithmetic and rational comparisons.
