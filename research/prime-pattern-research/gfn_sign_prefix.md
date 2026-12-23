# Price-prefix survival with prescribed quadratic characters

## Protocol · December 21, 2026

The [common-product calculation](gfn_survival_product.md) randomizes
all odd-prime images. Preserve the actual Legendre signs at every
progression prime. Conditional on those signs, randomize the remaining
logarithms independently for distinct odd primes and fresh q.
A preliminary check on seven squarefree kernels showed variation
in the 32-to-40-bit products. A separate pilot of progression
positions suggested harmonic mass below 1.913 at 79 bits. Test
simultaneous mean bounds on the actual fixed price prefixes with
a fresh seed and a single small sample.

* Keep the prior 6,413,294 shallow survivors, 16-second job bins
  and tie order. Use Python 3.12 Random(20261221488), 262,144
  proposals. Draw b uniformly from 8 through 54, k uniformly
  from [2^b,2^(b+1)), retain when randrange(k) is below 2^b,
  and keep primes at q = 1 + 2^24 k. Bound the total prime
  harmonic mass by the upper KL endpoint at risk 5e-11.
* In increasing price order, partition the first power of two
  at or below the smallest nonempty price prefix into 16 equal
  strata, starting with 16 singletons if necessary. Double the
  endpoint with 16 new strata at each step, clipping the last
  block. For each retained prime sample one rank independently
  per stratum by numpy default_rng(20261221489), row major.
  At each price cutoff c including the whole population form the
  sampled fraction X by counting matching ranks below c weighted
  by stratum size and dividing by c.
* Test the upper mean .520 using the product over prime draws
  of 1 + (.520 − X)/2. Require a lower log product of at least
  32 using the pointwise bound log(1+x) ≥ x − x². Check all
  prefixes simultaneously, using at most 2,949 tests. Charge
  1e-10 total risk including the harmonic endpoint. Require the
  resulting common lower bound on mean survival to clear
  .90 times 32/79 and the off-diagonal row bound to be below
  .38. Round the mean proportion down to .0001 and the variance
  coefficient up to .001. Report any failed gate.
* Check the Legendre rule on physical strikes and count small
  fixed-parity quotient laws exhaustively. Compare with the
  unconditional case and the pessimistic case of all signs
  matching. On success reprice both prime rates with all earlier
  debits, proof, independent verification, recovery and screening
  costs. Require both projected bills to beat the old prefix
  budgets. No target labels, accelerator or large screen.

## Conditional law and variance

Let \(N=(256D)^{2^{23}}+1\) and \(q=1+2^{24}k\) be prime,
\(256\le k<2^{55}\). Work in the exponent quotient of size
\(2k\) at q. The strike target is k. Since \(q\equiv1\bmod8\),
two has even logarithm. Write \(D=2^a d\), d odd. The parity
condition is exactly
\[
  \left(\frac{D}{q}\right)=\left(\frac{q}{d}\right)=(-1)^k.
\]
The middle expression is the Jacobi symbol. Every q here is
larger than D. The sign constraint is a proven necessary condition
for this q to divide N. A match alone leaves divisibility open.

Use independent uniform lifts of the exact parities of the
odd-prime logarithms, with a fresh assignment at each q.
On a match, subtract the fixed parities and divide by two.
The resulting equation in the cyclic quotient of order k has
hit probability \(1/k\) by primitivity. On a mismatch the
probability is zero. For this model the individual survival is
\[
 p_i=\prod_{q:\ {\rm match}(i,q)}(1-1/k).
\]
It varies among entries. This calculation fixes the signs of
all underlying factors while retaining the randomness of the
higher characters. Actual modular powers are deterministic.

When both rows match, the [minor calculation](gfn_survival_product.md#dependence-calculation)
applies with k replacing \(2k\). A mismatch by either row at
this prime gives relative joint survival exactly one. Use the
same neighbor counts as before, now with divisor stride d for
\(d\mid g\) and squared denominator \((k-1)^2\). The upper
relative excess weights \(w_{ij}\) are symmetric and nonnegative.
The two parts of the row bound are .350333414843844250 and
.027067412221421493. Write \(R=.377400827065265743\).
For any fixed c entries, mean survival count \(\mu=\sum p_i\)
and count S, the inequality \(2p_ip_j\le p_i^2+p_j^2\) and
Cauchy–Schwarz give
\[
 \operatorname{Var}S\le\sum_i p_i(1-p_i)+
    \sum_{i\ne j}w_{ij}p_ip_j
 \le\mu-(1-R)\sum_i p_i^2
 \le\mu[1-(1-R)\mu/c].
\]

## A single sample for all means

Write \(H=\sum_q1/k\). Each accepted k occurs with probability
\(1/(47k)\) per proposal before conditioning on acceptance.
The [driver](gfn_sign_prefix.py) retained 181,524 proposals in
the thinning step. Of these 9,919 were prime. The one-sided
binomial KL ceiling .040461 gives \(H\le1.901667\) with sampling
risk \(5\cdot10^{-11}\). The k digest, unsigned little-endian
64-bit in draw order, is

~~~text
c36e9024ffe39fd7caadf95ac365ba9b9e1c6ceae1da3effe42723b5c2cf2cce
~~~

Given the accepted count, the ordered accepted k are independent
with probability \(1/(kH)\) each. For each q and each of the
201 strata draw one price rank uniformly within that stratum.
Order ties by increasing D. For a fixed nonempty prefix of c
ranks let \(X_c\) be the sum of widths of strata whose drawn rank
lies in the prefix and matches q, divided by c. Its expectation is
\[
  \eta_c=\frac{1}{cH}\sum_{i\le c}\sum_{q:\ {\rm match}(i,q)}1/k.
\]
Only the last stratum can extend past c. The first occupied bin
has 3,055 entries, so the first block has size 2,048. At every
price cut the total width through the last stratum is at most
\(17c/16\), verified with integers. Thus \(0\le X_c\le17/16\).
Across accepted draws the statistics are independent for a fixed c.

If \(\eta_c\ge.520\), each positive factor \(1+x\) with
\(x=(.520-X_c)/2\) has mean at most one. The product therefore
exceeds or equals \(e^{32}\) with probability at most \(e^{-32}\)
by Markov's inequality. For \(x\ge-1/2\), differentiation gives
\(\log(1+x)\ge x-x^2\). Compute the lower sum by exact rational
arithmetic on the first and second integer moments. The program
checks for int64 overflow before summing. The minimum lower sum
was **66.01175156** at the first occupied bin. All 2,157 distinct
nonempty prefix sizes, including the full list, passed. The empty
prefix has deterministic count zero and needs no statistical test.
The union allowance \(2949e^{-32}<3.735\cdot10^{-11}\) keeps
total risk below \(10^{-10}\). Dependence among prefixes is allowed.

The empirical match fractions spanned .49843161 to .50157666,
with .49998643 on the full list. The 1,993,719 rank draws,
zero-based, unsigned little-endian uint32 in row order, have
SHA-256

~~~text
a4ec40e9bdce4b2fdcb9cdeec8b13fb1437c2be859677c6f2b86cbaa06de9495
~~~

Using \(-\log(1-1/k)\le 1/k+1/[2k(k-1)]\), the correction
over **all** integers from 256 onward telescopes to \(1/510\).
By Jensen's inequality for the exponential,
\[
 \frac1c\sum_{i\le c}p_i\ge
 \exp\!\left(\frac1c\sum_{i\le c}\log p_i\right)
 \ge \exp(-.520\cdot1.901667-1/510)>.37126929 .
\]
Treating every sign as compatible would only give .149027,
which cannot support the projected supply. Use .3712 as a
common lower bound on the average, giving at least
2,380,614.7328 expected survivors for the full list and
\(\operatorname{Var}S\le.769\mu\) at every price cutoff.
No single candidate needs to have survival probability .3712.

## Projection and limitations

Rebuild the [price menu](gfn_valuation_order.md#a-hard-initial-budget)
and apply each mean and variance bound to its own expected
shortfall. The fixed ordering and all cuts precede sampling.
The full job list for a screen is selected before proof attempts.

| Conditional prime rate | Jobs | Retry cap | Score one fewer | Score | Projected T4-years |
| --- | ---: | ---: | ---: | ---: | ---: |
| Nominal | 1,660,855 | 3,304,305 | .5000873817330 | .5000875911504 | **110,229.85** |
| 99% of nominal | 1,677,632 | 3,337,644 | .5000875234145 | .5000877307372 | 111,315.97 |

The initial budgets round up to 3,349,630,591,303 and
3,383,515,833,242 seconds. Pressures from first-prime loss,
quarantine and overflow are below .00021203 and .00025528.
Include the 2,727.50069602-year screen, ordering hour, retry
limits, 39 recovery pairs, terminal proof and independent replay.
Debit twice .0020021, lookup and screen sampling risks of
\(10^{-8}\) each, \(10^{-10}\) for the witness and \(10^{-10}\)
for this simultaneous supply test. This study uses its own
sample and replaces the preceding product estimate.

Against the old nominal and stressed prefix projections, savings
are 12.18 T4-years (.011044%, 1.000110×) and 50.80 (.045618%,
1.000456×). The sign-aware bounds cost 5.74 and 5.94 years more
than the [random-unit cases](gfn_survival_product.md).
The different sampling bounds and modeling assumptions change
together. The observed matches concern screening survival.
Neither the unobserved higher logarithms nor the conditional
prime rates on the selected list after prior misses have been
validated. The nominal rate is \(1.781072417990198\cdot
79/333192839\). No enrichment multiplier is applied.

## Checks and reproduction

There were 648 small parity laws including 405 pairs excluded
by parity. Among 16,384 physical pairs for the first 64 additional
primes there were 8,205 sign matches and all 24 actual strikes
matched. An independent check enumerated 93,600 translated targets
and verified 116,592 physical sign identities including strikes
of both parities. Independent direct FLINT primality and random-bit
rejection reproduced the entire prime digest and the upper KL
root .04046065546542.

A second prime-researcher replay independently rejected 19
composites among 9,938 Euler passes by deterministic Miller–Rabin
tests in this range. It used reciprocity in the opposite direction
and accumulated changes in the two moments in rank order. Both
digests and every prefix test agreed. At the weakest cut the
weighted counts sum to 15,188,608 and their squares sum to
24,235,655,168, giving the exact bound 61,608,932,759/933,302,500.
The direct log product was 79.75118. The independent prices
agreed to eight decimals.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_sign_prefix.py
~~~

The M4 run used 2.38 CPU / 2.42 wall seconds, peak RSS
426,803,200 bytes. An initial run encountered an empty bin
when dividing by the prefix count. It stopped before the test
statistic and used 2.14 CPU / 2.25 wall seconds. Restricting
the test to positive prefix sizes fixed the issue. Replaying
the common-product driver after sharing its coefficient and
pricing routines reproduced both old outputs in 1.79 CPU /
1.81 wall seconds. Independent sign checks used 1.86 CPU /
1.90 wall seconds, peak RSS 407,339,008 bytes. A direct gcd
calculation matched both parts of the covariance row in another
.22 CPU / .24 wall seconds. The separate harmonic and parity
replay used .382 CPU seconds. Preliminary
kernel and sampling investigations used about 1.33 CPU seconds.

