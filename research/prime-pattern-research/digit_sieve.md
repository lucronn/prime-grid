# Prime density at fixed binary statistics

## Protocol · 2026-12-16

Use both signs \(N=2^m k\pm1\) with \(m=166096404\) and \(k\)
uniform among the odd \(m\)-bit integers. Use exactly the features
from [the binary experiment](binary_protocol.md) extended to \(m\)
bits. They are weight, adjacent transitions, Hamming distance from
reflection, cyclic Hamming distances at lags 3 and 5 and the weight
of the bitwise AND with \(m\). A label in this note is the tuple of
statistics. No prime labels are used for fitting. The intended bound
allows arbitrary ranking functions of the tuple and uniform tie draws.

For every tuple of raw mass at least \(2^{-200}\), test whether the
**actual** fraction prime after trial division through \(2^{84}\)
is below 1%. Try a Fourier bound for every odd denominator through
\(D=2^{38000}\) followed by the large sieve with \(z=\sqrt D\).
Use Bonferroni through order 63 for a lower bound on ordinary
survival. The target is a finite inequality independent of prime
density conjectures. If the bound fails, preserve the computed
limit and report which assumption or constant prevents the test.
Account for rarer tuples in \(2^{40}\) uniform raw proposals.
Treat deliberate construction of very rare tuples separately.

For the single weight feature also test direct uniform construction
at any internal-bit proportion between 10% and 90%, even when the
raw class has negligible mass. Use tilted independent bits with
\(D=2^{100000}\). Test whether the upper bound is below 10,000
times the heuristic 84-bit survivor probability.

Before any target projection, check the following finite controls.

* Exhaust all assignments to the exterior neighbors of one eligible
  pair of consecutive digits. Compare the swap differences of the
  six statistics with the predicted signed sums. Use the true target
  mask locally and compare to direct feature enumeration at \(m=64\)
  and 80. Test 32 frequency and phase vectors from seed 20261216.
* Check the spacing and greedy counting bound on all binary words
  of lengths 2 through 14, with gaps 2 and 12. Compare finite Hölder
  sums over all reduced fractions of odd denominator through 15.
* At \(m=12,14,16\) enumerate the full odd multiplier intervals for
  both signs. Compare the Fourier Gram inequality against the actual
  prime fraction for every weight class at \(z=8\). Use exact trial
  division for these small controls or independently check the prime
  certificates. Check the sieve normalization and the independent
  inversion of the survival estimate.

A failed identity rejects that calculation. The goal is a bound
uniform in the choice of a predictor. Ranking a trained model, an
assumed prime prior and a holdout p-value are unnecessary for this
test. Reserve the prior experimental confirmation inputs.

## Result

For either sign the target candidates have **exactly 100,000,000
digits**. The endpoints lie between \(2^{2m-1}\) and \(2^{2m}\),
whose base-ten logarithms are 99,999,999.2508… and 99,999,999.5518….
There are \(2^{m-2}\) different odd multipliers per sign.

| Population after the same 84-bit sieve | Primary prime fraction upper bound | Independently refined upper bound |
| --- | ---: | ---: |
| Each six-feature tuple of raw mass at least \(2^{-200}\) | 0.972128% | 0.909168% |
| Each weight with 10%–90% ones among the internal bits | 0.369410% | 0.345485% |

These are unconditional finite ceilings. The true fractions may be
much smaller. Every mixture of uniform samples within the covered
classes satisfies the corresponding bound. This covers nonlinear
models on the named inputs with uniform tie breaking, including
models selected after seeing other data. Conditioning further on
individual candidates, divisors above the cutoff or test history
may change the fractions.

## A local swap gives Fourier decay

Write \(e(u)=\exp(2\pi i u)\), let \(b_i\) be the digit of \(k\)
at \(2^i\) and let \(\mu\) be uniform in a class before sieving.
All internal bits are initially independent fair coins, with endpoints
fixed to 1. To fix a tuple \(F(k)=v\), write its indicator as
the integral of \(e(\lambda\cdot(F(k)-v))\) over the six-dimensional
unit cube. Bound

\[
 \widehat\mu(\alpha)=\mathbb E_\mu e(\alpha k)
\]

by a uniform bound for the corresponding twisted expectation divided
by the tuple's raw probability. This costs at most \(2^{200}\).

Choose \(40\le i<m/2-20\). Condition on all digits outside positions
\(i,i+1\). Swapping the one from the lower position to the upper
changes \(k\) by \(2^i\). Weight and the AND statistic are fixed.
Write \(D(u,v)=b_u-b_v\). The other changes are

\[
\begin{aligned}
 2D(i-1,i+2),\qquad &4D(m-1-i,m-2-i),\\
 2\big[D(i-j,i+1-j)&+D(i+j,i+1+j)\big],\quad j=3,5 .
\end{aligned}
\]

These use six disjoint pairs of exterior fair bits. In the phase
difference \(\delta+Y\) with \(\delta=2^i\alpha\bmod1\), the
contribution \(Y\) of the features is a real linear combination of
independent fair-bit differences. Thus \(\mathbb E e(Y)\) is real
and nonnegative, being a product of squared magnitudes.

In the average over the four central configurations, bound the
00 and 11 terms by their moduli and pair the two swapped terms.
The conditional modulus is at most
\((1+|\cos\pi(\delta+Y)|)/2\). If \(\delta\in[1/4,3/4]\), then
\(\mathbb E \cos^2\pi(\delta+Y)\le1/2\) by the double-angle identity.
The mean modulus is therefore at most
\(\rho=(1+1/\sqrt2)/2\).
For starts at least 12 apart the exterior neighborhoods, including
their two reflected positions, are disjoint. No feature couples
two chosen central pairs. Conditioning on all their exterior bits
first, taking absolute values and then averaging gives a factor
\(\rho\) for each selected pair.

**Weight alone.** Tilt the independent internal bits to probability
\(p=w/(m-2)\), then condition on exactly \(w\) ones. This is uniform
at weight \(w\), and the conditioning costs at most \(m-1\) since
\(w\) is a binomial mode. Each swap has \(Y=0\), so all internal
positions are available with a spacing of two. The modulus factor
is at most \(1-2p(1-p)(1-1/\sqrt2)\), maximized at the endpoints
of the stated range. This works even for very rare weights.

## Sum over frequencies without paying for every denominator

For \(D=2^b\), take all reduced fractions \(0<a/q<1\) with odd
\(q\le D\). Multiplication by any power of two modulo 1 permutes
this set. Distinct fractions differ by at least \(D^{-2}\), so the
first \(L=2b\) binary digits distinguish them. Neither constant word
occurs, since the distance to either endpoint is at least \(1/D\).

Within a length-\(L\) word, a change between consecutive digits gives
the required \(\delta\in[1/4,3/4]\). Choose starts greedily, skipping
the next \(g-1\) possible starts after each choice, where \(g=12\)
or 2. For \(h\) choices there are at most
\(2\binom Lh2^{(g-1)h}\) words. Specify the initial bit, the chosen
starts and the change flags at skipped positions. All other flags
are determined.

Use \(K\) windows spaced \(L+g\) apart in the available span. For
one fraction the bound before conditioning is
\(\prod_{j=1}^{K}\rho^{h_j}\). Apply Hölder to the sum over fractions
with all exponents \(K\). All windows have the same multiset of
counts by the permutation property. With conditioning cost \(C\),

\[
 E(D)=\sum_{q,a}|\widehat\mu(a/q)|
 \le 2C\big[(1+2^{g-1}\rho^K)^L-1\big].
\]

The calculation uses \(u=L2^{g-1}\rho^K<1\) and bounds the bracket
by \(u/(1-u)\). It uses no statistical assumptions about the primes.

| Class | \(b\) | \(K\) | Primary \(E(D)\) upper bound |
| --- | ---: | ---: | ---: |
| Six statistics | 38,000 | 1,092 | \(4.044\cdot10^{-7}\) |
| Weight | 100,000 | 830 | \(3.985\cdot10^{-6}\) |
| Six statistics for the survival calculation | 5,292 | 7,837 | \(2^{-1100}\) |
| Weight for the survival calculation | 5,292 | 15,690 | \(2^{-1100}\) |

The last two powers use the tighter rational check. The primary
script independently checks the weaker error needed below. Replacing
\(k\) by \(N=2^m k\pm1\) permutes the frequencies and introduces only
constant factors of modulus one.

## From Fourier mass to prime counts

Let \(A\) be the event that \(N\) is prime. In the Hilbert space
with probability measure \(\mu\), use the unit vectors \(e(aN/q)\)
for reduced fractions modulo one with odd squarefree \(q\le z=\sqrt D\),
including 0 at denominator 1. In each Gram row the nonzero frequency
differences are distinct and have odd denominators at most \(D\).
The absolute row sum is at most \(1+E(D)\), hence the squared
operator norm of the analysis map is at most this quantity.

Apply the map to \(1_A\). For each \(q\), the sum over primitive
numerators on a prime input is \((-1)^{\omega(q)}\), the Ramanujan
sum for a unit at squarefree modulus. This follows by CRT from
summing all nontrivial additive characters at one prime. Every
candidate exceeds \(z\). By Cauchy–Schwarz the resulting energy is
at least \(\mu(A)^2\sum_q1/\varphi(q)\), and at most
\((1+E(D))\mu(A)\). Finally, grouping odd integers by their radical
gives

\[
 \sum_q\frac1{\varphi(q)}
 \ge \sum_{\substack{j\le z\\j\ {\rm odd}}}\frac1j
 \ge \tfrac12\log z,\qquad
 \mu(A)\le \frac{4(1+E(D))}{\log D}.
\]

Indeed \(\sum_{\mathrm{rad}(j)=q}1/j=\prod_{p\mid q}1/(p-1)\).
All unmarked logarithms in these bounds are natural.

## Conditioning on trial division through 84 bits

Let \(X=2^{84}\) and \(P(X)=\prod_{3\le p\le X}(1-1/p)\) over
primes. Bonferroni through 63 terms gives a lower bound on the
actual survivor fraction \(S\) in a class. Each intersection uses
a different squarefree modulus \(d\le D'=X^{63}=2^{5292}\).
Fourier inversion of \(1_{d\mid N}\) gives the main term \(1/d\).
Each nonzero reduced frequency of denominator \(q\) has total
coefficient in absolute value at most
\(\sum_{k\le D'/q}1/(kq)\le1+\log D'\). The truncated main term
is within \((\sum_{3\le p\le X}1/p)^{63}/63!\) of \(P(X)\)
by applying Bonferroni to independent events of probabilities \(1/p\).
Thus once \(P(X)^{-1}<64\), the reciprocal-prime sum is below
\(\log64<5\), and

\[
 S\ \ge\ P(X)-5^{63}/63!-(1+\log D')E(D').
\]

The following elementary estimate gives enough slack for \(S>1/64\).
Put \(Y=2^{16}\) and \(A(t)=\sum_{p\le t}\log p/p\), including 2.
For integer \(n\), the central binomial coefficient gives
\(\theta(n)-\theta(\lceil n/2\rceil)\le n\log2\) for the sum
\(\theta\) of log primes. Iteration gives
\(\theta(n)\le(2n+\lceil\log_2 n\rceil)\log2\).
Rounding the floor terms of \(\log(n!)\) gives
\(n A(n)\le\log(n!)+\theta(n)\). Integration bounds the factorial
by \(n\log n-n+1+\log n\) in logs. Consequently
\(A(t)\le\log t+0.4\) throughout \(t\ge Y\).

The sieve through \(Y\) gives \(1/P(Y)<10\) by integer products and
\(A(Y)>9.5\) by rounding down \(\log_2(p^{32})\) and using
\(0.693<\log2<0.694\). Partial summation and the higher terms of
the log product give

\[
 \log\frac{P(Y)}{P(X)}
 \le \log(84/16)+\frac{\log Y+0.4-A(Y)}{\log Y}+\frac1Y .
\]

The last term follows by summing \(1/(n(n-1))\) over \(n>Y\).
The primary rational upper bound on \(1/P(X)\) is 63.037. The
independent check applies the binomial argument to **prime powers**
and uses exact small sums only through 1,024. It bounds the missing
higher powers by \(3/\sqrt X\), and gives \(S>0.01670366\).
Divide the preceding bound on \(\mu(A)\) by the survival lower bound
to obtain the two results. A prime always passes the sieve.

## Rarity, supply and cost

For fixed sign each covered tuple has at least \(2^{m-202}\) raw
inputs and more than \(2^{m-208}\) survivors. At the weight extremes
there are at least \(2^{\lfloor(m-2)/10\rfloor}\) raw inputs by
pairing free positions and putting one 1 in each pair, with the
remaining bits fixed to reach the specified weight.

The crude bound of \((m+1)^5(1+\mathrm{wt}(m))\) tuples gives a
probability below \(1.298\cdot10^{-6}\) of encountering any tuple
of mass below \(2^{-200}\) in \(2^{40}\) uniform raw draws. For a
sharper check each of the five unmasked statistics changes by at
most two when one internal bit flips. McDiarmid's inequality gives
a probability at most \(10e^{-169/2}\) outside the five intervals
of radius \(13\sqrt m\) around their means. Inside, there are at most
\(15(26\sqrt m+1)^5\) possible tuples. Multiplying the resulting
rare-event bound by \(2^{40}\) gives **less than \(2^{-64}\)**.
This argument applies to uniform proposals. Deliberate construction
can target rare tuples directly. Uniform selection by weight is
covered separately even at such rarity.

At a hypothetical 26.11 days per complete test, including the
successful proof, plus one independent replay, a 365.25-day T4-year
fits 12 tests. Proth uses the power with a Jacobi nonresidue. For
the minus sign a trace-zero Lucas certificate at \((N+1)/4\)
forces each divisor \(q\) to satisfy \(q=\pm1\bmod2^m\) by the
[order argument](binary_rank.py). Here \(k\le2^m-3\) in the
covered classes, so \(2^m-1>\sqrt N\). For prime \(N\), taking
the trace of a generator of the norm-one group in
\(\mathbb F_{N^2}\) supplies an eligible parameter in principle.
Parameter search and the speed of either test remain unmeasured.

For the six-feature draws the independent cap gives at most
**10.911%** success by a union bound over 12 tests, plus the
rare-event probability for uniform proposals. For the weight-only
draws the bound is **4.146%**. The bounds require no independence
between tests whose marginal distributions satisfy the hypotheses.
Even with optimally disjoint successes, 50% needs at least 55 or
145 tests respectively, costing over 4.00 or 10.43 T4-years with
one replay. This grants free screening, feature extraction, fitting,
witness search, retries and transfer.

For comparison, the heuristic \(e^\gamma 84/(2m)\) gives
\(4.50371\cdot10^{-7}\) per ordinary survivor. Under equal independent
odds that projects to 1,539,058 tests and about 110,020 T4-years
including one replay before overhead. The two refined ceilings are
20,188× and 7,672× this heuristic, rounded up. They give no measured
improvement. An \(m\)-bit multiplier occupies 20,762,051 bytes if
materialized. At 320 GB/s a year allows fewer than \(2^{39}\) such
writes. The \(2^{40}\) proposal calculation also covers a larger
streaming scenario. An affordable full 84-bit sieve for these inputs
has yet to be demonstrated.

## Reproduction

Run [python3 -B digit_sieve.py](digit_sieve.py) and
[python3 -B digit_check.py](digit_check.py). On the Apple M4 with
Python 3.14.6 the runs took 0.31 and 0.07 s wall, 0.28 and 0.05 s
CPU, 20.9 and 15.8 MiB peak RSS. Both use the standard library.

* All 8,192 swap assignments matched. The largest mean bound among
  the 32 random phase vectors was 0.835501 rounded up.
* All word counts satisfied the spacing estimate. On 48 reduced
  fractions the two Hölder comparisons were 6.5052 versus 6.7302
  and 21.7468 versus 21.7468.
* Exact progression trial division on 43,008 small inputs found
  4,073 primes. The Gram energy inequalities and direct versus
  Fourier-inverted sieve counts agreed on all 78 weight classes.
  The independent rational checks used separate logarithm, product
  and concentration bounds. No target input was expanded.
