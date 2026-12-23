# Jacobi signs along a short conic orbit

## Protocol · 2026-12-16

The [cycle counts](conic_sign.md) distinguish primes.
Try observing the same distinction with a cheap random
segment of the orbit. For a uniform seed \(t\bmod N\)
form \((r_j,s_j)=B^j(t,1)\), with
\(B=\left(\begin{smallmatrix}3&1\\3&3\end{smallmatrix}\right)\).
Take \(Y_j=(r_j s_j/N)\), the Jacobi sign of the
projective coordinate including zero on a nonunit.
A zero triggers a gcd check. Normalize the two linear
forms before evaluation where useful. Try 8 consecutive
observations and independently seeded repetitions.
Also price 24 consecutive signs and longer segments
if a bound or algorithm scales. Compare to one random
gcd per observed linear form. Use one common seed
within each segment and independent seeds between
repetitions and candidates.

* Test whether a statistic of the signs, including
  arbitrary patterns or adaptive stopping based only
  on earlier signs, gives even 10× lift at 75% recall.
  The actual first-hit search needs several hundred
  thousand times the screened yield. Bound the optimal
  discrimination before attempting any classifier.
  Treat tests using the numerical seed, the whole
  modulus as a label, and other features as separate
  from the sign transcript. Preserve all held-out sets.
* Find exact collision conditions among zeros and poles
  via the entries of \(B^i\). Use Weil bounds for
  products of distinct linear factors and Parseval
  for the full joint distribution. Account for the
  conditional distribution given no zeros, prime powers,
  the squarefree kernel, and primes dividing determinants.
  Compare a per-input guarantee to an aggregate bound
  on the [actual TF28 mask](eta.md). A prime above the
  sieve limit divides at most one candidate in the
  entire block. Charge its reciprocal once in a bound
  for both accidental gcd hits and squared biases.
  Include repeated probes, correlations, and the
  distinction between removing rare composites and
  actually retaining the prime.
* At all odd \(5\le N<256\) coprime to six, enumerate
  all seeds and the first eight signs. Compare the
  direct frequencies with independently combined CRT
  distributions including zeros, collisions and
  repeated factors. Compare every product moment of
  the conditional sign law to its character sum or
  exact CRT formula. On the existing 25 TF64 survivors
  use the first eight signs and exact seed frequencies
  for an oracle likelihood-ratio upper bound, weighting
  moduli uniformly within each class. Report zero rates,
  optimal lift at 75% recall, and cost of generation
  versus the standard V proof and U replay. Retain the
  costs of any full enumeration as diagnostic work.
* Require a sign advantage after charging random words,
  gcd checks, symbol evaluations, all discarded inputs,
  proof and replay. Use the [short trace certificate](conic_divisor.md)
  scenario alongside full reproduction. Retire the
  short-sign approach if even optimal decoding misses
  the first lift threshold. Avoid any target-size sweep.

### Refinement before counting

The involution \(t\mapsto1/(3t)\) flips all signs
on the domain without zeros. Projective Weil bounds on
even products suggest a 24-sign obstruction if every
squarefree kernel exceeds \(2^{31}\). Check the one
possible type of exception \(N=p y^2\), for
\(2^{28}<p\le2^{31}\), \(p=7\bmod24\). Use a small
segmented sieve on just this progression, derive the
only possible \(k=2^{-332192807}\bmod p\), require
\(k\le2^{28},\ k=1\bmod3\) and compare the Legendre
symbols of \(p\) and \(N\) at all primes 5 through 257
with no zeros. Verify aggregate prime counts and sums
by a separate method. Independently verify modular
powers, count any unresolved positions as exceptions
and require lift below ten including those exceptions.
This only scans small potential kernels. No TF28
candidate regeneration, full-size products or GPU work.

Independently test the determinant identity for two
points on the orbit, the all-sign flip and reversal,
and the resulting limits of bracket and cross-ratio
observations. Extend to 31 signs on explicitly stated
kernel ranges and to repeated eight-sign segments.
For exact toy likelihood ranking compare with a version
granting perfect classification at every zero and with
an independent random gcd per nonconstant coordinate.
Measure single draws with a fixed seed in addition to
the exact all-seed diagnostics.

### Extension after the small-kernel census

No possible kernel survived through \(2^{31}\). For
24 signs, use this for an unconditional lift bound
at 75% recall. For a stronger end-to-end test, ask
whether **any** rule using just the transcripts of
all survivors, with uniform random order and up to
15 proof attempts, reaches 50% discovery under the
earlier expected prime count. Use a swap of one
prime and one composite to bound adaptive selection
even with a ranking learned from the transcript
histogram itself. Test the inequality exhaustively
on small synthetic distributions and by direct
likelihood optimization on the earlier grid.

An extension to \(T=3\cdot2^{31}\) is enough if
fewer than \(2^{22}\) positions have kernels in
\((2^{31},T]\). Minimize CPU with a prespecified
one-sided audit. Sample *integers* in that interval
congruent to 7 modulo 24. For each of 16 independent
blocks draw uniform \(a,b\bmod q,\ q=2^{31}-1\)
with system randomness. Map the 4,096 field samples
\(aj+b,\ 0\le j<4096\) to zero-based slots by
multiplying the reduced residue by the slot count,
dividing by \(q\), then flooring. Check the same
necessary conditions through 257 and reject trial
integers divisible by one of these primes. Record
all draws for exact replay. If every block misses,
bound the chance of overlooking at least \(2^{22}\)
exceptions via pairwise independence and the one-sided
variance inequality. Require audit error below
\(2^{-96}\). Treat a hit as inconclusive. This
statistical extension is separate from the exhaustive
75% recall result. Price independent seed draws,
including a bandwidth sensitivity, and run no
additional prime sweep.

## A lower bound on every squarefree kernel

Write \(N=d y^2\), \(d\) squarefree. The [TF28
supply](eta.md) has \(S=7,766,338\) ordinary positions
\(N=2^n k-1,\ n=332192807,\ 1\le k\le B=2^{28}\),
with \(k=1\bmod3\). Thus \(N=7\bmod24\). Every
prime divisor exceeds \(B\). Since \(y^2=1\bmod24\),
\(d=7\bmod24\), in particular \(d\ne1\). If
\(d\le2^{31}\) it is a single prime \(p\).
There is at most one possible multiplier, the least
positive residue of \(2^{-n}\bmod p\). For every
prime \(5\le q\le257\) one must have
\[
 (p/q)=((2^n k-1)/q)\ne0.
\]

The [progression sieve](conic_kernel.c) visits only
\(p=24i+7\). For a prime \(q\ge5\) the forbidden
index is \(((7q\bmod24)q-7)/24\bmod q\) since
\(q^2=1\bmod24\). Every composite has a divisor
through 46,340. All entries are larger than this
limit, so marking never removes a prime. The census
checked each inverse by ordinary forward powering
and each small symbol table by Euler's criterion.

* There are 11,309,120 primes in the prescribed interval
  and class, with sum 13,504,224,472,032,416. An
  [independent quotient sieve](conic_kernel_check.c)
  by the prime-researcher agent produced both totals,
  with direct verification at 262 smaller endpoints
  in all eight classes.
* Of 3,416,956 indices in range, 1,139,082 have the
  required class modulo three. Symbols through 5, 31,
  59 and 101 leave 455,815, 1,020, 10 and one.
  At 103 the count is **zero**. Thus **every TF28
  kernel exceeds \(2^{31}\)**. This conclusion uses
  finite arithmetic and no prediction of unknown labels.

### One-sided audit of a larger interval

The additional range through \(T=3\cdot2^{31}\)
has \(M=178956970\) integer slots. Distinct positions
have disjoint prime supports, since a common odd prime
would divide a nonzero multiplier difference below
\(B\). If at least \(2^{22}\) positions have kernels
in this range, at least that many slots must pass
the necessary tests. Include composite trial integers
as potential hits, which can only increase this count.

The [recorded audit](conic_orbit_bounds.py) used two
independent draws by `secrets.randbelow(2**31-1)`
per block, including zero. Since \(q=2^{31}-1=12M+7\)
is prime, two distinct indices give an invertible map
of the two field coefficients to their two samples.
Each slot gets at least 12 preimages of the scaling
map. The block hit count thus has mean
\(\mu\ge4096\cdot12\cdot2^{22}/q>96\) under the
exception hypothesis and variance at most \(\mu\)
by pairwise independence. Cantelli bounds its chance
of zero by \(1/(1+\mu)\).

Of 65,536 draws, 1,540 met the multiplier conditions
and zero passed all symbols. Under the specified
draw model, the chance of certifying fewer than
\(2^{22}\) exceptions when there are at least that
many is below \(97^{-16}<2^{-105.59}\). This is
a one-sided error bound over the original audit
randomness. Replaying the recorded coefficients
checks the computation. Only the 24-sign global
selection result below uses this statistical extension.

## Exact sign laws

Let \(B_0=\left(\begin{smallmatrix}3&1\\3&3\end{smallmatrix}\right)\)
denote the orbit matrix, reserving \(B\) for the sieve.
Write \(B_0^j/6^{\lfloor j/2\rfloor}
=\left(\begin{smallmatrix}a_j&b_j\\3b_j&a_j\end{smallmatrix}\right)\).
The scalar drops out of the product sign. Each row
defines a projective zero. Two rows at distance
\(h>0\) coincide modulo \(p\nmid6\) exactly when
the corresponding entry of the reduced matrix vanishes,
so some collision occurs iff \(p\mid a_h b_h\).
For \(1\le h\le30\), \(0<b_h<a_h\le240594153<B\).
Thus for \(m\le31\) there are \(2m\) distinct projective
zeros, including infinity from the initial second
coordinate. The probability of a zero-free word is
\[
 z_N=\prod_{p\mid N}(1-(2m-1)/p).
\]
The conditional CRT components are independent. A
zero directly tests two gcds. Counting all zeros as
perfect information favors the screen.

On this domain \(t\mapsto1/(3t)\) commutes projectively
with the matrix and multiplies each coordinate product
by \(3/(3t)^2\). Thus all signs flip because
\((3/N)=-1\). Every odd product moment vanishes.
Reversing the segment with the involution
\([r:s]\mapsto[-r:s]\) at the last point reverses
the signs in time and multiplies them by \((-1/N)\).

For a nonempty mask of \(i\) indices the product is
the character of a homogeneous binary form with
\(2i\) simple zeros. The double cover of the projective
line has genus \(i-1\) by Riemann-Hurwitz. Counting
points over each base point gives the projective
character sum as the deviation from \(p+1\).
Hasse-Weil bounds its absolute value by
\((2i-2)\sqrt p\). The remaining \(2(m-i)\) excluded
points cost at most one each. At odd exponent the
conditional absolute moment is at most
\[
 W_{m,i}(p)=\frac{(2i-2)\sqrt p+2(m-i)}{p+1-2m}.
\]
Even exponents contribute one. These bounds decrease
in \(p\). For \(d>L\) every even nonempty moment has
magnitude at most
\(u_i=\max(W_{m,i}(L),W_{m,i}(B)^2)\), according
as the kernel has one or several primes. The calculator
rounds square roots **up** only after substituting
the lower endpoints.

Let \(Q_N\) be the conditional word law and \(U\)
uniform on the binary cube. Walsh inversion and
Parseval give
\[
 \|Q_N/U-1\|_\infty\le\sum_{i>0,\ i\ {\rm even}}
 \binom mi u_i,\qquad
 \chi^2(Q_N,U)=\mathbb E_U[(Q_N/U-1)^2]\le
 c=\sum_{i>0,\ i\ {\rm even}}\binom mi u_i^2.
\]
At the exhaustive cutoff the respective bounds for
eight signs are 0.016617 and \(2.621\cdot10^{-6}\).
For 24 signs \(c<1.98447\), improving to 0.66148
on the audited range \(d>T\). For 31 signs the first
cutoff gives a vacuous bound, but \(d\ge2^{56}\)
gives \(c<0.012916\). On a prime use just \(W\) at
\(2^{256}\), far below the actual size. Even through
400,000 independent short segments the resulting
prime transcript differs from uniform by less than
\(2^{-90}\) in total variation, including its zero
risk. This follows from Cauchy-Schwarz and
\((1+c)^r-1\) for \(r\) independent segments.

### Zero events and fixed rules

Write \(\rho_N=\sum_{p\mid N}1/p\). Distinct supports
and the [partial summation bound](probe.md) on prime
powers from \(2^{28}\) to \(2^{50}\) give
\[
 \sum_N\rho_N\le
 \log(50/28)+\frac{1.41}{28\log2}
 +\frac{S(n+28)}{50\cdot2^{50}}<0.70.
\]
The final term counts larger factors by total input
bit length. The expected number of positions hitting
any zero in one eight-sign draw is below 10.5 on
the whole block. Fifteen independent uniform gcds
have the same union bound. For any set of \(H\)
positions, Jensen's inequality and
\(\log(1-x)\ge-x/(1-x)\) yield
\[
 H^{-1}\sum z_N^r\ge
 \exp\left(-\frac{0.70r(2m-1)}{H(1-(2m-1)/B)}\right).
\]

Take any common randomized acceptance rule on a
zero-free transcript with uniform acceptance \(a\).
The expectation under any conditional candidate law
is at least \(a-\sqrt{a(1-a)c_r}\), by Cauchy-Schwarz,
where \(c_r=(1+c)^r-1\). A rule keeping 75% of primes
has \(a\ge0.75-2^{-90}\) even with perfect zero
information. Any rule of higher recall can be thinned
uniformly to 75% at the same precision. Apply the
bound over the entire block, using \(H\ge7700000\)
conservatively. It also bounds the false-positive
rate over the composites alone whenever there are
at least that many composites.

| Signs per seed | Independent seeds | Selection fraction above | Lift below |
| ---: | ---: | ---: | ---: |
| 8 | 1 | 0.748998 | 1.00134× |
| 8 | 400,000 | 0.085777 | 8.744× |
| 24 | 1 | 0.138999 | 5.396× |

These are finite upper bounds on expected yield
relative to uniform selection, interpreted as the
ratio of class-weighted selection probabilities.
The uniform-seed condition is essential.

## Can ranking the full pool help?

Give a selector all transcripts, even for queries it
would skip, plus independent random tie breaking. Use
a uniform shuffle with no candidate identifiers. The
selector can learn a score from the entire histogram.
On the path of all failed proof attempts, write \(f_i\)
for its conditional probability of trying position
\(i\). For \(b\) attempts, \(0\le f_i\le1\) and
\(\sum f_i\le b\). First success occurs precisely
when this path includes a prime. This covers adaptive
stopping and pass/fail feedback up to that success.
It requires independent fresh seeds and excludes
numeric seeds, raw moduli, factors or timing data as
additional ranking features. Uniform shuffling makes
the rule permutation-equivariant after averaging.

Fix the actual labels. Replace the transcript of one
prime \(P\) by uniform \(U\), at the stated TV cost.
Condition on which composites have zero-free transcripts,
using \(h\) of the eligible ones with laws \(Q_i\)
and chi-square bounds \(c_r\). For any such composite
put \(L_i=Q_i/U\). Reweighting the joint law by
\(L_i(Y_P)\) gives \(P\) and \(i\) identical independent
laws. By symmetry
\[
 \mathbb E[f_P L_i(Y_P)]=\mathbb E[f_i L_i(Y_P)].
\]
Average over the \(h\) available swaps. For
\(\alpha=\mathbb E f_P\), the left side is bounded
below by covariance with the mean density. On the
right use \(\sum f_i^2\le b\) and Cauchy-Schwarz.
Consequently
\[
 \alpha-\sqrt{\alpha(1-\alpha)c_r}
 \le \sqrt{b(1+c_r)/h}.
\]
For a single eight-sign segment the pointwise bound
\(\delta\) gives the stronger
\(\alpha\le(b/h)(1+\delta)/(1-\delta)\).
The [calculator](conic_orbit_bounds.py) checked all
400 two-point, three-position synthetic controls
and the prime-researcher agent independently reviewed
the swap and audit arguments.

### Probability through a one-year budget

Grant **15 attempts**. At the [historical rate](conic_divisor.md)
15 ordinary V tests alone exceed a T4-year. For at
most 1,000 primes and even after removing the audited
exceptions where needed, the mean number of eligible
zero-free composites exceeds 3.5 million in the rows
below. Their flags are independent. Variance at most
\(S/4\) gives \(h\ge3\) million except with probability
below \(10^{-5}\). Solve the displayed inequality on
its increasing branch. Union bound over the primes.
Above 1,000 primes the same linear upper bound holds
trivially since it already exceeds one. For the
pointwise calculation use 500,000 primes instead,
\(h\ge7200000\) and variance at most the expected
number of zero flags, below 10.5. The corresponding
shortfall probability is below \(2.39\cdot10^{-9}\).

Use only the [modeled upper mean](eta.md)
\(S\cdot1.7810724\cdot28/n\), about 1.166 primes.
No label independence is needed. The last column is
a ceiling on the modeled chance of any success.

| Signs | Segments | Cap per prime given enough comparisons | Success below |
| ---: | ---: | ---: | ---: |
| 8 | 1 | 0.000002154 | 0.000252% |
| 8 | 22,050 | 0.062 | 7.230% |
| 8 | 190,000 | 0.41 | 47.804% |
| 24 | 1 | 0.41 | 47.804% |

Only the final row uses the one-sided audit. The
model requires the stated mean and proof speed.
Different input features or substantially faster
proofs require their own analysis.

One packed uniform seed needs up to 41,524,105 bytes,
322.49 TB over all positions for one round at full
width. The illustrative 320 GB/s model with one full
seed write allows 20,387 rounds under full replay or
22,041 under the short certificate. Even minimum
width, one write per draw still fits below 22,050.
This sensitivity omits random generation, rejection
sampling, arithmetic, comparison and staging costs
to favor the proposed screen. The mathematical bound
at 190,000 applies also to streamed seeds. With the
76-day reserve, one 25.72-day proof and a 6.43-day
independent check, the entire 2.86018-second allowance
would permit 0.35752 seconds per sign at eight and
0.11917 at 24. Full replay gives 0.33069 and 0.11023.
The yield obstruction holds even for free symbols.

## Correlating points by their determinants

For \(v=(t,1)\), the unnormalized upper-right entry
\(b'_h=6^{\lfloor h/2\rfloor}b_h\) gives
\[
 \det(B_0^i v,B_0^j v)
 =6^i b'_{j-i}(3t^2-1),\qquad i<j.
\]
All pairwise determinant signs therefore supply at
most one new bit after the known constants. Cross-ratios
cancel even this bit whenever defined. Nonunits give
ordinary gcd checks. For \(\chi_p=(3/p)\), there are
\(1+\chi_p\) roots of \(3t^2-1\) and the Legendre
sum is \(-\chi_p\), by counting a split hyperbola.
The conditional mean on the nonzero domain is
\[
 \prod_{\substack{p^e\parallel N\\e\ {\rm odd}}}
 \frac{-\chi_p}{p-1-\chi_p}.
\]
Its absolute value is at most \(1/(B-2)\).
This is a marginal bound on the bracket table alone.
Combining this bit with other signs requires new joint
moments. The independent agent supplied the determinant
and reciprocal-seed identities.

## Reproduction and measurements

~~~sh
clang -O3 -std=c11 -Wall -Wextra -Werror conic_kernel.c -o /tmp/prime-conic-kernel-332192807
nice -n 15 /tmp/prime-conic-kernel-332192807
clang -O3 -std=c11 -Wall -Wextra -Werror conic_kernel_check.c -o /tmp/conic-kernel-check-332192807
nice -n 15 /tmp/conic-kernel-check-332192807
nice -n 15 python3 -B conic_orbit_bounds.py
nice -n 15 python3 -B conic_orbit.py
~~~

The [literal controls](conic_orbit.py) covered 84
rings, 10,836 seeds, 5,386 zero events, 52 colliding
prime-power components, 26 empty conditional domains
and 303,408 bracket identities. All 21,504 numerator
comparisons against CRT and all 15,045 eligible local
Weil checks agreed. Conditional moments are the
numerators divided by the number of zero-free seeds
where that is nonzero. All 5,450 such seeds matched
the inverse and reversal identities.

On the reused 25 TF64 survivors, 19 prime, the exact
laws covered 899,815 seeds with equal modulus weighting
within each class. The probability of any zero was
0.85687% on primes and 19.52542% on composites. The
orbit gcd rejected 19.48039% of composites, versus
18.57928% for 15 independent uniform gcds. A zero
modulo the whole input gives no proper factor. Each
independent gcd avoids a proper hit with probability
\((\varphi(N)+1)/N\).

Rank exact word probabilities by prime/composite
likelihood, randomizing on the boundary to keep
exactly 75% of the prime mass. This uses the labels
as an oracle and deliberately favors the screen.

| Observations | Composite pass rate | Lift |
| --- | ---: | ---: |
| Eight signs including zeros | 58.17036% | 1.05692× |
| Signs and proper gcd hits | 57.75448% | 1.05841× |
| Perfect classification on every zero | 57.72185% | 1.05853× |
| Any proper hit among 15 random gcds | 61.06554% | 1.04667× |

Enumeration and sorting took 0.09444 and 0.00938 s
respectively. For seed 20261216, discard only proper
factors, then run V and U on the retained positions.
Uniform, TF997, eight signs, 15 gcds, 24 signs and
47 gcds used 25, 19, 25, 25, 22 and 22 tests.
All kept all 19 primes. Including generation and
proof replay they cost 0.102, 0.196, 0.278, 0.158,
0.553 and 0.271 ms. Single-draw timings and accidental
factor counts are descriptive. The exact laws and
analytic bounds determine the decision to retire
these short random segments.

Apple M4, clang 21, Python 3.14.6 and NumPy 2.5.1.
The four final runs in order used 2.12, 0.04, 0.32
and 0.42 CPU seconds, 2.20, 0.05, 0.36 and 0.45 s
wall and at most 40.2 MiB peak RSS. An initial bound
run used another 0.35 CPU seconds. Its loose exponential
upper bound for a single segment failed to certify
the last row. Using the single-segment value directly
resolved this without another sample. No GPU or
Colab work.





