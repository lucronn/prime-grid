# A cubic parity and three twists

## Protocol · 2026-12-16

Use the [ordinary TF28 population](eta.md) of 7,766,338
survivors with \(N=7\bmod24\). The prime-researcher agent
proposed the parity
\[
 U_N(c)=\#\{x\bmod N:\gcd(x^3-c,N)=1\}\pmod2.
\]
Try up to eight independent anchors \(a\) to get \(U_N(a)=1\).
Then at each of 20 fresh \(b\)'s require exactly two ones
on \(b,ab,a^2 b\). Stop at a failure. Predict anchor failure
about \(3^{-8}\) on primes and false passes at most \(3^{-20}\)
on composites, using no conjecture on the number of prime
factors. Include repeated factors and nonunit arguments.
Compare with early stopping in the triples. A failed anchor
search is a heuristic rejection. Price the expected and
worst-case number of queries with the [existing proof
budget](conic_divisor.md). Try sharing uniform random
integers of \(n+128\) bits across the mask. Charge randomness,
argument products, extraction, separate proof and replay
and all failed positions. Use union bounds where the
shared draws induce dependence.

For a possible scalar evaluator, work in the Eisenstein
integers. Over positive primitive \(N=x^2+3y^2\) try
counting pairs with nontrivial cubic residue symbol
\((c/(x+y\sqrt{-3}))_3\) modulo two. Require the factor
to be a unit. Compare to \(U_N(c)\), with the prediction
of an additional zero whenever a prime occurs to an
exponent divisible by three. Test also ordinary point
counts and the CM curve \(y^2=x^3-c\). At \(c=2\)
test whether the condition reduces to \(3\nmid y\).
With \(E(q)=\prod_{j\ge1}(1-q^j)\), try the parity
\[
 [q^{(N-7)/24}] E(q^3)E(q^4).
\]
Identify exactly when an imprimitive contribution changes
the answer. Check if the two Euler factors or a change
of variables leads to a scalar computation fast enough
for screening. Compare to the [earlier Euler series](eta.md).
Treat access to an answer through the prime factors or
a square-root-sized scan as diagnostic.

* For every odd \(3\le N<256\), enumerate the full
  residue sum for all \(c\bmod N\), compare direct unit
  counts to the product of local bits and the parity of
  the complete Jacobi sum. Include all nonunits. For
  \(N=7\bmod24\) through 8,191 check the cubic symbol
  directly in each finite field and by the norm
  representations for \(c=1,\ldots,16\). Exhaust
  one-round anchor/twist laws via ternary vectors of
  lengths one through six. Check early stopping and
  prime acceptance using direct residue triples for
  all eligible \(N<128\).
* Through \(N<2^{16}\) in the same class, compare
  ordinary and primitive counts for \(c=2\) with the
  Euler product and the factor-based bit. Verify
  failures at repeated factors. Include a deliberately
  constructed cube of a split prime in this class.
  Use no learned predictor or earlier confirmation block.
* Compare uniform, TF997, the original parity and the
  primitive version on the earlier deduplicated TF64
  controls with \(n=7,9,11\), \(1\le k\le64,\ k=1\bmod3\).
  Use the same 28 words of 192 bits at seed 20261216,
  common anchors and common challenge indices for the
  grid. Charge the factor-assisted implementation
  including factorization, V proof and independent U replay.
  Also report the exact probabilities, as a single
  seeded ranking run can miss a real prime. Require
  independent validation and an input-only evaluator to
  change the one-year estimate.

### Refinement before measurement

A word spanning two candidates at once makes their residues
nearly pairwise independent since distinct survivors are
coprime. Also price 28 shared words of \(2(n+28)+128\)
bits. Use the first eight for anchors, the last 20 for
challenges irrespective of the anchor index. Test whether
the number of calls on a composite has expectation at most
eight and the total fits \(8.25\) calls per position with
failure probability below 0.002. Use a bounded second
moment and charge the first prime separately. Budget the
worst case as well. Use the same joint discovery model as
the [signed binomial calculation](binomial_bounds.py)
and display the effect of its rate sensitivity.

For \(c=2\), separate the \(3\mid y\) branch explicitly.
Test \(E(q^3)E(q^4)=E(q)^7+q E(q^4)E(q^9)^3\) over the
binary field using independent product and norm counts.
As a possible shortcut test the mod-two degree-three
modular equation for \(\Delta=qE^{24}\) and
\(W=(E(q^3)/E(q)^3)^3\), namely \(W=1+\Delta W^4\).
Check whether extracting a coefficient from its lacunary
expansion in \(\Delta\) needs the original dense conversion.
Require an independent exact derivation for any identity
used at the target.

### Refinement after the first seeded grid

Both versions kept 18 of 19 primes. The first challenge
was zero modulo 127 after the fourth anchor succeeded.
Keep the original results. Add a third method using the
primitive bit and replacing a zero challenge by one, with
identical words. Its per-round composite pass probability
can increase by at most \(1/N\). Charge that increment
and the actual reduction work. Preserve the possibility
that all eight attempted anchors fail on a prime.

### Scalar extension before the norm calculations

For the modular change of variable test the proposed
series \(R=E(q^3)/E(q)^3=\sum_j r_j\Delta^j\) with
\(r_j=\binom{4j+1/3}{j}\bmod2\) using the 2-adic
binomial. Try all \(j<2^{12}\) supported on positions
\(1\bmod4\) as a lower bound on support, then prove
the rule for all lengths. Independently test the
coefficient section \( [q^{4j+1}] E(q)E(q^3) \)
suggested by the prime-researcher agent. At the
positive norm points test the integer version with
signs from the pentagonal number theorem.

## What the parity detects

For \(p^e\parallel N\) the number of units among the cubic
values, counting inputs with multiplicity, is
\(p^{e-1}(p-\#\{x\bmod p:x^3=c\})\). There are one, zero
or three roots. CRT therefore gives
\[
 U_N(c)=1
 \iff \text{every }p\mid N\text{ is }1\bmod3
       \text{ and } c\text{ is a nonzero noncube at each }p .
\]
The parity also equals that of the complete Jacobi sum,
since a nonzero sign counts as one modulo two. For primes
\(p>3\) and \(p\nmid c\) the negative of that sum is the
Frobenius trace of \(y^2=x^3-c\), by counting the two
possible ordinates, the zero ordinates and infinity. The
same parity is the **unit** status of the single product
\(\prod_{x\bmod N}(x^3-c)\). This last equality uses the
odd number of roots whenever there is any root locally.

At an anchor \(U_N(a)=1\), each distinct prime divisor
has a nonzero cubic character label for \(a\) in
\(\mathbb F_3\). For a fresh uniform unit \(b\), exactly one
of \(b,ab,a^2b\) has label zero at that prime. Its index is
uniform over the three choices and independent across primes
by CRT. If \(t\) is the number of distinct primes, the
three global bits contain exactly two ones iff all the
zero indices agree. This has probability \(3^{1-t}\).
Nonunit \(b\) gives three zeros. Two initial ones imply
the third answer is zero and two initial zeros imply
failure. Only a mixed pair needs the last query.

On the actual block, \(N=p^e\) is impossible for \(e>1\).
Even powers fail modulo 8. For odd \(e\), \((p^e+1)/(p+1)\)
is odd, forcing \(p\ge2^n-1\), already too large for
\(e\ge3\). Every composite has \(t\ge2\). Replacing a
zero challenge by one raises its one-round pass probability
by at most \(1/N\). For prime \(N\), every corrected challenge
passes with an anchor. The only random loss on a prime
comes from failing to find an anchor. Its exact one-draw
failure probability on uniform residues is \(1/3+2/(3N)\).

## A primitive representation for the bit

Let \(\omega=(-1+\sqrt{-3})/2\). The Eisenstein integers
are Euclidean. Each ideal of norm \(N\), odd and prime
to three, has exactly two opposite generators equal to
1 modulo 2. Indeed the six units map onto the three
nonzero elements of \(\mathbb F_4\). Those generators
have the form \(x+y\sqrt{-3}\) with integral \(x,y\).
Since \(N=7\bmod24\), necessarily \(x=2\bmod4\),
\(y\) odd and \(3\nmid x\). Neither coordinate vanishes.
Conjugate pairs correspond exactly to \(x,y>0\).
Primitivity means \(\gcd(x,y)=1\), or equivalently the
ideal has no rational prime divisor.

Set the answer to zero on \((c,N)>1\). For a unit \(c\)
count, modulo two, the primitive points with
\[
 \left(\frac{c}{x+y\sqrt{-3}}\right)_3\ne1 .
\]
The two conjugates give inverse symbols. An inert prime
divisor prevents a primitive point. At a split prime
power \(p^e\), choose one of the two orientations for the
entire power. If its label in one orientation is \(l_p\),
the total label is \(\sum_p\pm e l_p\bmod3\).
If one weight vanishes, flipping its orientation pairs
the nontrivial contributions after quotienting by global
conjugation. With one weight alone there are no such
contributions in that case. If every weight is nonzero,
the number of nontrivial pairs equals
\((2^t-(-1)^t)/3\) by the three-character filter and is
odd. Thus the primitive bit is \(U_N(c)\) times the
indicator that no prime exponent is divisible by three.
This only adds composite rejections on the target family.
The argument uses ideal factorizations as a proof. Finding
the points or a generator is itself work.

### The twist at two

Make the generator primary by a unit rotation so it is
congruent to \(\pm1\bmod3\). A sign alone suffices precisely
when \(3\mid y\). Since the unrotated generator is 1 modulo
2, cubic reciprocity with the inert prime 2 gives a nontrivial
symbol exactly when the rotation contains a nontrivial
power of \(\omega\), equivalently \(3\nmid y\).

Write \(N=24j+7\). For these points \(x=2|6u-1|\),
\(y=|6w-1|\), uniquely with integral \(u,w\). Thus
\(j=4P(u)+3P(w)\), \(P(t)=t(3t-1)/2\).
Euler's pentagonal theorem gives the **ordinary** parity
as \([q^j] E(q^3)E(q^4)\). Keeping also \(3\mid y\)
replaces the second factor in the count by the triangular
series \(E(q)^3\) in characteristic two. Since
\(E(q^4)=E(q)^4\), this gives the earlier \(E(q)^7\).
The \(3\mid y\) part is \(q E(q^4)E(q^9)^3\). Thus
\[
 E(q^3)E(q^4)=E(q)^7+q E(q^4)E(q^9)^3
 \quad\text{over }\mathbb F_2 .
\]

For ordinary points an inert prime must have even
exponent. At split \(p^e\), all allocations \(i,e-i\)
are possible. Sum the symbol values
\(\sum_{i=0}^e\omega^{(2i-e)l_p}\). This gives \(e+1\)
for a cube and the repeating sequence \(1,-1,0\)
for a noncube. The integer trace sum over all ideals
equals twice the trivial pairs minus the nontrivial pairs.
Consequently the ordinary parity is one iff all inert
primes and split cube primes have even exponent and each
split noncube exponent differs from 2 modulo 3.
At 175 the ordinary and primitive bits are 1 and 0.
At 1183 they are 0 and 1. At \(7^3\), the primitive bit
is 0 while the unit parity at two is 1.

There is an independent signed section. Let \(A_0,A_1\)
count ordinary positive points with \(3\mid y,3\nmid y\)
respectively. Then over the integers
\[
 [q^{4j+1}]E(q)E(q^3)=2A_0-A_1 .
\]
In the pentagonal expansion use odd \(U,V\) prime to
three with \(U^2+3V^2=4N\), signs \(\chi_{12}(UV)\),
where \(\chi_{12}(t)=(12/t)\) and take absolute values
of the coordinates. The two rotations of a point give
\((|x\pm3y|,|x\mp y|)\). To invert, choose relative
signs giving \(U=V\bmod4\), then divide
\((U+3V,U-V)\) by four. The resulting integral point
has absolute coordinates \(x,y\). The two forward
choices are distinct as \(xy\ne0\). Before taking absolute
values \(UV=1\bmod4\). When \(3\mid y\) both choices
survive with \(UV=1\bmod3\). Otherwise one survives
with \(UV=-1\bmod3\). This proves the integer identity.

### Changing to the modular parameter

Over \(\mathbb F_2\), \(\Delta=qE(q)^{24}\) is the series
of positive odd squares by the triangular identity.
The product \(\Delta(q)\Delta(q^3)\) counts
\(x^2+3y^2\) with both coordinates positive odd.
Choose the sign of \(y\) so \(x+y=0\bmod4\). The map
\((x,y)\mapsto((x+3y)/2,(x-y)/2)\) preserves the form,
oddness and the sign convention up to simultaneous
negation. It is an involution. Fixed classes have
\(x=3y\) or \(x=-y\), hence
\[
 \Delta(q)\Delta(q^3)=\Delta(q)^4+\Delta(q^3)^4 .
\]
Cancel \(q^4\), take the eighth root and divide by
\(E^{12}\). For \(R=E(q^3)/E(q)^3\), this is
\(W=1+\Delta W^4\) with \(W=R^3\).

Although \(W=\sum_{i\ge0}\Delta^{(4^i-1)/3}\) is
lacunary, the conversion needed here is \(R\). With
\(u=W-1\), substitute \(\Delta=u/(1+u)^4\) in the
coefficient residue. The logarithmic differential becomes
\(du/u\) in characteristic two. Equivalently lift the
substitution to the 2-adics and reduce, since the extra
derivative term is divisible by four. This gives
\[
 R=\sum_{i\ge0}\binom{4i+1/3}{i}\Delta^i
 \pmod2 .
\]
Lucas' parity condition uses the low binary digits of
\(4i+1/3\). The 2-adic digits of \(1/3\) are one at
position zero and all odd positions. For \(i\) supported
on positions \(1\bmod4\), the extra bits of \(4i\) occur
at \(3\bmod4\), generating carries into empty even
positions and leaving the selected bits set. All such
coefficients are one. Even below \(2^{n-6}\), within
the required degree range, this gives at least
\(2^{83048200}\) terms. An explicit listing for the
conversion \(E^7 R\) is infeasible. Cancellations in
one requested coefficient or another scalar algorithm
remain open.


### Cost refinement after the eight-anchor calculation

The 8.25-call cap gave a conditional probability above
68% but needs a parity routine under about 0.32 seconds
per call with full replay. Try one anchor and 20 challenges
to increase the time allowance. Use \(4(n+28)+128\) bits
for that single anchor and \(2(n+28)+128\) bits for each
challenge, with the zero correction. Use the first four
joint prime moments and four-way CRT uniformity to account
for every possible retained prime. Require a moment-based
success bound above 50% with a deterministic stop at
three calls per position on average across the mask,
and include exhaustion risk. Optimize the two-query
short circuit before using a moment bound. Test the
sensitivity to common rate uncertainty as above. This
alternative is a theoretical cost calculation.

## Randomness, power and compute

The following is a price for a **missing input-only parity
routine**. It assumes the accuracy just proved on all
arguments and a uniform time limit per call, including
composite failures. The implementations here use the
factorization, enumerate all residues, or count norm
points. None reaches that time limit at the target size.

Write \(S=7766338,\ n=332192807\) and \(\epsilon=2^{-128}\).
The candidates are pairwise coprime because any shared
prime would exceed \(2^{28}\) and divide the difference
of their multipliers. Use fresh uniform integers shared
across the mask, with fixed word indices for the anchors
and the 20 challenges. A word of \(h(n+28)+128\) bits
is within \(\epsilon\) in total variation of independent
uniform residues on any \(h\) of the candidates, by CRT
and counting preimages. With \(w\) words the error is at
most \(w\epsilon\) for these joint laws. The shorter
\(n+128\)-bit option gives just a marginal bound of
\(2^{-100}\) per word and costs 1,162,675,276 bytes.
It suffices for a worst-case call limit and a union
bound using that larger error. Use the long schedules
below for the probability and time calculations.

**Eight anchors.** Use 28 words with \(h=2\), consuming
2,325,350,300 bytes with each word padded to whole bytes.
Given a first prime its failure probability is at most
\((1/3+\epsilon)^8+28\epsilon<0.000152416\).
A union bound puts the chance of any false pass below
\(S((1/3+\epsilon)^{20}+28\epsilon)<0.002227365\).
The per-composite bound allows 1 in 3 on each round
even with exactly two distinct primes. Sharing challenges
between positions requires no independence for this step.

For a composite with two split primes and an eligible
primitive exponent pattern, the anchor probability is
at least \(\alpha=(2/3)^2(1-2^{-28})^2\). The expected
call count under exact uniformity is at most
\(1/\alpha+3/(1-1/3-\epsilon)<8\). If an anchor is
impossible the cost is exactly eight. With three or
more distinct primes, conditional on finding an anchor
its truncated geometric index has decreasing probabilities,
hence mean at most 4.5. The expected challenge cost is
at most \(3/(1-1/9-\epsilon)<3.5\). Thus every composite
costs at most eight calls in expectation.

**One anchor.** Use one four-modulus word and 20 two-modulus
words, totaling 1,827,060,934 bytes. On a prime the
retention probability is \((2/3)(1-1/N)\) under uniformity.
For \(t\ge2\) split primes a challenge needs the third
query with probability at most
\(2((2/3)^t-(1/3)^t)+\epsilon\le2/3+\epsilon\).
Indeed a specified bit is one with unit-conditional
probability \((2/3)^t\), and both initial bits are
one with probability \((1/3)^t\). The correction of
a zero adds at most \(1/N\). Thus a composite costs
at most \(1+(4/9)(8/3+\epsilon)/(2/3-\epsilon)<2.778\)
calls in expectation. The cheaper schedule trades a
lower modeled chance for a higher allowable cost per call.

**Total cost tails.** For each composite let \(X_i\) be
the call count if screened, even if a previous candidate
would stop the search. With maximum \(M\), ideal mean
upper bound \(u\) and \(\tau=w\epsilon\), set
\(\mu=u+M\tau\). A bounded variable has variance at most
\(\mu(M-\mu)\) here since \(\mu<M/2\). For two positions
the covariance is at most \(3M^2\tau\), by the joint
second moment and the two marginal means. Hence the
total variance is bounded by
\[
 V=S\mu(M-\mu)+3S^2M^2\tau .
\]
At a limit \(CS\) allow \(M\) more calls for the first
retained prime. Under the one-anchor rule all earlier
primes that miss cost one call each. For that rule
pad the sum by a deterministic one for every prime,
each below the mean bound used for a position. Under
eight anchors charge missing the first prime as failure.
Cantelli gives probability at most
\(V/(V+(S(C-\mu)-M)^2)\) for cost exhaustion on the
remaining cases. For \((M,C)=(68,8.25)\) and \((61,3)\)
the respective bounds are 0.000987976 and 0.000421544.
Test the first pass and charge any composite pass as
a failure of the search budget. Primality always requires
a deterministic proof.

**Prime supply assumption.** Use the [TF28 moment prices](binomial_bounds.py)
with \(p_-=1.7810724\cdot28/(n+28)\) and
\(p_+=1.7810724\cdot28/n\). The \(j\)-th binomial moment
is assumed between \(\binom Sj p_-^j(1-\delta_j)\) and
\(\binom Sj p_+^j\), with \(\delta_1=0\) and
\(\delta_j=j^2/(2(2^{28}-j))\) for \(j>1\). Use the
first 20 moments for the original population, giving
0.68836144 before random losses. For a single anchor
use four moments of **retained** prime positions,
multiplying the lower odd terms by
\((2/3-\epsilon)^j-\epsilon\) and the upper even terms
by \((2/3)^j+\epsilon\) by four-way CRT. This gives
0.53825389 before composite and time risks. Errors
and modeled probabilities are conditional on the
same previously unsearched supply.

| Anchors | Charged call cap | Conditional discovery lower estimate | Seconds/call with full replay | Seconds/call with trace check |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 64,072,288 | 68.4993% | 0.32067 | 0.34668 |
| 1 | 23,299,014 | 53.5604% | 0.88186 | 0.95339 |

These allowances reserve 76 days for setup, generating the
mask and random words, staging, candidate extraction,
interruptions and retries. Charge 25.72159 T4-days for
one full proof and either the same for full reproduction
or 6.43171 for the [independent trace check](conic_divisor.md).
The T4 rate 6.6899224 ms per product is a historical
surrogate. Reserving three such products per call for
word reduction and challenge arithmetic leaves 0.30060
or 0.86179 seconds per parity with full reproduction.
At twice that product cost the respective limits are
0.21116 and 0.65095 seconds. Any additional I/O, reductions
and factor checks must fit the same allowance. Without
a cost-tail assumption the 528,110,984-call eight-anchor
limit permits just 0.03890 seconds per call with full replay.

For a separate independent-rate sensitivity, give equal
weight to a common rate shift by either sign of a fraction
of \(p_-\). For 25%, 50% and 100% shifts the eight-anchor
population probabilities before the 0.003368 error allowance
are 67.50%, 63.39% and 45.14%. The single-anchor estimates
after charging the 0.002649 risk are about 52.90%, 50.25%
and 39.17%, using independent thinning in this sensitivity
scenario. The four-moment bound above only needs four-way
uniformity. There is no demonstrated target runtime.

## Reproduction and observations

~~~sh
/usr/bin/time -l nice -n 15 python3 -B cubic_unit.py
/usr/bin/time -l nice -n 15 python3 -B cubic_norm.py
/usr/bin/time -l nice -n 15 python3 -B cubic_price.py
~~~

[Direct checks](cubic_unit.py) covered 16,383 complete
residue sums with 3,153 nonunits, 6,024 elliptic traces,
22,428 direct triples and 1,092 ternary cases. The
[representation checks](cubic_norm.py) covered 5,472 twists,
4,370 conjugate pairs, 2,731 ordinary coefficients and
4,096 terms of the modular equation and conversion. The
ordinary, primitive and unit bits at two gave 953, 908 and
913 ones. The first two differed on 127 inputs. The modular
conversion gave 275 nonzero weights through index 4,095.

On 25 unique TF64 survivors the first two screens each
used 1,021 queries and 597 modular challenge products,
with four anchor failures. Both retained 18 of 19 primes
and zero composites. At 127 the first three anchors
were cubes, the fourth was a noncube and the first
challenge was zero. The adjusted version used 1,074
queries and 631 products, retaining all 19 primes with
one correction. TF997 retained the same 19. All three
had 1.31579× yield versus uniform with respective recall
94.74%, 94.74% and 100%. Through V proof and U replay,
uniform, TF997, original, primitive and adjusted cost
0.217, 0.210, 0.691, 0.750 and 0.753 ms. The cubic
timings include explicit factorization. This reused
diagnostic grid cannot measure target-scale enrichment.
[Cost and risk calculation](cubic_price.py).






