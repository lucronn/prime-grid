# A random signed coefficient as a compositeness probe

## Protocol · 2026-12-16

On the [single-witness TF28 block](eta.md), test
\[
 B_N(r)=(-1)^r\binom{N-1}{r}\pmod N .
\]
Every prime gives one for every \(0\le r<N\).
Try rejecting nearly all composites with four independent
indices shared by the entire block. This uses an ordinary
integer coefficient at the candidate modulus. The earlier
[subset projector](subset.md) evaluated coefficients in
a group algebra over the binary field.

### Hypotheses to test

* For any \(p^a\parallel N,\ q=N/p^a\), prove or
  refute \(B_N(r)=B_q(\lfloor r/p^a\rfloor)\bmod p\),
  with the signed binomial on the right taken over
  the integers before reduction modulo \(p\). Handle
  prime powers on the screened family explicitly.
* For successful indices \(j,j+h\) of the reduced
  problem, multiply the recurrence through \(h\) steps
  without cancelling any nonunit. For \(h<p\), try to
  bound the possible residues of \(j\bmod p\) by
  \(h-1\) using the leading coefficient of a polynomial
  difference. Charge adjacent gaps at weights
  \(\max(0,1-h/H)\) with \(H=740\).
* Test a common power-of-two range for \(r\) through
  \(R-1,\ R=2^{166096446}\), using the smallest exact
  prime-power component of each composite. Include the
  last partial block. Require a per-composite bound
  below 0.0021 and a union bound below 0.0002 for any
  false pass on the actual mask after four queries.
  Also test three or four shorter prefixes when a
  smaller factor is known to exist. State exactly
  which guarantees use sampling and which use the
  fixed candidate population. Charge entropy, retries,
  full proof and replay, including correlations across
  candidates. Quantify a viable time per probe with
  early exit. Charge every retained candidate if the
  method needs to find the first passing index.
* As a possible shared evaluator use
  \(\prod_{j=1}^r(1-N/j)\) and the fact that
  \(N=k2^n-1\). Separate denominator issues at prime
  factors of \(N\). Check fixed argument reductions
  using doubling, reflection, truncated products or
  the coefficient sum of \((1-X)^{N-1}\) over a short
  cyclic quotient. Price any use of \(r!\bmod N\).
  An evaluator requiring a factorial gcd past
  \(\sqrt N\) already has the answer. A modular filter
  which presupposes the hidden factors is a diagnostic.
  Seek a method that works at the failed inputs too.

### Controls

Verify every coefficient for odd \(3\le N<512\) by
an exact Pascal row and an independent modular formula.
Include prime powers and repeated factors. Check the
gap counts on all prefixes, bounding the roots directly
for \(1\le h<\min(p,16)\) in the small controls.
Test shared indices drawn with seed 20261216 on the
previous odd-exponent grid \(7,9,\ldots,23\),
\(1\le k\le64,\ k=1\bmod3\). Deduplicate by earliest
exponent, use TF64, verify true labels by factorization
and Lucas proof with independent U replay, and compare
with uniform testing and TF997. Scale the random range
by the bit size and keep it below \(N\). Report exact
bounds separately from one random draw and include
complete evaluation cost on a smaller feasible prefix.
These are reused controls, with no fitted model or use
of the reserved binary or cyclotomic holdouts.

## Additional tests fixed before the coefficient runs

Try the stronger exact reduction modulo \(p^a\) by
retaining only terms with denominator divisible by
\(p\). For small controls compare four independent
indices with **one** randomized top
\[
 B_{tN}(r)=(-1)^r\binom{tN-1}{r}\pmod N .
\]
Take \(A=2^{32768},\ R=2^{166096418}A\) at target.
One independent uniform pair \(1\le t\le A,\ 0\le r<R\)
is shared by all positions. For any exact component
\(M=p^a\le\sqrt N\), write \(q=N/M\). At \(p\le2^{256}\)
bound the chance that the lowest 128 digits of
\(\lfloor r/M\rfloor\) fit under those of \(tq-1\)
in base \(p\). At larger primes use the gap argument
with \(H=2^{85}\) after accounting for \(p\mid t\).
Require total false-pass probability under \(2^{-60}\).
Check also a shorter 36-digit version at 106 bits
with \(A=2^{3818},H=2^{36}\), and test if a much
shorter shared prefix covers all composites having
a sufficiently small component.

For the toy draw use five independent 17-bit words
then one uniform integer from 1 through \(2^{16}\)
from the frozen seed. For bit length \(b\), truncate
each word to the leading \(\min(b-1,\lceil b/2\rceil+2)\)
bits. The first four use the original top. The fifth
uses the random multiplier. Compare exact modular
values with the prime-power formula. Also compare
with the direct integer binomial on arguments through
512 and with the early factorial gcd. Give every
method the same TF64 mask. Count full proofs and
replays for all retained values. The toy distribution
is a scaling control and reuses the earlier labels.

Check reflection, first differences, sparse Newton
weights, cyclic quotients of lengths 2, 3, 4 and 6,
and deterministic localization of the first failed
power of two by bisection. Record when a shortcut
only implements a conventional factor or power test.

## Binary and rational evaluation checks

For the 32,768-bit multiplier, test one fixed split
of the coefficient index at its lowest 8,192 bits.
For large prime components try individual block
boundaries modulo the row width. For small primes
try much larger blocks of prime-power length and
force a trailing interval of zeros before many of
their starts. Count the nonzero start values via
the high Lucas digits. Seek rank above \(2^{1000}\)
at every composite on the mask except with probability
below \(2^{-64}\) over the multiplier. Also test a
rational prefix representation by reducing modulo
\(X^P\) for a prime power \(P\). Verify the minors,
rank and prefix degree inequalities using small
prime powers and exact binomials. These checks
address exact evaluation for all indices given the
multiplier. A direct evaluation at the sampled index
and a test of just one predicate have separate costs.

## Results

Take \(n=332192807,\ N=2^n k-1\), \(B=2^{28}\),
\(1\le k\le B,\ k=1\bmod3\). The [screened block](eta.md)
has \(S=7766338\) distinct ordinary positions, all
prime divisors \(>B\), and \(\sqrt N<2^D,\ D=166096418\).
All probabilities in the coefficient tests condition
on this entire fixed set. Only the shared random
arguments vary. The prime-count model is used later.

### A block identity including repeated prime factors

Write \(C_m(r)=(-1)^r\binom{m-1}{r}\) over the integers.
For \(p^a=M\parallel N,\ q=N/M,\ 1\le t,\ 0\le r<N\),
\[
 C_{tN}(r)\equiv C_{tN/p}(\lfloor r/p\rfloor)\pmod{p^a},
 \qquad
 C_{tN}(r)\equiv C_{tq}(\lfloor r/M\rfloor)\pmod p .
\]
For the first identity use the product of \(1-tN/j\).
The factors with \(p\nmid j\) are all one modulo
\(p^a\) in the localization at \(p\). The remaining
product is precisely the indicated integer. The
second identity follows by iteration or from
\[
 (1-X)^{tN-1}=(1+X+\cdots+X^{M-1})(1-X^M)^{tq-1}
 \quad\text{in }\mathbb F_p[X].
\]
Every prime gives one for every argument. Every composite
here has at least two distinct prime factors. If
\(N=p^a\) for \(a>1\), necessarily \(a\) is odd since
\(N=7\bmod8\). Then the odd integer
\((p^a+1)/(p+1)\ge p^2-p+1>B\) divides \(k\), impossible.
We may therefore fix one \(M\le\sqrt N\) per composite.

### Separation of successes

First set \(t=1\). For the first identity above,
put \(u=N/p\). If both \(j,j+h\) pass the reduced
test modulo \(p^a\), then
\[
 G_h(j)=
 \frac{\prod_{i=1}^h(j+i-u)-\prod_{i=1}^h(j+i)}{u}
 =0\bmod p .
\]
Cross-multiply the binomial recurrence, retaining
every factor, including nonunits. The numerator as a
polynomial is divisible by \(u\), and \(v_p(u)=a-1\).
For \(1\le h<p\), the leading coefficient of \(G_h\)
is \(-h\) in degree \(h-1\). There are at most \(h-1\)
possible starting residues. The same statement holds
with \(u=tq\) for the second identity when \(p\nmid t\).

Let \(J\) be the number of consecutive reduced indices
tested, and let \(c\) be the count passing locally. The
distances between adjacent successes sum to at most
\(J-1\). Charge each gap \(h\) the weight
\(\max(0,1-h/H)\) with \(2\le H\le p\). Its total
over all gaps is at least \(c-1-(J-1)/H\), and at most
\(\lceil J/p\rceil(H-1)(H-2)/6\) by the polynomial
root bound. For a uniform index in \(0,\ldots,R-1\)
and a block of length \(m=p\) or \(M\), take
\(J=\lceil R/m\rceil\). Charge the final partial
block in full. The pass probability is bounded by
\[
 \delta(H,p,m,R)=\frac1H+\frac mR+
 \left(\frac1p+\frac mR\right)\frac{(H-1)(H-2)}6 .
\]
These probabilities concern local necessary conditions.
A failed congruence modulo \(N\) is a proof of compositeness.

**Original four draws.** With \(R=2^{D+28}\) and
\(H=740\), the exact-component proof gives at most
0.002028591 per draw and 0.000131521 probability of
any composite passing four independent draws anywhere
on this block. Each draw is common to all candidates.
Use independence across draws for a fixed input and
a union bound across inputs.

For the stronger \(m=p\) identity take the least prime
divisor, including for general odd prime powers. For
\(B\le p\le2^D\), \(1/p+p/R\le1/B+2^{-D}\) by
\((p-B)(2^D-p)\ge0\). At \(H=740\) the four-draw
risk is below 0.000063349. At \(H=930\), one draw
passes with probability below 0.001610543, and the
three- and four-draw block bounds are 0.032444 and
0.000052253. If targeting only inputs with a prime
factor at most \(2^b\), the last bounds still apply
for \(b=1024,65536,16777216\) with just \(b+28\)
random bits per index. A prefix wholly below the
least factor has exactly unit coefficients modulo \(N\).

### One shared pair

The second argument removes the need for repeat probes.
Choose \(t\) uniformly from 1 through \(A=2^{32768}\),
independently of \(r\) uniform below \(R=2^D A\).
Use the same pair throughout. Compute the single
residue \(C_{tN}(r)\bmod N\) for each candidate in turn.

For the chosen \(M=p^a\le\sqrt N\), first suppose
\(p\le2^{256}\). Write \(Z=p^{128}\le A\). A pass
requires
\[
 \binom{tq-1}{\lfloor r/M\rfloor}\ne0\bmod p.
\]
By the base-\(p\) binomial theorem, each lower digit
of the index must be at most the corresponding digit
of \(tq-1\). Modulo \(Z\), the top has probability
density at most \(1+Z/A\) relative to uniform because
\(p\nmid q\). The index has density at most
\(1+MZ/R\), by counting complete periods of length
\(MZ\). The two are independent. Uniform digits are
ordered with probability \((1+1/p)/2\) per place.
The pass probability is therefore at most
\(4((1+2^{-28})/2)^{128}<1.176\cdot10^{-38}\).

For \(p>2^{256}\), charge all \(p\mid t\) at cost
at most \(1/p\). Otherwise use the gap argument with
\(m=M,\ H=2^{85},\ M/R\le2^{-32768}\). The result
is below \(2.801\cdot10^{-26}\). Across all **7,766,338**
inputs the probability of **any composite pass is
below \(2.175\cdot10^{-19}\)**. The multiplier and
index occupy 20,770,245 bytes together. This result
assumes exact residues. It gives no permission to
accept a passing position without the Lucas proof.

**Shorter variants.** At 3,818 multiplier bits take
36 digits through \(p\le2^{106}\), then \(H=2^{36}\)
above. The same proof gives block risk below 0.000189.
The independent prime-researcher review combined digit
and gap estimates to reduce the multiplier to 1,086 bits.
For \(p<2^{108}\) put \(h=\lfloor\log_2(p)/3\rfloor\),
\(d=37-h,\ H=2^h\). Then \(9\le h\le35\) and
\(p^d<2^{3(h+1)(37-h)}\le2^{1083}\). Pad the two
sampling intervals upwards to whole periods of
\(p^d,Mp^d\), costing at most \((9/8)^2\) in density.
The upper \(d-1\) digits among these \(d\) must be
ordered. Within each remaining complete block of
\(p\) consecutive reduced indices, the fraction
passing is at most
\(1/H+1/p+(H-1)(H-2)/(6p)\) for \(p\nmid t\).
The excluded case costs another \(1/p\) conditional
on the upper digits since the low top digit is uniform.
Thus the small-prime bound is
\[
 (9/8)^2\left((1+1/p)/2\right)^{d-1}
 \left(1/H+2/p+(H-1)(H-2)/(6p)\right).
\]
For larger primes use \(H=2^{36}\) and the ordinary
gap bound plus \(1/p\). The [exact rational checks](binomial_bounds.py)
give total risk below 0.000167. This variant still
needs a 166,097,504-bit index.

### Conditional discovery and cost

In the [previous joint-moment model](theta_block.md)
use the actual TF28 cutoff, pool size and the [previous
per-input rate range](eta.md). Since one coefficient
per position can handle arbitrary numbers of primes,
bound the probability of at least one by the first
20 alternating binomial moments. Use lower moments
at odd orders and upper moments at even orders.
The resulting conditional lower bound after subtracting
the one-pair risk is **68.83614%**. Independent outcomes
give 68.83616%. Mixtures at relative rate half-widths
0.25, 0.5 and 1 give 67.50%, 63.39% and 45.14%.
The sampling-error bound is independent of those
unverified prime-density assumptions.

Budget a year of 365.25 days, the previous 75 days
of reserves including retries, and a further day for
generation, TF28, memory staging, drawing the random
words and extracting the first passing position. TF28
previously took 20.46 seconds wall on the M4. Charge
332,192,983 modular products for each of a Lucas proof
and its independent U replay. At 6.6899224 ms per
product, extrapolated from historical T4 Mersenne
measurements, each path takes 25.72 days. At ratios
1, 2 and 3 to that rate, respectively 20,546,509,
16,101,818 and 11,657,128 seconds remain for selection.
Worst-case one-call limits per input are **2.64558,
2.07328 and 1.50098 seconds**. At 2.5 seconds per
input and ratio one, the total including proof and
replay is 352.17 days. Halt on the first complete
screen pass. Count any composite pass as a failed
campaign even if it would be caught by the proof.

For four draws the strict four-call budget at ratio
one is 0.66139 seconds per call. With early exit allow
8 million calls at 2.5 seconds each. The expected
number of extra calls on composites is at most
\(S(\delta+\delta^2+\delta^3)<12529\) at \(H=930\).
Only the first prime reached can use three extra calls.
By Markov's inequality, the probability of exhausting
the cap is below 0.05362 even if expensive inputs are
correlated. Subtracting that and the false-pass risk
gives at least 63.46% under the same model. These are
requirements on an evaluator. Uniform testing
still projects to 325,150 T4-years through replay.

## What computation is being requested?

### Direct products and factor extraction

A factor with \(\gcd(j,N)=1\) contributes exactly one
modulo \(N\) in \(\prod_{j\le r}(1-tN/j)\). The
[direct evaluator](binomial_probe.py) keeps only the
other fractions and cancels their common numerator
and denominator. The remaining denominator is a unit
because every omitted ratio has unit numerator and
denominator and the entire product is integral.
The scan immediately exposes a factor if it encounters
any such denominator. Indeed \(\gcd(r!,N)>1\) already
rules out a prime for \(r<N\), even when the gcd is
\(N\). At the main index range the literal scan has
mean length \((R-1)/2\) and the probability of even
sampling below \(\sqrt N\) is at most \(2^{-32768}\).
Here \(\lfloor\sqrt N\rfloor+1\le2^D\).

Conversely, one failed coefficient at an arbitrary
index and the known pass at zero give a factor by
bisection. Keep a passing left and failing right
endpoint. No monotonicity is needed. At adjacent
endpoints the integer recurrence
\[
 r(C_{tN}(r)-C_{tN}(r-1))=-tN C_{tN}(r-1)
\]
forces \(1<\gcd(r,N)<N\). An exact comparison oracle
also gives deterministic least-factor recovery at
\(t=1\). If the least factor is \(p\), for
\(p\le r<2p\) the only nonunit indices are primes
\(\ell\mid N\), each at most once. Pairwise products
of \(N/\ell\) for distinct primes vanish modulo \(N\).
Hence \(1-C_N(r)=\sum_{\ell\le r,\ \ell\mid N}N/\ell\bmod N\)
over prime divisors. Only the term at \(p\) has
valuation \(v_p(N)-1\), so every such index fails.
Test powers of two through the first at least
\(\sqrt N\), then bisect the first failure interval.
This uses \(O(\log N)\) calls. Factoring by this
reduction requires evaluations at additional indices.

### Summation, reflection and short cyclic folds

Reflection preserves the signed row for odd \(N\).
Doubling the exponent gives the ordinary convolution,
requiring all the terms inside the requested coefficient
in the direct implementation. For a Newton weight
\(w(r)=\sum_j c_j\binom rj\) with coefficients integral
modulo \(N\), finite differences and hockey-stick summation
give
\[
 \sum_{r<N}w(r)(C_N(r)-1)
   =-\sum_{j<N-1}c_j\binom N{j+1}.
\]
For each term to be nonzero modulo \(N\), \(j+1\)
must have a proper gcd with \(N\). Sparse supports
thus expose the requisite factors directly. All
weights of this form below the trial bound are blind.

In the quotient by \(X^m-1\), compare
\((1-X)^{N-1}\) with \(1+X+\cdots+X^{N-1}\).
For \(N=7\bmod24\) and \(m=2,3,4,6\), the respective
tests are the Fermat base-two test, \(3^{(N-1)/2}=-1\),
\(2^{(N-1)/2}=1\), and the conjunction for 2 and 3,
all modulo \(N\). Evaluate at \(-1\), use
\((1-\zeta_3)^2=-3\zeta_3\),
\((1-\zeta_4)^2=-2\zeta_4\), and
\(1-\zeta_6=\zeta_6^{-1}\). The factors are comaximal
since six is a unit. For example \(8911=7\cdot19\cdot67\)
passes lengths two, three and six despite being composite.
These folds return familiar full-length power tests.

## How large an exact prefix representation is necessary?

These bounds apply to representing the **whole row prefix**
after \(t\) is known. An algorithm for just the sampled
index or its pass bit remains open. Fix \(A=2^{32768}\)
and prefix length \(R=2^D A\). For each composite fix one
exact \(M=p^a\le\sqrt N\). Work over \(\mathbb F_p\),
which any modular representation preserving reduction
must also satisfy.

### A binary matrix cut

Arrange the coefficients \(C_{tN}(r)\) in exactly
\(L=2^{8192}\) columns, with
\(r=L\,\mathrm{row}+\mathrm{column}\). The rank is
at least \(K=2^{2048}\) simultaneously at every
composite except with probability below \(2^{-1000}\)
over the shared multiplier.

If \(p>L\), the coefficients are constant on blocks
of length \(M\). At \(jM\) the jump is
\((-1)^j\binom{tq}j\bmod p\). For \(1\le j\le K\)
all are nonzero if \(tq\bmod p\ge K\), failing with
probability at most \(K(1/p+1/A)\). The jumps occur
in different rows and distinct nonzero columns as
\(M\) is odd. Taking consecutive column differences
gives a diagonal minor up to order and scaling.

For \(p\le L\), take the largest power \(U=p^u\le L\)
and the smallest power \(W\ge2^{10240}\) of \(p\).
Write \(V=MW\). Then \(WU<2^{26624}\), \(VU<R\).
The residue \(b=(tN-1)\bmod VU=M z+M-1\) has \(z\)
of density at most two relative to uniform modulo
\(WU\). Under uniformity, \(b\bmod V>V-L\) occurs
with probability at most \(L/W\). Outside this
exception the final \(L-1\) positions of each block
of length \(V\) are zero, by the low Lucas digits.

Each \(0\le j<U\) with \(\binom{\lfloor b/V\rfloor}j\)
nonzero modulo \(p\) supplies a nonzero start at
\(jV\), including zero. These starts have distinct
column indices, with all earlier entries of the same
row zero. Sorting by column gives a triangular minor.
For high base-\(p\) digits \(d_i\), the number of
starts is \(\prod_i(d_i+1)\). Its reciprocal
has uniform mean \((H_p/p)^u\), where \(H_p\) is the
harmonic number. Since \(H_p\le p^{1/4}\) above TF28
and \(U^2>L\), this is below \(2^{-3072}\).
Markov's inequality, the density factor two and a
union bound over the mask give the claimed rank.
This rules out low-width linear evaluation across
that cut with coefficients reducing modulo \(p\).

### Rational and algebraic generating functions

For \(F=(1-X)^{tN-1}\), reduce modulo \(X^P\) for a
power \(P\) of \(p\). Frobenius gives
\(F=(1-X)^b,\ b=(tN-1)\bmod P\) there. The least
possible maximum degree of numerator and denominator
of a rational series matching this prefix is exactly
\(\min(b,P-b)\). Below this degree, cross-multiplication
forces a polynomial identity by degree, which is
impossible. The two constructions are the polynomial
itself and \(1/(1-X)^{P-b}\).

For \(p\le A\), choose \(W\) the largest \(p\)-power
through \(A\) and \(P=MW\). Then \(P>A,\ W>\sqrt A\),
\(P\le R\). As above \(b=M z+M-1\) has density at
most two on its grid. The chance the rational degree
is below \(J=2^{30720}\) is at most
\(4J/A+4/\sqrt A\). For \(p>A\) the first nonzero
term of \((1-X)F-1\) has degree \(M\), since \(p\nmid t\).
This forces degree at least \(M-1\) on a rational
prefix by clearing the denominator. Thus the rational
degree is at least \(2^{30720}\) on every composite
except with probability below \(2^{-2022}\).

There is also a bound on implicit polynomial equations.
Suppose \(P_0(X,F)=0\bmod X^R\), where \(P_0\) is
nonzero after reduction and each degree is at most
\(d=2^{15000}\). For \(p\le A\), use the same \(P=MW\)
and change variables to \(Z=1-X\). Then \(Z^P=1\).
The columns of substitution in the monomial basis
are the exponents \(i+bj\bmod P\) for \(0\le i,j\le d\).
A collision requires
\[
 j t q M\equiv j+e\bmod MW,\qquad
 1\le j\le d,\quad |e|\le d .
\]
For \(g=\gcd(j,W)\) this forces \(Mg\mid j+e\).
There are at most \(2d/(Mg)+1\) choices, each costing
at most \(2g/W\) in probability. For \(W=p^s\),
\(\sum_{j\le d}\gcd(j,W)\le d(1+s)\) by summing the
divisibility contributions of each \(p\)-power.
The resulting bound is \(4d^2/A+2d(1+s)/\sqrt A\),
with \(s\le\lfloor32768/28\rfloor\).

For \(p>A\), multiply the proposed equation by
\((1-X)^d\) and rewrite it in powers of
\(G=(1-X)F-1\). The coefficient polynomials have
degree at most \(2d<M\). The first nonzero one times
its power of \(G\) has a leading index below \(R\)
and strictly before all later terms. This excludes
the equation. After summing over the mask, the chance
of any such bidegree-\(d\) relation at a composite is
below \(2^{-1349}\). The bounds permit a representation
chosen separately for each fixed top and multiplier.

## Reproduction and controls

~~~sh
nice -n 15 python3 -B binomial_probe.py
nice -n 15 python3 -B binomial_check.py
nice -n 15 python3 -B binomial_bounds.py
nice -n 15 python3 -B binomial_rank.py
~~~

The [independent checks](binomial_check.py) covered
65,535 signed coefficients in 255 odd rows, including
12 pure prime powers and 47 rows with repeated factors.
All 112,754 local prefix comparisons, 4,126 gap
polynomials, 462 passing pairs, 1,023 convolution
values, 2,367 Newton weights and 88 cyclic tests passed.
The first failing powers recovered the least divisor
of 159 composites. All 40,263 failed positions gave
a proper divisor by bisection. There were 9,502
additional randomized-top comparisons and 800 complete
digit windows. An initial integer-scaled test omitted
a window factor on its right-hand side. Correcting
the scaling made the independent check match the
weighted bound.

The [representation checks](binomial_rank.py) found
the sharp rational degree in 109 cases. All 330 small
algebraic rectangles had exactly the rank of their
distinct substituted exponents. The 50 triangular
minors verified 111 starts and 72 row-difference cases
verified 394 jumps. Ten further controls missed the
required trailing gap. An initial rank routine read
stale row entries after elimination. The corrected
routine reads the current reduced row at each pivot.
The prime-researcher agent independently supplied the
prime-power strengthening and the hybrid estimate,
and reviewed the one-pair, rational and binary arguments.
A second review supplied the Newton, cyclic and
factor-recovery reductions.

The frozen draw gave words 9987, 57592, 26847, 98415,
72271 and multiplier 65075. The [comparison](binomial_probe.py)
used 150 distinct earlier inputs. Of 63 TF64 survivors
38 were factor-verified primes. Uniform and TF997 sent
63 and 42 to Lucas testing. Both coefficient screens
and both corresponding factorial gcd screens sent
exactly the 38 primes. All positives passed independent
U replay. The four-draw method stopped after 187
calls and 697,995 visited denominators, the single
method took 63 calls and 786,799 denominators. Exact
prime-power CRT matched all calls and a direct integer
binomial matched 126 shorter cases. No misses in this
draw. The lifts were 1, 1.5 and 1.658. The draw is
a deterministic control on reused inputs with no
calibrated extrapolation to target scale.

Times through proof and replay were 0.358 ms uniform,
0.659 ms TF997, 68.68 ms four draws, 34.15 ms its
prefix gcd, 98.01 ms one draw and 24.37 ms its prefix
gcd. Label and CRT audits cost 1.40 and 9.42 ms.
The 126 direct comparisons took 21.12 ms for integer
binomials and 3.68 ms by the scan. On Apple M4 with
Python 3.14.6 the four final runs took 0.41, 1.34,
0.25 and 0.24 seconds wall, 0.36, 1.13, 0.14 and
0.21 seconds CPU respectively, each below 24 MiB peak
RSS. Earlier failed checks added about 0.24 CPU seconds.
No target-sized coefficient, GPU or Colab work.
