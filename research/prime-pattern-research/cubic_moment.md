# One unit count modulo nine

## Protocol · 2026-12-16

For the [supplied-discriminant cubic](cubic_resolvent.md)
write \(V_N(f)=\#\{x\bmod N:\gcd(f(x),N)=1\}\),
using the cleared polynomial. For a regular parameter,
test
\[
 \frac{1-V_N(f)/N}{3}
 =\sum_{p\mid N}(p\bmod3)(1-j_p^2)\quad\bmod3 .
\]
Here \(j_p\) is the local cubic label and the sum uses
distinct primes. The left side only requires reduction
modulo nine, dividing by three last. At a TF28 prime
the result should equal \(1-J_N^2\) using the global
label. On composites test a nonzero quadratic form
with matrix \(ee^T-\operatorname{diag}(p\bmod3)\)
where \(e\) contains the prime multiplicities.
Seek a uniform bound on passing, including repeated
and inert factors. Avoid any assumption of uniform
labels in a fixed small bank.

Use either uniform \(t\bmod N\) with \(A=X+t\sqrt{-3}\),
or a rational rescaling to \(A=1+t\sqrt{-3}\).
Check and charge \(\gcd(3t(1+3t^2),N)\) in the rescaled
version. Allow 56 independent rounds per position with
random integers shared by CRT, a stop at mean 3.25
calls per position and at most one proof and full
independent replay. Use the earlier 20-moment supply
model. Derive bounds for any false pass, prime attrition
and budget overrun, including the costs of a full Jacobi
symbol where needed. Test a second version using
\(V_N(Y(Y-1)(Y+1)f)\) with disjoint roots. Try requiring
a nonzero weighted sum modulo three on primes, dropping
the Jacobi calculation. Price 96 rounds and an average
of five calls. Reject any claimed discount without an
input-only evaluator under the full time allowance.

* Use every odd \(5\le N\le255\) prime to three and
  every parameter \(t\bmod N\). Check by literal
  polynomial-value gcd counts, direct root counts
  at every factor and an independent cubic Jacobi
  implementation. Verify repeated factors and bad
  gcds separately. For \(N=7\bmod24\) and regular
  arguments also test the original \(X+t\sqrt{-3}\)
  by changing variables where \(N=k2^n-1\).
* Enumerate every pattern of split and inert signs
  with all exponent classes modulo six for up to
  four factors and all ternary labels. Verify the
  support, rank and false-pass bounds, including the
  exact split/split and inert/inert squarefree pairs.
  Check conditional two-coordinate bounds and worst
  multiplicity patterns through larger counts by
  algebra, without increasing the direct grid.
* Use the same 25 TF64 controls as before, seed
  20261216 with 96 shared 192-bit words. Compare both
  diagnostic screens (literal scalar and with factors),
  uniform, TF997 and gcd-only, charging selection,
  all discarded words and proof and replay costs.
  Preserve the existing untouched blocks. Charge
  a prime hit by a bad parameter as a loss for the
  basic version. Consider a correction only after
  inspecting those results.
* Investigate the genuinely short argument option.
  Choose a primary Eisenstein prime \(\pi\) of norm
  \(\ell\) below \(2^{192}\). Reciprocity evaluates
  \(J_N\) from a 192-bit modulus. Test whether the
  label at every local factor is its rational cubic
  character modulo \(\ell\), and price a GRH bias
  estimate over prime ideals where appropriate.
  Look for a small-modulus arithmetic expression for
  the weighted second moment and a scalar method.
  Analyze the cost of preparing and extracting answers,
  including any enumerated divisors.

A separate comparison suggested by the explicit
Frobenius calculation is to seek roots only for
parameters whose global label is zero. At the first
nonzero label choose that element as a pivot, then
multiply every later element by a power of the pivot
to cancel its label. Require a verified root of each
resulting cubic. Test whether surviving implies rank
at most one on any two distinct prime factors, and
whether a single pivot plus 20 challenges would
give a low-cost search if such roots can be produced.
Retain the [cross-map height restriction](cubic_resolvent.md).

### Implementation choices before testing

Use \(A=1+t\sqrt{-3}\) and \(C=1+3t^2\) throughout.
Guard the cubic with \(\gcd(tC,N)\), also guarding
\(1-3t^2\) for the disjoint product. The gcd-only rule
uses the latter 96 draws. Charge this initial version
a loss even at a full gcd. Enumerate all \(t\) on the
tiny grid and compute the unit counts directly from
polynomial values. Check the supplied-root variant
on every \(N=7\bmod24\) there by taking \(n=3\).
For TF64 cache the raw cubic values and unit table
per input to time literal summation with no factors.
Measure the separate local formula including trial
factorization. For both methods use 56 or 96 draws as
specified. Use the ideal ternary bound \(2/3\) on any
two-coordinate slice for the first rule and \(7/9\)
on any three for the second. Test all constant shifts
of the latter distribution and the exact two-factor
case. Keep the unit count and full character costs
together in the quote.

For the pivot comparison sample the same \(A\).
Charge 21 rounds and test rank on any pair of factors.
Compare explicit local root existence with proportional
ternary columns under a nonzero projection. Price the
number of character and root calls independently if
the two operations have materially different costs.

### After the first seeded measurements

The extended small prime check needs the factor
\(N\bmod3\) on the predicted right side outside the
target class. The initial assertion on inert primes
exposed this. The general identity uses that factor.
The three seeded first versions lost prime 127 on a
full gcd. Rerun them, skipping that draw when the gcd
equals the whole candidate. For a composite with two
distinct factors, add the probability of full-gcd
degeneracy at both to the pass bound. The pivot version
can use \(t=0\) and only requires the norm to be a
unit. Check the four-line rank bound and the sharper
bound conditioned on a global label, and verify the
root criterion on all pairs of unit arguments at
split and inert primes through 31. Check both signs
of the pivot correction. Keep earlier trial costs.

### Pivot and prime-ideal choices before measurement

For \(L=21\), price 1.51 root requests and 2.265
draws per position, with separate tail allowances.
The binary reviewer suggested conditioning on the
global label at each draw and projecting onto a pair
of prime factors with one nonzero multiplicity modulo
three. Check this sharper bound against the four-line
one above. Include the global-label-zero initial draws.

For the short variant draw a rational prime
\(\ell=1\bmod3\) with the earlier logarithmic weight
and choose one of its two primary Eisenstein factors
uniformly. Use Euclidean division to obtain the factor
and compare the label from \(N\bmod\ell\) with local
calculations for all split \(\ell\le127\) and rational
primes \(5\le p\le127\), including the shared factor
case. On the diagnostic bank at seed 20261216 check
21 draws with the 96-bit ticket scheme at \(X=2^{192}\).
Include both algebraic parameters of the adjusted cubic
and the cost of preparing them. Try shifting the Hecke
explicit formula only to real part \(-1/2\) in order
to avoid coincident kernel poles. Check the uniformity
needed for a projected pair plus the global label on
each of two independent candidate positions. Treat the
Hecke GRH input as an additional assumption.

### Explicit end-to-end control after the first price

The separate draw and root limits gave a conditional
68.42% if roots can be produced under the cap. Build
a factor-free control using quadratic-ring powering.
For \(N-1=3^v m\), \(3\nmid m\), take the inverse of
three modulo \(m\) for the first exponent, then correct
the power of three using the first nonzero-label pivot
and ternary digits. Charge reading the whole bank
up front in this control. When no pivot exists and
\(v>1\), try direct search only in the small grid,
recording any fallback. Verify every requested root
by direct substitution. On the reused 25 TF64 inputs
report all tests, proofs, costs, prime misses, and
an ablation that omits the correction. Compare to
uniform and TF997 using the same inputs. Check every
global-zero query on prime controls even if the
ablation has already failed. Bound the smallest
possible root or fraction height and rule out sparse
outputs for the adjusted prime-ideal polynomials at
the target. No target-size exponentiation.

### Finite pivot refinement after the slow control

Use the first split primes \(7,13,19,31,37,43\)
as possible nonzero pivot labels by reciprocity.
The binary reviewer suggested enumerating only the
CRT choices where every label is zero. Cover the entire
\(k=1\bmod3,\ k\le2^{28}\) interval, allowing a
second lift where necessary. Reject trial factors and
try the next split primes in order through 257 until
no uncovered position remains. Verify each survivor
by direct modular powering independently of CRT, and
compare the construction with brute force at
\(n=7,9,11,\ k\le64\). Separately bound \(v_3(N-1)\)
over the entire raw target range by the first power
of three with no possible multiplier. Price an
unconditional random-challenge version using a fixed
supplied pivot and a root search over all three
adjustments, charging the root attempts and the
known pivot lookup. No new target primality labels.

### Fixed pivot before the final price

The CRT search reached zero at 163, using 18 split
primes. On TF64 choose the first nonzero available
label from these primes, skipping a denominator which
is itself equal to the candidate. Compare 20 independent
challenge ideals to that fixed pivot with the same
seed and slow solver. Price 1.51 draws per position for
20 rounds, charging one root request for the short
ideal version and up to three for a long random
challenge with unknown global label. Allow the same
product and independent replay scenarios and measure
the maximum root height improvement. Keep the fixed
pivot lookup separate from the per-draw price.

## Unit counts keep a second moment

Use \(s=\sqrt{-3}\), \(A=1+ts\), \(C=1+3t^2\) and
\(f=C(Y^3-3Y)-2(1-3t^2)\). Write \(j_p\in\mathbb F_3\)
for the exponent of the local cubic character of \(A\)
over the rational denominator \(p\). Let \(\epsilon_p\)
be \(p\bmod3\), written as a sign, and \(e_p=v_p(N)\).
The [resolvent calculation](cubic_resolvent.md) gives
\(\rho_p=3(1-j_p^2)\) roots at a prime where \(3tC\)
is a unit, interpreting \(j_p^2\) as the indicator
of a nonzero label. This includes inert primes.

Each root removes \(p^{e_p-1}\) local residue classes.
The factors from different primes combine by CRT, so
\[
 V_N(f)/N=\prod_{p\mid N}(1-\rho_p/p),\qquad
 S=\frac{1-V_N(f)/N}{3}\bmod3
   =\sum_{p\mid N}\epsilon_p(1-j_p^2).
\]
The last identity uses arithmetic modulo nine, where
the cross terms vanish. In the first equality division
is rational. In the second, invert \(N\) modulo nine
before dividing the multiple of three by three.
All occurrences of \(p\) in the sum are distinct.
This explains why multiplicity in the global character
\(J=\sum e_p j_p\) does not enter that sum.

At a prime the prediction is
\(S=(N\bmod3)(1-J^2)\). On TF28 the prefactor is one.
The discrepancy has matrix \(ee^T-\operatorname{diag}
(\epsilon_p)\), of rank at least \(r-1\) on \(r\)
distinct factors. Its kernel, if nonzero, is spanned
by the vector with entries \(\epsilon_p e_p\), exactly
when \(\sum\epsilon_p e_p^2=1\bmod3\). Even after
fixing all but any two coordinates the quadratic part
is nonzero. Two zero diagonal entries would require
both multiplicities to be nonzero, leaving the
off-diagonal term. A nonzero quadratic has at most
six zeros on the nine-point grid. Thus the ideal
conditional pass probability is at most \(2/3\).
For squarefree pairs the exact split/split and
inert/inert probabilities are \(2/9\) and \(1/3\).

**Removing the character calculation.** Adjoin
\(Y(Y-1)(Y+1)\) to the product, guarding \(1-3t^2\)
as well. At those three sites the cubic vanishes only
at \(h=0,2,-2\), all excluded. The corresponding
statistic is
\(\sum_p\epsilon_p(2-j_p^2)\). The two possible
prime values are nonzero. For two ideal coordinates
the chance of zero is \(4/9\) or \(5/9\). For three,
each term takes its two signs with probabilities
\(1/3,2/3\) in some order. Each of the three possible
sums receives at least six of the 27 assignments.
Conditioning on any remaining coordinates therefore
bounds passing by \(7/9\).

**From ideal to actual draws.** At \(p\), the map
\(t\mapsto(1+ts)/(1-ts)\) parameterizes the norm-one
group of order \(p-\epsilon_p\), with \(-1\) omitted
and nonunits removed. Indeed away from \(-1\) its
inverse is \((z-1)/(s(z+1))\) in the base field.
Each label occurs on at most \((p+1)/3\) arguments.
In the previous slice bounds, restriction to good
arguments can only remove sites. Thus if \(B=2^{28}\),
use \((2/3)(1+1/B)^2\) and \((7/9)(1+1/B)^3\)
on uniform residues. The first trial exposing a proper
gcd rejects a composite. Skipping a full gcd protects
every prime. A full gcd requires simultaneous roots
at two distinct factors and costs at most \((b/B)^2\)
per round, with \(b=3,5\) for the two guards.

Use shared independent words of \(2(n+28)+128\) bits,
with error at most \(2^{-128}\) per word for either
one or two candidate positions. For pass bound \(u\)
and \(L\) rounds the expected draws per composite
are at most \(1/(1-u)\) in the ideal CRT model. The
any-composite bound is \(S_0(u^L+L2^{-128})\) with
\(S_0=7766338\). Use the [previous bounded variance
and call tail](cubic_price.py) with maximum \(L\)
and one additional \(L\) for the first prime. Subtract
both risks from the earlier 20-moment supply estimate
0.68836144. The full per-draw allowance includes all
arithmetic, word reduction, gcds and the character when
required.

| Rule | Rounds | Shared bytes | Draw cap per position | Any false pass | Overrun | Conditional chance | Seconds/draw |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cubic and global symbol | 56 | 4,650,700,600 | 3.25 | 0.001070 | 0.000328 | 68.6964% | 0.81402 |
| Disjoint product | 96 | 7,972,629,600 | 5 | 0.000259 | 0.000213 | 68.7890% | 0.52911 |

These are thresholds for missing algorithms. Neither
direct unit counting nor the reference using hidden
prime factors fits. In particular, uniformity of each
individual linear projection under a small-bias law
alone does not prove the same distribution of a high-rank
quadratic. The short-argument proof below uses only a
bounded number of linear projections.

### Why extending a single symbol does not give the moment

As the prime-researcher agent observed, if a number
field \(F\) contains \(\omega\), \(E/F\) is finite and
\(I\) is prime to three, then for an integral numerator
coprime to \(I\mathcal O_E\),
\[
 (\alpha/I\mathcal O_E)_3
   =(\operatorname{Norm}_{E/F}(\alpha)/I)_3.
\]
At a prime of \(F\) of norm \(Q\), the identity
\((Q^f-1)/3=((Q-1)/3)(1+\cdots+Q^{f-1})\) reduces
each residue symbol to the residue norm. Multiplying
with the ramification indices gives the reduction of
the field norm, by the determinant of multiplication
on the successive residue-field layers. Multiply
over the base primes with their multiplicities. For
a base-field numerator one only raises the original
character to \([E:F]\). This explains the loss in a
full lifted denominator even for a candidate-dependent
extension.

For comparison, if \(\psi(D)=(A/D)_3\) on rational
divisors of \(N\), then
\(M=\sum_{D\mid N}\mu^2(D)\psi(D)=\prod_{p\mid N}
(1+\psi(p))\). Writing \(r\) for the number of distinct
factors,
\(M\bar M/4^r=4^{-\#\{p:j_p\ne0\}}\equiv
1-3\sum j_p^2\bmod9\).
Over \(\mathbb F_4\), reducing the same product modulo
two detects all nonzero labels. This identity is for
the unweighted moment. Evaluating it by listing divisors
already requires finding factors.

## A fixed nonzero pivot on the entire target population

Take a split rational prime \(\ell\), pick a nontrivial
cube root \(w\bmod\ell\) and use the Euclidean algorithm
in \(\mathbb Z[\omega]\) to generate
\((\ell,\omega-w)=(\pi)\) with \(\pi\) primary.
Reciprocity gives
\[
 (\pi/N)_3=(N/\pi)_3,\qquad
 w^{J_N(\pi)}=N^{(\ell-1)/3}\bmod\ell .
\]
This calculation uses just \(k2^n-1\bmod\ell\).
At a prime divisor of \(N\) the identical formula
holds with that rational prime as numerator. Choosing
the conjugate reverses every label.

The following 18 norms suffice on **every ordinary
TF28 survivor**:
\[
 7,13,19,31,37,43,61,67,73,79,97,103,109,127,139,151,157,163 .
\]
To remain uncovered at a modulus \(\ell\), the
multiplier must equal \((1+v)2^{-n}\bmod\ell\)
for a nonzero cube \(v\bmod\ell\). A zero residue of
the candidate itself is already excluded by the sieve.
Start with \(k=1\bmod3\) and combine these choices
by CRT through 43. The 80,640 residue tuples give
84,619 lifts in the actual interval. Direct powering
checked all six conditions on every lift. Applying the
remaining norms in order gives
27,728, 9,139, 3,067, 1,010, 352, 136, 45, 18, 6, 4,
1 and **zero** unresolved multipliers. Separate small
checks used direct multiplier enumeration. An independent
reviewer obtained a related covering through 157 by
also using \(\omega\) away from \(N=1\bmod9\).
The fixed list here only uses rational split primes.

### A certificate for each challenge

Write the first such pivot as \(P\). For any challenge
\(A\) of unit norm, take \(e=0,1,-1\) such that
\(J_N(A)+eJ_N(P)=0\). Form \(D=A,AP,A\bar P\)
respectively. Using conjugation instead of inversion
only introduces a rational factor of trivial symbol.
Write \(2D=x+y\sqrt{-3}\). Request a single root of
\[
 (x^2+3y^2)(Y^3-3Y)-2(x^2-3y^2)=0\bmod N
\]
and check it by direct substitution. At a prime a
root always exists by the local calculation. Even
\(x=0\) or \(y=0\) locally causes no problem since
\(Y=-2\) or \(2\) is a simple root, respectively.
Every local root condition is equivalent to
\(j_p(A)+e j_p(P)=0\); simple roots lift at prime powers.

For a composite choose two distinct prime factors.
The projected label pair of any successful challenge
must lie on the line spanned by the pivot pair.
There are at most three allowed pairs. On independent
uniform \(t\)'s in \(A=1+t\sqrt{-3}\) this gives
\[
 u=\tfrac13(1+1/B)^2
\]
per challenge. A nonunit norm rejects, costing at
most \(2/N\) on a prime. One may skip computing the
long global symbol by seeking *one common adjustment*
and a verified root, charging all attempts. Solving
the product of three cubics would allow different
adjustments at different primes and would invalidate
the argument.

With short prime ideals the argument needs even less
information. Choose \(p\) with \(e_p j_p(P)\ne0\)
where \(e_p\) is the multiplicity and take \(q\ne p\)
among the other prime factors. The new symbol
\[
 J_N(P)j_q(A)-j_q(P)J_N(A)
\]
must vanish. It is a nonzero linear functional, by
the \(p\) coefficient when \(j_q(P)\ne0\) and by
the \(q\) coefficient otherwise. The labels
\((J_N(A),j_q(A))\) are jointly uniform in the ideal
model. In particular a character-sum estimate on
at most four coordinates suffices for joint cost on
two candidates.

### Short prime-ideal distribution, conditional on Hecke GRH

Choose split \(\ell<X=2^{192}\) with weight
\(\log\ell\,w(\ell/X)\), \(w(t)=t-t^3\), and a
uniform orientation. This section assumes GRH for
the Dedekind zeta function of \(\mathbb Q(\omega)\)
and the primitive finite-order Hecke characters used
below. All timed sampling checks used a fixed seed.

A product of local cubic characters at rational primes
of the candidates defines a ray character on Eisenstein
ideals by taking a primary generator \(\alpha\).
Such generators exist by the Euclidean property and
are unique up to sign. The modulus divides three times
the product of the active rational primes. At any
nonzero exponent in the linear combination the character
is nontrivial on that residue component, at split and
inert primes alike. The Chinese remainder theorem
permits all other components and the primary congruence
to be held fixed. Thus a nontrivial projection gives
a nonprincipal Hecke character. The analytic conductor
factor \(A_0=3\operatorname{Norm}(\mathfrak f)\) has
\(\log A_0\le4+4(n+28)\log2\) for two TF28 positions.
The estimates also apply to possibly dependent lists
of projections by comparing to uniformity on their
linear image, so that identically trivial Fourier
terms coincide.

For detail, complete the primitive \(L\)-function with
\(A_0^{s/2}(2\pi)^{-s}\Gamma(s)\) up to a constant.
For the principal case also multiply by \(s(s-1)\)
to cancel the poles. As in the [rational calculation](cubic_short.md),
the real part of the completed logarithmic derivative
at 2 gives \(\sum_\rho\Re(2-\rho)^{-1}\le
\tfrac12\log A_0+5\), using the bound
\(2(-\zeta'/\zeta)(2)\) for the Euler product.
Shift the Mellin integral for \(-L'/L\) with kernel
\(2/((s+1)(s+3))\) to real part \(-1/2\).
The principal pole contributes \(X/4\), and the
nontrivial zeros together cost at most
\((4/3)\sqrt X(\tfrac12\log A_0+5)\) under GRH.
The zero at zero, when present, costs less than one.

On the new line the functional equation bounds the
logarithmic derivative in absolute value by
\(\log A_0+40+2\log(4+|t|)\). For example move the
gamma derivative by two using its recurrence, then
bound at \(3/2+it\) by the usual logarithm with
bounded remainder from the integral for the digamma
function. The absolute Euler derivative at \(3/2\)
is bounded by \(2\sum_{m\ge2}(\log m)m^{-3/2}<10\).
The kernel has modulus at most \(2/(1/4+t^2)\).
Integration gives a remainder below
\(100(\log A_0+100)/\sqrt X<1\).
Omitting powers and inert ideals costs at most
\(2\sqrt X\log X\) by summing over rational primes
up to \(\sqrt X\). Allow an additional \(\log A_0\)
for the ramified prime and omitted Euler factors.
These estimates give split oriented prime mass over
\(X/5\) and nontrivial bias below \(3.88\cdot10^{-20}\).

The rational proposal sampler from the earlier work
now accepts only split primes. Its unnormalized
rational prime mass exceeds \(X/10\). Ticket rounding
costs at most \(2\cdot1340/2^{96}\) in total variation.
The cap of \(2^{21}\) proposals, 64 independent strong
tests and up to 100 attempts at a nontrivial \(w\)
cost less than \(2^{-78}\) in total failure probability,
using the previous tail bound and \(21\cdot3^{-100}\)
for the additional attempts. Sampling \(w\) by raising
a uniform nonzero residue to \((\ell-1)/3\) selects
the two orientations equally. Fourier inversion over
at most six coordinates, omitting all primes dividing
either candidate and charging rounding, gives per-draw
error below \(2.83\cdot10^{-17}\). The prices use
\(10^{-16}\). This also bounds the event of a missing
label due to a sampled factor. The short bank has
no zero-norm loss on a target prime.

## Pivot budgets

Use 20 independent challenges with the supplied pivot.
For the full-width construction the error per CRT
word is at most \(2^{-128}\) on any two positions,
using 1,660,964,500 bytes total. For the short variant
the 20 oriented primes and their chosen roots of
unity require at most 960 bytes as pairs of 192-bit
integers. A table of 20 original and 720 adjusted
polynomials fits 38,480 bytes using two 26-byte
magnitudes per entry plus any needed sign bits.
All other costs including the sampler, word extraction,
gcd, root algorithm and verification are charged.

The draw count on a composite is dominated in the
reference law by a geometric variable of mean
\(m=1/(1-u)\) and second moment \(s=(1+u)m^2\).
Use a dummy one for primes and add 21 draws for the
first retained prime. For a variable \(D\ge1\) the
function \((D-1.5)^2\) is nondecreasing on integers.
Thus the variance is at most \(s-3m+9/4\) before
the joint law error. With \(L=21\) as a conservative
maximum and \(\delta=L\) times the per-word error,
add \(L\delta\) to the mean, \(L^2\delta\) to the
second-moment bound and \(3L^2\delta\) per ordered
pair of positions to the covariance bound. Apply
Cantelli at \(1.51S_0\) total draws. The integer cap
is **11,727,170**. A first prime lost to a norm zero
in the full schedule is charged separately by
\(40\cdot2^{-128}\) in addition to the marginal
approximation already covered by the conservative
total error allowance. More directly, the per-word
prime norm-zero probability is at most
\(2/N+2^{-128}<2\cdot2^{-128}\).

With the [TF28 20-moment supply model](binomial_bounds.py),
the chance of at least one prime is bounded below by
0.68836144. Charge any passing composite in the whole
mask by \(S_0(u^{20}+20\,\mathrm{TV})\). The two
schedules have any-false risk below 0.00222739 and
overrun below 0.00096533. The conditional lower
discovery estimate is **68.5168%** in either case.
This assumes that every requested root at a prime
is found in time. Verification of a proposed root is
necessary. Failure to find one by a time limit alone
cannot prove compositeness. No assumption about that
success rate has been measured at the target.

Charge one Lucas proof and one full independent
reproduction at 25.72159 T4-days each, and 76 days
for mask, draws, staging, extraction, retries and
interruptions. That gives 2.645585 seconds per
position. With an illustrative 1 ms for pivot lookup
per position, each combined challenge can take
**1.75138 seconds**. Reserving three modeled products
per challenge for verification leaves 1.73131 seconds
for all other per-challenge work. At two and three
times the historical product price the corresponding
remainders are 1.33223 and 0.93315 seconds. If one
tries three separate root attempts on the long-word
version, allow just 0.56372 seconds each after three
products at the original rate. At ±50% and ±100%
common rate shifts in the earlier equal-weight
independence sensitivity, subtracting 0.003193 from
the unfiltered estimates gives about 63.57% and
44.79%. The supply model matters even with a fast
solver.

### First sampled pivot comparison

An alternative uses 21 draws and keeps the first
with nonzero global label as pivot. Before the pivot
request a root on each zero label. Require a root for
each draw after the pivot with the correction above.
No pivot means every draw needs a root. On a surviving
composite any two rows of the local label matrix have
rank at most one. The four lines through zero in
\(\mathbb F_3^2\) give the bound
\((1+1/B)^{42}(4\cdot3^{-21}-3\cdot9^{-21})\)
before sampling error.

A sharper argument from independent review picks
\(p\) with nonzero multiplicity modulo three and any
other \(q\). Such \(p\) exists since \(N\) is not
a cube. Condition on the local unit flags, the labels
outside this pair, the sequence of global labels and
the pivot pair if present. Every remaining request
requires a specified pair, among three possibilities
on its global-label line. The finite parameterization
has local counts \((p-4,p-1,p-1)/3\) at a split
prime and \((p-2,p+1,p+1)/3\) at an inert prime.
Thus the largest conditional atom is bounded by
\(\rho=((B+1)/(B-4))^2/3\). Independence across
requests under the reference law gives a false-pass
bound \(\rho^{20}\) and a geometric bound on root
requests. A nonunit norm stops immediately.

For the draw count put \(a=(1+1/B)^2/9\).
Before the pivot there is at most probability \(a\)
of continuation still unpivoted and \(6a\) of pivot
activation, by fixing the other coordinates. After
it there are at most three allowed pairs, costing
\(3a\) in continuation probability. For the short
bank it suffices to track \(J_N,j_q\) alone, exactly
independent ternary variables in the ideal law. No
conditioning on a growing list is needed in the
small-bias argument. A passed zero before the pivot
requires both projections zero, and a pass after it
prescribes \(j_q\) from \(J_N\). A joint comparison
on two candidates needs at most four projections.

The dominating draw process has post-pivot moments
\(m_P=1/(1-3a)\), \(s_P=(1+3a)m_P^2\), and initial
moments
\[
 m_D=(1+6a m_P)/(1-a),\quad
 s_D=(1+2a m_D+6a(2m_P+s_P))/(1-a).
\]
Apply the same centered second-moment bounds to
draws and root requests separately, padding a zero
request count to one. The means are below 2.250001
and 1.500001. Caps of 2.265 draws and 1.51 roots per
position give a conditional lower estimate above
68.42%. At the nominal rate the two costs must satisfy
\(2.265 c_D+1.51 c_R\le2.645585\) seconds. The fixed
pivot removes the need for that extra draw allowance.

## Root construction and the missing speedup

For the [factor-free control](cubic_pivot_check.py),
write \(N-1=3^v m\) with \(3\nmid m\). At a TF28
prime the norm-one torus for \(\sqrt{-3}\) is cyclic
of order \(N-1\). For \(D\) of global label zero
let \(z=D/\bar D\) and \(d=3^{-1}\bmod m\). The
initial attempt \(u=z^d\) has error \(u^3/z\) in
the subgroup of order \(3^v\). When \(v=1\), that
error is already one. Otherwise the nonzero-label
pivot supplies a generator
\(G=(P/\bar P)^m\) of that subgroup. Extract digits
of the error exponent by powering to \(3^{v-1-i}\)
after all lower digits have been removed. The first
digit is zero because the error is a cube. For each
remaining digit \(a_i\), multiply \(u\) by
\(G^{-a_i3^{i-1}}\) and update the error. Then
\(Y=u+\bar u\) is a verified root. The diagnostic
solver processes the full label list up front. Its
tiny-grid exhaustive fallback was never used.

The congruence \(3^v\mid N-1\) forces
\(k=2^{1-n}\bmod3^v\). At \(v=18\) the only possible
multiplier is 214,133,575. At 19 there are none.
Thus \(m>(2^{n-1})/3^{18}\) on the target. Even the
initial inverse exponent is at least \((m+1)/3\),
so its bit length exceeds 332 million. This method
already consumes about 25.72 T4-days per query if
one prices just one full modular product per bit.
The actual extension-ring computation costs more.
The proof and replay are additional.

**Fixed short arguments.** For a new split prime ideal
of norm above \(2^{28}\) distinct from the pivot norm,
the ratio \(D/\bar D\) has valuation one at its own
prime. It cannot be a cube over \(\mathbb Q(\omega)\).
The depressed cubic is irreducible over the rationals,
has square discriminant and three real roots. This
also holds with two distinct sampled primes and a
single adjustment, including conjugate adjustment.
A repeated or exceptionally small random base is
outside this obstruction, with the sampling law
above still covering repetitions.

Write the cleared equation for a fraction \(a/b\)
as \(c(a^3-3ab^2)-h b^3=0\bmod N\). With a fixed
pivot both coefficients are below \(2^{203}\) in
magnitude, because \(c=4\operatorname{Norm}(D)\)
and \(|h|\le2c\). With a sampled pivot use 387 bits.
For \(\max(|a|,|b|)\le2^H,\ b\ne0\bmod N\), the
absolute cleared expression is below \(2^{3H+206}\)
in the fixed case. It cannot vanish over the integers.
Thus **\(H=110730866\)** is impossible, and the
sampled version excludes \(H=110730805\).
The [simultaneous lift](cubic_orientation.md) also
rules out ten common binary shifts with 128-bit
coefficients in either case. The gap bounds give
128,923,650 and 165,140,370, and the maximal totally
real subfield of the lifted radical has degree two
or less. It cannot contain a root of a totally real
irreducible cubic. Dense outputs and other algorithms
remain open.

**Fresh arguments.** With any fixed pivot and a fresh
uniform \(t\bmod p\), a rational field computation
with path-fixed constants encounters a different
obstruction. Over the algebraic closure,
\(z=z_*(1+ts)/(1-ts)\) is Möbius and \(z+z^{-1}\)
has degree two for each allowed fixed adjustment.
A rational output \(R(t)\) cannot satisfy
\(R^3-3R=z+z^{-1}\) identically, since the left map
has degree zero or a multiple of three. With \(M\)
multiplications or divisions the path output has
degree at most \(2^M\) by common denominators. One
path can therefore supply at most \(3\cdot2^M+2\)
successful inputs, after clearing denominators.
With at most \(2^b\) output paths, including every
exceptional branch and any output adjustment, multiply
this by \(2^b\). Here each path must have a rational
formula defined on its actual inputs. This rules
out high recall for small \(M+b\) on uniform fresh
arguments in that model. It leaves the fixed bank
and unrestricted integer algorithms outside its scope.

## Reproduction and measurements

~~~sh
/usr/bin/time -l nice -n 15 python3 -B cubic_moment.py
/usr/bin/time -l nice -n 15 python3 -B -c 'import cubic_moment as m; m.compare(correct=True)'
/usr/bin/time -l nice -n 15 python3 -B cubic_pivot.py
/usr/bin/time -l nice -n 15 python3 -B cubic_pivot_check.py
~~~

[Literal and ternary checks](cubic_moment.py) covered
10,836 arguments with 9,210 regular cubic cases, 386
further overlaps for the disjoint version and 580
repeated-factor checks. All 5,974 regular prime cases
passed the joint rule and all 5,924 eligible prime
cases passed the disjoint rule. There were 1,286
and 1,540 composite passes respectively. The extended
prime check originally omitted the sign on inert
primes. Correcting it gave agreement everywhere.
There were 12,078 sign and exponent patterns compatible
with the target residue class, 919,350 label vectors,
3,992 rank drops of one and 324 two-coordinate slices.

The first seeded grid with 25 TF64 positions lost
127 on a full gcd in both screens and in gcd-only.
Under the correction all three retained the same
19 primes as TF997 and no composites, 100% recall
and 1.31579× yield versus uniform. The joint screen
used 1,076 draws and 1,074 counts. The disjoint
screen used 1,842 draws and 1,839 counts. Factor-based
and input-only literal summation selected identical
sets. Uniform, TF997, gcd-only, joint literal and
disjoint literal took 0.147, 0.321, 0.682, 75.96
and 83.24 ms through proof and replay. Factoring
in the local reference took the totals to 12.54 and
2.72 ms for joint and disjoint respectively. The
seeded grid provides no measured gain over trial
division and no estimate of target recall.

[Pivot checks](cubic_pivot.py) covered 9,243 ordered
local pairs with three adjustments including 717
degenerate cases with simple roots. All 812 oriented
prime comparisons agreed, including 28 nonunits.
The diagnostic prime-ideal bank took 18,266 proposals,
1,557 strong tests and 39 attempts for the roots of
unity. The main price run built 441 polynomial pairs
of at most 387 bits in 0.1015 seconds including
sampling. Computing 84 labels at four raw target
multipliers took 5.85 ms in that run.

[Slow root control](cubic_pivot_check.py) retained all
19 primes and no composites for both pivot choices.
Under a fixed pivot it made 39 pivot lookups, 500
challenge label checks and 386 root requests, including
380 on primes, and applied 159 nonzero ternary
corrections. All 380 prime answers passed direct
verification. Suppressing correction in the sampled
pivot run lost nine primes and failed 123 of 380
individual prime requests. Fixed and sampled pivot
runs including proof and replay took 34.4 and 35.2 ms
before bank preparation. The common diagnostic setup,
including the additional 84 raw probes, cost 139.9 ms
and the fixed table another 1.48 ms. Uniform and TF997
took 0.123 and 0.198 ms on that run.

Apple M4, Python 3.14.6 and NumPy. The four reproduced
runs used 2.80 CPU seconds and 3.96 summed wall seconds,
peak RSS under 40 MiB per process. The preliminary
assertion, price revisions, first root comparison and
separate coverage check added about 1.54 CPU seconds.
No GPU, Colab, target-scale powering or new holdouts.
