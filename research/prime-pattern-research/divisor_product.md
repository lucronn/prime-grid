# Recovering one or two prime positions from a product of powers

## Protocol · 2026-12-17

Continue on the exact [word-sized sieve family](word_sigma.md).
Keep \(Q=18446735818782408707,\ s=112000000\),
\(H=Q2^s,\ B=2^{25}\), the same stride, block distribution,
TF25 mask and the first seven million survivors. Charge
the same reserve, setup, Lucas proof and independent
Fibonacci replay. No training or new ranking holdouts.

Try a single multiplicative observable
\[
 U(M)=\prod_{d\mid M}d^d,\qquad M=\prod_{j\ {\rm selected}} N_j,
\]
taken modulo \(Q^3P_1P_2\), with \(P_i=m_iQ^2+1\) the
first two distinct primes certified by a base-two
order witness for even \(2\le m_i\le4096\).
Use the number of factors of \(Q\) in \(U^{Q-1}-1\)
to infer one or two hits. Normalize the two auxiliary
components by its leading digit. Seek the product of
the tags
\[
 \left(N_j^{(P_i-1)/Q}\right)^{1/a_j}\bmod P_i,\quad
 a_j=(N_j+1)/Q\bmod Q .
\]
Use multiplicative matching to recover a singleton
or an unordered pair of distinct slots. Test at most
one index, the first of a unique match. An inference
on a block with no prime can spend a proof attempt.
Abstain on invalid units, zero tags or nonunique
matches. A prime always requires full proof and replay.

* Prove the identities with repeated factors and the
  full unknown cofactor. Bound aliasing simultaneously
  over all raw singleton and pair supports before
  learning any labels. Include the joint distribution
  of the block index at the auxiliary primes and at
  \(Q\). Try a character-sum bound and an elementary
  control. Bound all losses explicitly. Charge three
  or more primes as failure. Require a modeled lower
  estimate above 50% through proof and replay under
  the existing post-sieve moment hypothesis.
* On all odd integers through 4095 compare direct products
  to a decomposition into prime powers, and test all
  coprime input pairs through 127. Use the exact 108
  [TF7 blocks](word_sigma.py) with \(Q=11,23,47\)
  and all 554 subsets. Use the first two certified
  moduli as above for each small prime, extending the
  witness bases if a field has too few base-two choices.
  Compare direct full-product divisors with separate
  local products. Count guard failures, overflows,
  collisions, wrong proposals, prime recovery, misses
  and unproductive proofs. Test the collision bound
  by complete short character sums over auxiliary
  residues for distinct linear factors at fixed tags.
* Time the one-product strategy through actual proof
  and replay against first-hit uniform, TF97 and the
  preceding bisection with one retry on identical
  blocks. Include sieve setup, modulus generation,
  tag generation, decoding and discarded cases. On
  synthetic target-field tags test consecutive samples
  and end indices, singleton and pair recovery, at
  least one large prime-power exponent and the empty
  case without forming target powers. Report an
  operation and memory bound for seven million tags.
  Do not generate the full table.
* Challenge extraction by reducing the modular product
  to summatory or series calculations. Charge the
  literal index, the input cost for a separately
  factored approach and the number of arithmetic
  queries. Give no credit for an unimplemented fast
  coefficient or a free discrete logarithm.

### Additional checks after the first subset run

A prime-researcher review supplied a bounded streaming
state for disjoint products. Test it on the same 554
subsets against explicit full divisors, including the
empty product and invalid units. Time it as a separate
method and charge all leaf evaluations. Check whether
the extra state itself already supplies the ordinary
zero test. Add deliberately ambiguous singleton and
pair keys, and find a no-prime example that looks
like a hit to the multiplicative decoder. Check a
digit rank obstruction for its first normalized
component on a genuine prefix, distinguishing a
prefix oracle from the single full product.

For the character bound use all six small auxiliary
fields. Vary one common translate of the four offsets
\(0,1,2,3\) through each field and test the six
differences of matching-size subsets with disjoint
or overlapping supports, including all three ways of
splitting four positions into two pairs. Use inverse
weights \(1/(1+j)\bmod q\) and check all ten supports
of sizes one and two, comparing every pair of equal
size. For simulated target tags take offsets 0 through
511 and \(B-2,B-1\). Supply consecutive nonzero
affine residues at the field moduli using actual
progression slopes, and synthetic prime-position
local rows by the formula for primes. Use an unrelated
prime-power nuisance factor, testing the empty,
one-hit, two-hit and overflow outcomes. This exercises
decoding at the exact field sizes without labeling
any actual target candidate.

### Two rank tests after the arithmetic checks

Use the full seven-million-position product modulo
\(Q\) itself. Repeat the [binary crossing construction](word_sigma_rank.py)
with auxiliary primes minus one modulo \(R=(Q-1)/2\)
and a forced first power at offset one. Try to prove
rank at least \(2^{160}-1\) unconditionally despite
the unknown prime count. Check repeated factors,
the remaining cofactor at the forced offset, and
both sieve survival and size. Distinguish this raw
answer from the principal-unit projection used by
the decoder. For the latter try a separate unconditional
test for the first 13,671 survivors, forcing a known
singular factor at offset zero and two more on each
cross. Report the precise input promise of each test.

## How one product identifies the hits

Let \(A\) be the set of prime positions among the
selected inputs, \(t=|A|\), \(m=\prod_{j\notin A}N_j\),
\(C_0=\sigma_1(m)\bmod Q\), and \(a_j=(N_j+1)/Q\bmod Q\).
Require \(t=1\) or \(2\) for recovery. Guard against
any composite position with a zero divisor sum, any
\(a_j=0\), and any candidate divisible by an auxiliary
prime. The last two tests use only the progression.
The [previous bound](word_sigma.md) charges the first
event as failure without needing to detect it.

For coprime \(u,v\), writing \(\sigma=\sigma_1\),
\[
 U(uv)=U(u)^{\sigma(v)}U(v)^{\sigma(u)} .
\]
Expand each divisor as \(de\) with \(d\mid u,\ e\mid v\)
and collect both bases in \((de)^{de}\). This allows
repeated factors within each argument. Coprimality
after TF25 now gives
\[
 U(M)=U(m)^{\prod_{j\in A}(N_j+1)}
       \prod_{j\in A} N_j^{N_j\sigma(m)
          \prod_{k\in A\setminus\{j\}}(N_k+1)} .
\]

### Count and normalization

Compute \(T=U(M)^{Q-1}\bmod Q^3\).
Since \(N_j=-1+Qa_j\bmod Q^2\),
\(N_j^{Q-1}=1+Qa_j\bmod Q^2\). Raising a principal
unit to \(Q^{t-1}\) shifts the first digit by
\(t-1\) places. The \(U(m)\) term contributes one
modulo \(Q^{t+1}\). Each prime term contributes the
same first digit since \(N_j=-1\bmod Q\). Therefore
\[
 X=\frac{T-1}{Q^t}\bmod Q
   =-t C_0\prod_{j\in A} a_j\ne0 .
\]
Read \(t\) as the order of \(T-1\) through precision
three when \(T\ne1\). Three or more prime positions
give \(T=1\), so abstain. With zero primes the
valuation can imitate either count. The search
allows a full test on such a block. A proposal is
always checked deterministically.

### Two independent additive coordinates without logarithms

The [field search](divisor_product.py) found
\(P_1=4Q^2+1,\ P_2=222Q^2+1\) of 130 and 136 bits.
For each \(P\), it verifies \(2^{P-1}=1\bmod P\)
and \(\gcd(2^{(P-1)/Q}-1,P)=1\). Thus every prime
factor has a multiplicative group whose order is
divisible by \(Q^2>\sqrt P\), proving primality.
Put \(y_P(d)=d^{(P-1)/Q}\bmod P\). These values form
a group of order \(Q\), with addition represented by
multiplication and scalar multiplication by powering.
In particular \(y_P(de)=y_P(d)y_P(e)\).

For each field compute
\[
 Z_P=\left(U(M)^{(P-1)/Q^t}\right)^{t/X\bmod Q}\bmod P .
\]
The exponent on \(U(m)\) contains \(Q^t\), and the
other exponents contain \(Q^{t-1}\). Projecting and
then using \(X\) cancels their unknown common factor,
giving
\[
 Z_P=\prod_{j\in A} y_P(N_j)^{1/a_j\bmod Q}.
\]
For a single hit look up the two-component value in
the tags. For a pair, scan tags and look up the group
complement in the previously seen tags. Treat multiple
matching pairs as ambiguous, including collisions
between keys. The [decoder](divisor_product.py) performs
no discrete logarithms. The raw input to this decoder,
\(U(M)\bmod Q^3P_1P_2\), takes **458 bits**.

Auxiliary directions matter. Any homomorphism from
\((\mathbb Z/Q^h)^\times\) to an additive field
of characteristic \(Q\) kills the order-\(Q-1\)
part. The remaining cyclic principal units have a
one-dimensional quotient by \(Q\)-th powers for
\(h\ge2\). Every such tag is a scalar multiple of
\((d^{Q-1}-1)/Q\bmod Q\). After dividing by \(a_j\)
it gives the same value at every position.

## Simultaneous collision bound

The block index \(b\) is uniform across more than
\(2^{220192670}\) choices. Couple its residues modulo
\(QP_1P_2\) to the uniform distribution with cost
below \(2^{-128}\). Each raw \(a_j\) is an affine
function of \(b\bmod Q\) with nonzero slope. Each
\(N_j\) likewise depends affinely with nonzero slope
modulo both \(P_i\). The union cost of a zero input
or undefined tag over **all raw offsets** is at most
\(B(1/Q+1/P_1+1/P_2)<1.82\cdot10^{-12}\).

Fix \(b\bmod Q\) with all \(a_j\ne0\).
Compare distinct supports of the same size one or
two. Cancel common positions, leaving \(r=2\) or
4 distinct linear factors with exponents
\(\pm1/a_j\bmod Q\). At a fixed \(P\) equality of
the group tags means their product is a \(Q\)-th
power. Use exponents in \(1,\ldots,Q-1\), omitting
the roots themselves. The polynomial has \(r\)
distinct roots because \(P>B\), with multiplicities
nonzero modulo \(Q\).

Orthogonality for a multiplicative character of order
\(Q\) gives a trivial term at most \(1/Q\). For each
nontrivial character power the Weil multiplicative
character-sum bound with \(r\) distinct roots gives
absolute sum at most \((r-1)\sqrt P\). The polynomial
has a root of multiplicity coprime to \(Q\), as
required by the theorem. Thus the equality probability
is at most \(1/Q+3/\sqrt P\). For two active factors
with opposite exponents of equal magnitude the fractional
linear ratio is injective off its pole, giving the
elementary check \((P-1)/(PQ)\) or less.

The two auxiliary components are independent given
the fixed \(Q\)-residue in the coupled law. Sum their
product bound over
\(\binom B2+\binom{\binom B2}2\) comparisons.
The [rational calculation](divisor_tags.py) rounds
square roots down. Collisions cost at most
\(1.399\cdot10^{-9}\). Including invalid units and
the coupling error gives less than
**\(1.401\cdot10^{-9}\)**. Using all raw offsets
protects this calculation against subsequent sieve
selection and dependence of the hits on \(b\).
The estimate concerns recovery of the correct tags,
given the product. It does not estimate prime density.

## A streaming evaluator and its remaining cost

A [prime-researcher construction](divisor_product.py)
keeps \(\sigma\bmod Q^2\), \(T\), and
\(V_i=U^{m_i}\bmod P_i\). All three group elements
have exponent dividing \(Q^2\). For two coprime
chunks with sum residues \(s_1,s_2\), merge by
\[
 s=s_1s_2\bmod Q^2,\qquad W=W_1^{s_2}W_2^{s_1}
 \quad(W=T,V_1,V_2).
\]
The auxiliary projection for \(t\) hits is
\(V_i^{Q^{2-t}}\). Thus a state uses **586 bits**
with separate fixed-width components. The literal
291 TB index is avoidable. This space bound covers
the running state alone. It excludes the current
candidate, any work space used to calculate a chunk
and the decoding table. The direct control enumerates
a candidate's divisors. The sum component at a
singleton already solves the previous zero test.
Consequently streaming alone gives no speedup.

For a unit \(w=1\bmod Q\), define
\(L(w)=(w-1)-(w-1)^2/2\bmod Q^3\).
Expansion gives \(L(uv)=L(u)+L(v)\) on these units
and \(w=1+L(w)+L(w)^2/2\). The principal component
therefore satisfies
\[
 2L(T)=4\sigma_Q(M)-\sigma_{2Q-1}(M)-3\sigma_1(M)
 \pmod{Q^3},
 \qquad \sigma_k(M)=\sum_{d\mid M}d^k .
\]
This expresses one component using ordinary divisor
sums. Computing them by a full coefficient prefix
still requires expansion to \(M\). In the auxiliary
directions the same operation takes place in cyclic
groups, where the product formula avoids converting
to scalar logarithms.

### Checks and counterexamples

The [direct controls](divisor_product.py) matched
2,048 prime-power decompositions and 9,915 coprime
pairs. At \(q=11,23,Q\) the three-sum formula agreed
on 931, 979 and 1,024 odd unit inputs, respectively.
The product, factored merge and streaming calculation
agreed on the 554 toy subsets, treating invalid units
as abstentions. Of these, 193 contained a prime.
In priority order, 35 subsets had invalid tags and
26 more had composite zeros. There were 330 clean
empty subsets, 138 clean singletons, 23 clean pairs
and two clean overflows. Every clean support of size
one or two was recovered, with no collision among
these cases. The empty controls made no proposal.

A separate search found zero-prime false proposals
at \(85007\) and \(82756607=151\cdot709\cdot773\)
for \(q=11\). The latter satisfies the Lucas size
condition with \(s=10,\ k=7347\) and fails both
deterministic checks. Neither has a zero ordinary
divisor sum modulo 11. This is a failure of treating
the inferred count as a standalone certificate.
A duplicate-key test also distinguishes an ambiguous
pair from two identical keys yielding a unique pair.

The [field checks](divisor_tags.py) swept the six
toy auxiliary primes \(727,1453,12697,14813,8837,22091\).
All 126 complete character comparisons met the
bound, with maximum equality fraction 0.11081.
At the real moduli, 514 candidate residues from
the specified start with \(b=73\) supplied synthetic
prime rows. A nuisance factor \(43^{12345}\) tested
a repeated power. Eight supports including the ends
of the raw window, an empty case and an overflow
gave the expected outcomes. Decoding these eight
small tables took 481 ms on the optimized run.
The synthetic rows make no assertion about the
primality or TF status of those positions.

### Matched stopping controls

The 108 blocks below have 241 screened inputs and
77 primes in 60 positive blocks. The first four
methods stop after one proved prime or exhausting
their budget, as do the remaining two. The
single-product methods use the same answer and
decoding rule with different ways to compute it.

| Method | Full tests | Primes proved | Missed primes | Missed positive blocks | ms through replay |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform, first hit | 193 | 60 | 17 | 0 | 1.782 |
| TF97, first hit | 101 | 60 | 17 | 0 | 1.909 |
| Previous bisection, one retry | 68 | 60 | 17 | 0 | 25.139 |
| Full product divisors | 44 | 44 | 33 | 16 | 48.811 |
| Merge with exact sums | 44 | 44 | 33 | 16 | 29.758 |
| Streaming merge | 44 | 44 | 33 | 16 | 28.336 |

Bisection used 191 calls and 326 individual
evaluations. Full enumeration visited 3,652 product
divisors. The one-product methods had high yield
per test and lost 16 positive blocks. These are
finite arithmetic controls and noisy timings, with
no learned features, shuffled labels or holdout
selection. They establish no target throughput.

## Exact digit representations

The [rank bounds](divisor_product_rank.py) use the
[earlier crossing argument](word_sigma.md). Write
\(A_0=HJB,\ L=50000000,\ b=2^L x+r\). Use one
low digit and one high digit per 160-bit word.
Make each low digit zero modulo the TF25 primorial
above 41 and modulo the square of a sentinel prime.
For each coding prime \(p_i\) take
\(r_\epsilon=\epsilon_i-1\bmod p_i^2\). At the coded
position impose the diagonal residue
\((2\epsilon_i-1)A_0+p_i\bmod p_i^2\).
Each changed bit forces that position to equal
\(p_i\bmod p_i^2\). On the diagonal all positions
avoid the coding primes, since the relative offsets
shifted by \(\pm B\) are nonzero and too small.
Force the sentinel position to equal its own
sentinel prime modulo its square on every cross.

Choose both distinguished offsets zero and one
to survive TF25. Their joint probability exceeds
0.04453511 under uniform sieve residues. Full-block
shortage costs at most 0.000250787. The revised
[Lucas certificates](word_sigma_rank.py) accept an
order parameter and count, retaining the previous
defaults. Each auxiliary modulus is below \(2^{80}\).
Even allowing 162 squares and a further 64-bit
modulus, the low CRT uses fewer than 50 million
bits. On every diagonal the remaining high parameter
has at least \(2^{167826684}\) consecutive choices,
even with 90,000 additional forced primes of at most
26 bits. This dominates both the square-root bound
and the sieve period by more than 128 bits.

### The full root, raw residue

Put \(R=(Q-1)/2\). Use 161 distinct primes of the
form \(p=aR-1\) with \(a\) even, the largest
\(a=7644\). Put the sentinel at one and the coding
position at zero. All these primes avoid \(0,\pm1\bmod Q\).
Make the low digits zero modulo \(R\), and choose
the common residue of \(b\bmod R\) to put all the
least nonnegative residues \(-N_j\bmod R\) and also
\(N_1\bmod R\) at least \(2^{35}\). Each is affine
with nonzero slope, so \((B+1)2^{35}<R\) suffices.

On a diagonal divide out the unique sentinel factor
\(p_*\) at offset one. For every resulting integer
\(n\), including the cofactor \(N_1/p_*\), the
residue \(-n\bmod R\) is at least \(2^{35}\).
Each possible divisor is coprime to the free slope,
including at the sentinel after division by \(p_*\)
because its original valuation was exactly one.

For \(\sigma(n)=0\bmod R\), a local exponent one
requires a prime \(-1\bmod R\). This cannot be the
entire \(n\). Exponent two is impossible since
\(R=2\bmod3\) and \(R>3\). All higher exponents
at screened positions have a cube divisor \(p^3\)
with \(p>B\). With \(D=2^{166096405}\), the first
case has a small divisor at most \(D\) congruent to
\(-1\) or \(-n\bmod R\). A harmonic progression
bound including the first term in the latter class
gives loss at most
\[
 B\left(2^{-35}+\frac{2(1+\log D)}{R-1}+2^{-127}\right)
 <0.001815 .
\]
The cube loss is at most
\(B(1/(2B^2)+2^{-128})<1.491\cdot10^{-8}\)
by summing \(p^{-3}\) and rounding once per possible
base below the cube root. These bounds cover every
screened offset without specifying which seven million
will be selected. Each row retains more than 0.04247
probability of all requirements, enough for existence.

On the diagonal write \(M=p_*m\). Then
\(U(m)^{p_*+1}=1\bmod Q\) since \(Q-1=2R\mid p_*+1\).
The order of \(p_*\bmod Q\) is divisible by \(R\),
and \(R\nmid p_*\sigma(m)\). Consequently
\(U(M)=p_*^{p_*\sigma(m)}\ne1\bmod Q\).
On every cross two distinct first-power factors
have divisor sums divisible by \(Q-1\). The product
identity forces \(U(M)=1\bmod Q\). Subtracting the
all-ones matrix leaves a nonsingular diagonal, giving
rank at least **\(2^{160}-1\)** over \(\mathbb F_Q\)
for the literal raw residue on eligible full blocks.

### The projected answer, prefix only

The decoder discards the preceding raw residue when
forming \(T\). For the projected test use 162 primes
\(p=aQ-1\), largest \(a=7692\). Put the sentinel at
zero and code at one. Use 161 coding bits of even
parity to obtain \(2^{160}\) words of minimum distance
two. Each off-diagonal therefore has at least three
singular first powers, making \(T=1\bmod Q^3\).

For each \(1\le j<90000\) force a distinct prime
between \(B\) and \(2B\) on the diagonal. At zero,
remove the sentinel \(p_*\) before testing for another
singular factor. Its cofactor equals \(1\bmod Q\),
so if it has a factor \(-1\bmod Q\), the smaller
member of the pair is also \(-1\bmod Q\). It cannot
have a further \(p_*\). For the other positions the
[shared-divisor bound](word_sigma.md) applies unchanged.
The chance of too few prefix survivors is below
0.000666 and the divisor loss is below 0.000002902.
Joint slack exceeds 0.04361 on each diagonal.

Thus the product of the first 13,671 survivors has
exactly one singular prime factor on each diagonal,
with \(Q^2\nmid p_*+1\). The formula for \(X\)
applies to this factor and the remaining cofactor,
giving \((T-1)/Q\ne0\bmod Q\). The crossed value
is zero. Both offsets are among the queried survivors
and the sentinel forces the preceding left branches
on the old bisection schedule. This proves rank
**\(2^{160}\)** for that first digit on the prefix.
Direct small tests verified 447 raw and 480 projected
diagonal/cross pairs.

Both results concern exact linear digit representations.
The projected proof applies to a prefix. The full
raw residue carries information the normalized decoder
can discard. Efficient extraction of just the three
projected components at the full root remains open,
as do nonlinear and low-error methods.

## Conditional odds and full price

Use the [same conditional binomial moment hypothesis](word_sigma.md)
on the first \(h=7000000\) TF25 survivors after there
are enough survivors. For a realized prime count \(n\),
the indicator for exactly \(k\) hits has the formal
inclusion-exclusion expansion in \(\binom nj\) with
coefficient \((-1)^{j-k}\binom jk\), \(j\ge k\).
Stopping an odd number of terms past \(k\) gives a
lower bound by the binomial partial-sum identity.
Stop at 20 for \(k=1\) and at 19 for \(k=2\).
Combine coefficients of the same order before applying
the lower or upper moment according to sign.

This gives **53.93922%** before losses. Subtract the
old unconditioned shortage and false-zero estimates
0.000250787 and 0.000418840, the new tag loss and
the \(2^{-128}\) draw limit. The conditional lower
estimate is **53.87226%** if evaluation fits. The
previous bisection estimate was 60.80275% with all
hit counts supported. The independent two-point
rate mixtures with relative half-widths 0.25, 0.5
and 1 give 52.26%, 47.39% and 27.78% through two
hits after the same losses. The low-error mathematical
tag bound does not establish the prime-count model.

Generate initial residues of \(k\) once, then advance
the raw \(N_j\bmod P_i\) and \(a_j\bmod Q\) by
constant additions. The 4 MiB TF25 bitmap identifies
the selected slots. Allow all invalid-unit checks,
two powers per stored key, one \(Q\)-inverse per
key, and for pair search two auxiliary inverses,
two products and a dictionary probe per key. The
power exponents are strictly below the respective
\(P_i\). Ordinary binary powering costs at most
3,724,000,000 small modular products in total for
all tag powers. A packed two-residue record with
a four-byte offset takes 38 bytes, 266 MB for
seven million records. One can sort the list and
use binary searches with at most 23 comparisons
per lookup, checking adjacent duplicates. An in-memory
Python dictionary has higher overhead. The synthetic
benchmark does not measure a seven-million-key table.

At the old historical rate each Lucas or independent
Fibonacci path costs 42.771 T4-days. Charge one
of each even on a run without a prime, plus 76 days
and 1 ms per raw position. For the single product
including all preparation and decoding the allowances
at one, two and three times the historical product
price are 203.31958, 117.77752 and 32.23546 days.
These are 2.50954, 1.45371 and 0.39788 seconds per
selected position. The corresponding 24-query
allowances were 8.47165, 4.90740 and 1.34314 days
each. Query counts alone do not determine a speedup.
For example, re-evaluating a geometrically decreasing
prefix by scanning its leaves can cost less than
three whole-block scans across bisection. Retaining
leaf sums would already reveal the zeros directly.

The tested implementation still needs the divisor
sums or every divisor at a leaf. The 458-bit answer
and bounded streaming state give no demonstrated
decrease in discovery time. Keep 605,555 T4-years
for uniform testing on this progression and about
325,000 T4-years for the earlier TF28 strategy, both
at a modeled 50% through one replay before operational
overhead. There is no qualifying discovery.

## Reproduction and next test

~~~sh
nice -n 15 python3 -B divisor_product.py
nice -n 15 python3 -B divisor_tags.py
nice -n 15 python3 -B divisor_product_rank.py
~~~

Apple M4, Python 3.14.6 and NumPy, one low-priority
core. The final stream, tag and rank runs plus the
separately measured principal projection checks used
6.85 summed wall seconds and 4.36 CPU seconds.
The first direct control, slower prime-power loop
and independent projection calculation added 17.43 s
wall and 12.45 s CPU. Together 24.28 s wall and
16.81 s CPU, peak RSS 41,271,296 bytes, plus
development, counterexample searches and agent checks.
The revised prime-power loop accumulates one exponent
before powering and reduced the tag run from 10.99
to 1.25 CPU seconds. No GPU, Colab, full target
powering or fresh holdouts. Two prime-researcher
agents independently derived the product projections,
tag costs and collision bound. Their streaming and
rank arguments were checked on the stated grids.

**Next test.** Eliminate the leaf divisor lists by
evaluating the quotient at \(M\) and \(M-1\) of
the summatory product
\(\prod_{d\le x}d^{d\lfloor x/d\rfloor}\), skipping
nonunits of the chosen component. The ratio is exact
on unit inputs. Test whether complete periods, finite
differences and a hyperbola split can reduce the
residual work. Charge the endpoint representation,
inversions and special handling at nonunits. Reject
an algorithm that enumerates the square-root range
or a full auxiliary period.
