# A word-sized divisor sum on a randomized progression

## Protocol · 2026-12-17

The [previous character](jacobi_order.md) has a large
conductor and a 17 MB answer. Move the conductor into the
step. Choose a 64-bit safe prime \(Q=2R+1\) and use
\(\chi(d)=d\bmod Q\). The corresponding coefficient
is \(\sigma_1(N)\bmod Q\). Test the hypothesis that
the coefficient of a product of screened candidates
can detect a prime with low risk of any false positive.
Investigate both the cost of extracting the answer and
the width of a binary digit recurrence. The known
5,174,685 unresolved positions in the earlier TF28
study have a different step. Keep their price separate.

### Choices before controls

A short search for \(R=t2^{32}+1\) with a Proth
certificate and \(Q=2R+1\) gave \(t=2147482687\),
\(Q=18446735818782408707\). Trial division and a
Legendre condition gave \(C=33554527\). Verify both.
Take \(s=112000000,\ H=2^s Q,\ K=2^{220192744}\),
\(B=Y=2^{25}\), and \(J\) the odd primorial through
41. Let \(k_0\) be the least integer at least \(K\)
with \(Hk_0-1=C\bmod J\). Use all full blocks
\[
 N_{b,j}=H(k_0+J(Bb+j))-1,\qquad 0\le j<B,
 \quad k_0+J(Bb+j)<2K.
\]
Sample the block index uniformly. Sieve through \(Y\).
If at least seven million positions survive, take the
first seven million. Otherwise count failure. Price a
zero at the root followed by bisection, one complete
[Lucas proof and independent Fibonacci replay](inverse_block.md).
Include a restart option after one false proposal.
Use 76 days of reserve and one millisecond per raw
position, charging all additional costs to the query
budget. Recompute the [20-moment model](theta_block.md)
at TF25 and report common-rate sensitivity. Target
a conditional chance above 50% and an unconditional
probability below 0.001 for any false zero. Reject
a target improvement without a timed affordable evaluator.

* Show that only primes congruent to minus one modulo
  \(Q\) to odd exponent can cause a zero. Use the
  entire block distribution for the small-divisor bound.
  Check disjointness, size, pairwise coprimality,
  sieve count variance and the shared Lucas witness.
  For validation, compare direct divisors with local
  products on all odd integers through 4095 for
  \(Q=11,23,47,107,167\), guarding the order
  hypothesis explicitly. Count failures when it is
  dropped. Independently check coefficient extraction
  by the pentagonal recurrence up to 2047.
* Use toy \(Q=11,23,47\), powers \(s=6,7,8,9\),
  \(H=Q2^s,\ J=5,\ N=2\bmod5,\ B=4,\ Y=7\).
  Keep the first 24 complete blocks for each pair
  starting from the first positive allowed multiplier.
  Require \(4(N+1)<2^{3s}\) throughout and deduplicate
  overlapping candidates before evaluation by dropping
  overlapping blocks in this order. Compare all
  screened positions, extra TF97, direct divisor
  sums and an aggregate bisection with at most two
  proposals. Charge preparation, proof and replay.
  Check all subsets using the full product's divisors
  on tiny cases or independent product factorizations.
  Compare any false zeros to explicit small divisors.
  Record the trial counts, recall and lost blocks.
* Challenge a bounded-width linear digit algorithm
  even after screening. At the fixed offset \(j=0\),
  split the block index after 50 million low bits.
  Seek a triangular minor of dimension \(2^{160}\)
  using 160 certified primes \(P_i=-1\bmod Q\)
  of at most 80 bits. Use a diagonal of the form
  \(Cw^2\), ensuring every crossed entry survives TF25.
  Verify exact CRT inequalities and test small
  triangular grids, including crossed valuations.
  Distinguish a lower bound for the entire family
  from one for a single randomly drawn block.

These are mathematical and arithmetic tests on
deterministic grids. There is no fitting, probabilistic
ranking or consumption of confirmation sets.

### Stronger rank test after the block controls

The proposed square diagonal concerns individual inputs.
For an actual bisection query, try forcing a zero in the
second part and a nonzero product in the first. Fix a
sentinel at offset 90,000 with an extra prime \(P_*\).
Require the first 90,000 raw positions on each diagonal
to have known proper factors between \(2^{25}\) and
\(2^{26}\), one per position. Bound all remaining
false zeros after these CRT conditions, including the
terms sharing a forced factor. Require at least seven
million survivors overall, both the anchor and sentinel
screened in, and the sentinel inside the first 27,343
survivors but outside the first 13,671. All crossed
queries must be reached. Check the triangular algebra
on small explicit grids and the dimension conditions
with integer and rational arithmetic on the target.
A failure of these tests would retain only the weaker
single-position claim if independently proved.

## Why the coefficient fits in eight bytes

The [arithmetic checks](word_sigma.py) verify
\(R=9223367909391204353\) by
\(3^{(R-1)/2}=-1\bmod R\) and the Proth size bound.
For \(Q=2R+1\), \(2^R=-1\bmod Q\) and
\(\gcd(2^2-1,Q)=1\). Each prime divisor of \(Q\)
therefore has order of two divisible by \(R>\sqrt Q\).
This proves \(Q\) prime. We also check \(C\) prime,
\(C=7\bmod8,\ C=2\bmod5\) and \(C^R=-1\bmod Q\).
The last condition was chosen for the original square
construction. The stronger argument below needs only
the fixed residue, coprimality and Lucas condition.

Write \(\sigma\) for the sum of divisors. For the product
\(M\) of any subset of the screened positions,
\[
 D(M)=\sigma(M)\bmod Q
 =\prod_{p^e\parallel M}(1+p+\cdots+p^e)\bmod Q.
\]
Every prime position gives a zero because \(N+1=0\bmod Q\).
Each prime power belongs to only one position, by
coprimality below. Thus \(e+1< R\). For \(p=1\bmod Q\)
the local sum is \(e+1\), and at zero it is one.
Otherwise it vanishes exactly when the order of \(p\)
divides \(e+1\). Since \(Q-1=2R\), the only possibility
is **\(p=-1\bmod Q\) with \(e\) odd**. The criterion
applies even to repeated prime factors. It gives an
exact one-sided exclusion on each queried subset.

The [prior character](jacobi_order.md) required a large
base-five logarithm and a 17,034,981-byte output. Here
the character value is one ordinary residue. With
\(E(x)=\prod_{j\ge1}(1-x^j)\),
\[
 D(M)=[x^M]\frac{-xE'(x)}{E(x)}\pmod Q .
\]
The coefficient has a familiar ordinary generating
function, but literal division uses a prefix up to
\(M\). The numerator and denominator are sparse by
Euler's pentagonal identity.

## Block supply and the unconditional error budget

Consecutive multipliers differ by \(J=152125131763605\).
Since \(K\le k_0<K+J\),
the number of full disjoint blocks
\[
 W=\left\lfloor\frac{2K-k_0+J-1}{JB}\right\rfloor
 >2^{220192670}.
\]
All indices are distinct. From the bounds on \(Q\)
and \(k\), \(2^{332192807}\le N<2^{332192809}\).
The [integer log bounds](word_sigma.py) give exactly
100 million decimal digits for every position. Draw a uniform
block by rejection on the bit length of \(W-1\).
Capping at 128 draws costs at most \(2^{-128}\).
This is about 27.53 MB per draw. Count the work of
obtaining the initial residues against all trial primes
and constructing the sieve in the selection budget.

Every input is coprime to \(2QJ\). A prime dividing
two surviving positions would have to divide \(j-j'\)
for distinct offsets with distance below \(B\), which
the sieve excludes. All positions are \(2\bmod5\) and
\(4(N+1)<2^{3s}\). The [parameter-three Lucas
certificate](inverse_block.md) therefore applies. After
a trace pass all prime factors are congruent to one of
the two signs of one modulo the full two-part of \(N+1\).
At most two factors are possible. The centered difference
and discriminant check settles the two-factor case.
The independent Fibonacci replay reconstructs both
possible differences. Both paths are deterministic.

### Sieve count

Let \(P=\prod_{41<p\le B}p\) over primes. The
[floor-quotient recurrence](cf_sieve.py) counts
2,063,688 odd primes through \(B\) and bounds the
bit length of the entire odd primorial by 49,323,715.
The distribution of \(b\bmod P\) differs from uniform
by less than \(P/W<2^{-128}\) in total variation. At
each of these primes the forbidden offset is uniform
and independent under the uniform residue law, since
\(HJB\) is a unit. The survival density \(\rho\)
satisfies
\[
 0.21365508<\rho=\prod_{41<p\le B}(1-1/p)<0.22826339.
\]
Use the [existing bounds](cf_sieve.md) \(0.062<V_{26}
<1/16\) for all odd trial primes through \(2B\),
remove the primes of \(J\), and bound the upper-band
product below by \(1-1894120/B\).

For a window of \(t\) offsets, the count has mean
\(t\rho\) and variance at most \(t\rho\). In the
[second-moment proof](overlap.md) the pair probability
at distance \(h\) is
\(\prod_{p\mid P}(1-2/p)
 \sum_{d\mid(P,h)}\prod_{p\mid d}(p-2)^{-1}\).
Sum with weights \(2(t-h)\), using
\(2\sum_{0<h<t,\ d\mid h}(t-h)\le t^2/d\).
The product becomes \(t^2\rho^2\). The full mean
exceeds 7,169,074, so Chebyshev plus the finite
endpoint error bounds the probability of fewer than
seven million survivors by **0.000250787**.

### False zeros

A composite with a zero has a proper prime divisor
\(p=-1\bmod Q\). If \(p>\sqrt N\), its complementary
divisor is \(1\bmod Q\). In either case there is
\(1<d\le D=2^{166096405}\) congruent to one of
these two signs. Count all such integers, including
composite divisors. Across a uniform block and a
uniform raw offset, \(Bb+j\) is uniform in a contiguous
interval of length \(WB\). A possible \(d\) is
coprime to \(HJ\), hence its probability is bounded
by \(1/d+1/(WB)\). With \(d=aQ\pm1,\ a\ge1\),
\(1/d\le1/(a(Q-1))\). A union bound over the raw
positions, using the mean count, gives
\[
 \Pr(\text{any false zero in the block})
 \le 2B\left(\frac{1+\log D}{Q-1}+\frac{D}{WB}\right)
 <0.000418840.
\]
This argument counts false positives before imposing
TF25 and the seven-million cutoff. It does not need
a random-prime model. It makes no guarantee for a
particular fixed block. Conditional on obtaining enough
survivors, divide by at least \(1-0.000250787\) if a
conditional error bound is desired.

## An exact obstruction on a query that the search reaches

The [rank audit](word_sigma_rank.py) strengthens the
initial square-diagonal proposal. A single \(Cw^2\)
would have nonzero \(\sigma\bmod Q\) since \(C\ne-1\bmod Q\).
For the actual prefix of survivors use forced factors
and a counting argument instead. Both the coefficient
and its vanishing bit on a reached query have very
large separation rank in the block index. The proof
uses the same finite family, sieve and seven-million
schedule as the probability computation.

Take \(L=50000000\), \(A=HJB\), \(j_*=90000\).
Split \(b=2^L x+r\) into high and low digits. We will
choose \(2^{160}\) values each for \(x\) and \(r\).
The first 13,671 survivors include offset zero on
every cross. Their product has nonzero coefficient
exactly on the diagonal. The search issues the
corresponding query on every cross.

### Certified auxiliary primes and low digits

Use 161 distinct primes \(P_i,P_*=-1\bmod Q\),
each below \(2^{80}\). The code enumerates
\(p=aQ-1\) for even \(a\). A base-two check filters
proposals. To prove primality, find \(z\) with Lucas
traces \(V_{p+1}(z)=2\bmod p\) and
\(\gcd(V_a(z)-2,p)=1\). At a prime divisor \(\ell\),
a root of \(X^2-zX+1\) then has order dividing \(p+1\)
and not dividing \(a\), hence divisible by \(Q\).
Frobenius fixes the root or inverts it, so
\(\ell\ge Q-1>\sqrt p\). This certifies every modulus,
with largest \(a=7660\).

For a binary word \(\epsilon\) of length 160 use the
Chinese remainder theorem to choose \(0\le r_\epsilon<2^L\).
Require zero modulo \(P\) and \(P_*^2\) and impose
\[
 r_\epsilon=\epsilon_i-1\bmod P_i^2 .
\]
The modulus has at most 49,349,475 bits. All low
digits give the same sieve pattern within each fixed
high row since \(P\) contains every variable sieve
prime. The primes of \(J\) always leave the same
nonzero residue \(C\).

### High digits and the off-diagonal zeros

For row \(\epsilon\) take \(b=2^L x_\epsilon+r_\epsilon\).
On this diagonal block impose the congruences
\[
 \begin{aligned}
 N_{b,0}&=(2\epsilon_i-1)A+P_i\bmod P_i^2
                 &&(1\le i\le160),\\
 N_{b,j_*}&=P_*\bmod P_*^2,\\
 N_{b,j}&=0\bmod p_j &&(0\le j< j_*).
 \end{aligned}
\]
Here \(p_j\) are distinct primes in \((B,2B)\).
There are 1,894,120 available. These congruences
in \(x_\epsilon\) have invertible slope \(2^L A\).
Use only high digits with all low replacements inside
the interval. After fixing these conditions there are
at least \(2^{167826908}\) consecutive choices for
the remaining progression parameter, since
\[
 220192670-L-160\cdot161-26\cdot90000-2=167826908 .
\]

Replace \(r_\epsilon\) by \(r_\delta\). For every bit
that differs, the change in \(N_{b,0}\) modulo \(P_i^2\)
is \(A(\delta_i-\epsilon_i)\). Thus the new anchor is
\(P_i\bmod P_i^2\). The first power of that prime
kills its divisor sum. On the diagonal no \(P_i\)
divides any position in the block since
\(j\pm B\) is nonzero with magnitude below \(2B\).
The sentinel \(j_*\) retains its first power of
\(P_*\) on every cross. On the diagonal, \(P_*\)
divides no earlier position. The high rows are
distinct since \(N_{2^L x_\epsilon,0}\) modulo
\(P_i^2\) is \(\epsilon_i A+P_i\).

### Existence of suitable diagonals

It remains to obtain nonvanishing and enough survivors
on every diagonal. Fix a row and vary the remaining
parameter uniformly over its interval of length \(T\).
The free coefficient of \(N_{b,j}\) is a unit at
all sieve primes above 41. Its residue law modulo
\(P\) is within \(2^{-128}\) of uniform.

* Under uniform sieve residues, simultaneous survival
  of offsets zero and 90,000 has probability at least
  \(\rho^2(1-1/41)>0.04453511\). The local ratios to
  independent survival are at least \(1-1/(p-1)^2\),
  and \(\sum_{m\ge42}m^{-2}<1/41\).
* The full-block shortage costs at most 0.000250787.
  The mean count in offsets \(0\le j<90000\) lies
  between 19,228.95 and 20,543.71. Variance at most
  the mean and Chebyshev bound the cost of being
  outside \([13671,27342]\) by 0.000665041.
* Each of these 90,000 positions is composite on the
  diagonal by its assigned prime. A zero again implies
  a divisor \(1<d\le D\) in the two sign classes.
  The only possible common prime of \(d\) and the
  free slope is \(p_j\), which divides that slope
  just once. Other assigned primes divide positions
  at distinct offsets at distance below \(B\).
  In the coprime case the old harmonic estimate works.
  In the shared case write \(d=p_j f\). Divisibility
  now costs at most \(1/f+1/T\), with
  \(f=\pm p_j^{-1}\bmod Q\). The first positive
  representative is at least \((Q-1)/p_j\), and
  subsequent terms are spaced by \(Q\). Put
  \(U=1+\log D\). The full diagonal loss is at most
  \[
  j_*\left(\frac{2U}{Q-1}
        +2\left(\frac{2B}{Q-1}+\frac{U}{Q}\right)
        +\frac{D}{T}\right)<0.000002902 .
  \]
  The rounding term counts at most \(D\) distinct
  integers \(d\) across the two cases at each position.

Together these leave more than **0.04361** probability
in each row. Choose one suitable high index per row.
Existence is needed separately, so the number of rows
does not multiply the error. This strengthens the
original triangular design to a diagonal matrix.

### Consequence and scope

On every cross the sentinel is a zero at a survivor
rank in \([13672,27343]\). The root and the first
eight queried left halves all return zero, because
\(\lfloor7000000/256\rfloor=27343\). The ninth left
query is precisely the first 13,671 survivors. On
the diagonal they are among the first 90,000 raw
positions, all with nonzero coefficients. On each
off-diagonal the surviving anchor gives a zero.
Thus the coefficient matrix and the indicator of a
nonzero answer each have rank \(2^{160}\) over
\(\mathbb F_Q\). The complementary bit has rank at
least \(2^{160}-1\) by subtracting the all-ones
matrix. The same argument works for the anchor alone.

A linear digit calculation with width \(w\) across
this cut sums at most \(w\) products of a high part
and a low part. Its rank cannot exceed \(w\).
Consequently an exact such representation over the
entire scheduled family requires enormous width,
even on blocks satisfying the size cutoff. This
does not lower-bound arbitrary nonlinear algorithms,
an evaluator given separate information at the cut,
or an approximation allowed to fail on rare indices.
The construction is deliberately exceptional. The
small physical CRT checks used 42 rows and 1,092
entries, verifying 2,658 forced first powers. These
check the crossing algebra. The interval and
probability bounds prove the target-size existence.

## Small controls and interpretation

The [control program](word_sigma.py) matched all 2,047
positive pentagonal coefficients to trial divisors.
The five small fields gave 10,240 local checks, with
304 zeros. All 10,211 cases satisfying the order guard
matched the criterion. Of the remaining 29, there were
18 mismatches. For instance \(\sigma(3^4)=121=0\bmod11\)
even though \(3\ne-1\bmod11\). A full order-five
geometric sum vanishes.

Of 288 proposed toy blocks, 113 failed the proof size
condition and 67 intersected previously retained blocks.
The remaining 108 gave 241 TF7 survivors and 77 primes
in 60 blocks. Every one of the 13 composite zeros had
a proper divisor in the two predicted sign classes.
All 554 subset sums agreed by direct product-divisor
enumeration and independent local factorization. Every
label also matched the two deterministic tests.

| Method | Full tests | Primes proved | Prime blocks missed | Time through replay, ms |
| --- | ---: | ---: | ---: | ---: |
| All survivors | 241 | 77 | 0 | 1.666 |
| TF97 | 125 | 77 | 0 | 1.781 |
| Individual divisor sums | 90 | 77 | 0 | 16.249 |
| Stop at first prime per block | 193 | 60 | 0 | 1.428 |
| TF97, first prime | 101 | 60 | 0 | 1.283 |
| Bisection with one retry | 68 | 60 | 0 | 26.249 |

The first three methods kept all primes. Individual
screening gave \(241/90=2.68\) times the yield per
full test at much higher total cost. Bisection made
191 queries by recomputing 326 individual divisor sums
and sent eight composites to proof. All three methods
stopping after the first prime skipped 17 other primes.
In the initial run the all-survivor and bisection times
were 2.232 and 20.143 ms. The final run added both
matched stopping controls and explicit product-divisor
enumeration to the audit. Timings are descriptive for
these tiny inputs. Exhaustive finite checks have no
sampling error on their stated grids. They give no
target-scale speed estimate.

## What would have to be computed

Condition on sufficient sieve supply. For the first
\(h=7000000\) survivors assume the [previous
binomial-moment bounds](theta_block.md) through 20
with sieve depth 25. This is an explicit hypothesis
on the selected positions after sieving. Use the
project's rounded density constant 1.7810724 as
part of the model, with lower and upper rates
\[
 p_-=\frac{1.7810724\cdot25}{332192809},\qquad
 p_+=\frac{1.7810724\cdot25}{332192807}\frac Q{Q-1}.
\]
Above \(B\), other than \(Q\), different offsets
have distinct forbidden block residues. For each
order \(j\) the local product correction lies between
\(1-j^2/(2(B-j))\) and one, with first-order
correction exactly one. Use the lower rate and
correction on positive terms of inclusion-exclusion
and the upper rate on negative terms. This bounds
the modeled chance of at least one prime below by
60.86971%. Subtracting the unconditioned shortage,
false zero and draw-cap probabilities gives **60.80275%**
if the selector and both proofs fit. A common rate
mixture with equal weights at offsets of \(\pm25\%\),
\(\pm50\%\) or \(\pm100\%\) gives 59.72%, 56.42%
or 42.28% after those losses under the corresponding
independent models. The interval counts and false
zero bound are rigorous. The prime supply, priority
and achievable timing remain unverified.

The two proof procedures each cost at most
\(2\cdot332192809-112000000+4=552385622\) large
modular products for their ladders. Count the initial
arithmetic, discriminant and integer square root,
logging and retries separately in the reserve or
selection budget. At [historical T4 speed](LEDGER.md)
of 6.6899224 ms per product this gives 42.771 days
per proof or replay. Direct testing would require
5,171,233 trials at the independent median plus one
replay, **605,555 T4-years** before extra overhead.
The earlier TF28 projection is still the better
direct price at about 325,000 T4-years.

One root query and at most 23 halves suffice to
isolate a zero. Reserve 76 days plus 1 ms for each
of the 33,554,432 raw positions, then deduct proof
and replay. The budget includes generation of the
random interval, sieving with the 4 MiB bitmap,
building any product, coefficient extraction and
recovery, including work discarded in the process.

| Relative modular cost | Seconds per selected position | Days per query for 24 queries | Days per query with one complete retry |
| --- | ---: | ---: | ---: |
| 1 | 2.5095 | 8.4716 | 3.3448 |
| 2 | 1.4537 | 4.9074 | 0.6716 |
| 3 | 0.3979 | 1.3431 | Over budget |

A full retry deletes the composite and starts over,
charging 48 queries and three full test paths. The
probability estimate already counts any false zero
as failure and takes no credit for that retry. The
literal root index alone occupies about 291 TB. The
current trial-divisor evaluator takes order \(\sqrt N\)
per input, and the tested formal recurrence expands an
exponential prefix. Neither supplies the priced oracle.
The smaller output is a mathematical reduction only.

## Reproduction and decision

~~~sh
nice -n 15 python3 -B word_sigma.py
nice -n 15 python3 -B word_sigma_rank.py
~~~

On an Apple M4 with Python 3.14.6 and NumPy, one
low-priority core, the final runs took 0.81 and
1.03 s wall, 0.66 and 0.62 s CPU. The first control
run added 0.58 s wall and 0.43 s CPU, giving 2.42 s
summed wall and 1.71 s CPU on the three reported runs.
Peak RSS was 40,566,784 bytes, plus separate development,
parameter selection and agent checks. No GPU, Colab,
large candidate powers or new holdouts. Prime-researcher
agents independently checked the local orders, shortfall,
conditional model and bisection construction. The
two-sign coding here strengthens their triangular
construction to all off-diagonal entries.

**Next test.** Try extracting the first nonzero
homogeneous term of a divisor sum twisted by two
additive functions of the divisor. At a prime position
the untwisted local factor vanishes, so the leading
term may carry its tag while the nonvanishing factors
supply only a common scalar. Check collisions for two
or more prime positions, repeated factors, how to
obtain additive tags without a large logarithm table
and whether the coefficients can be evaluated without
the literal product index. Compare against bisection
on the same blocks.
