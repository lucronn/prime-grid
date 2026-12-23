# Carry parity in the binary Euler product

## Protocol · 2026-12-16

Use the [minus-sign population](primitive.md) with
\(m=166096404,\ N=2^m k-1\), odd \(m\)-bit \(k\).
Take the linear functional \(\lambda(Q)\) that sums the
coefficients at odd indices of the representative of \(Q\)
of degree below \(N\) in \(\mathbb F_2[X]/(X^N-1)\).
The goal is to compute \(\lambda(E_N)\), the primality bit,
from the integer alone at the [priced TF26 threshold](overlap.md).
Three possible shortcuts have quite different costs.

* **Linear contraction.** Leave the weights at the powers of two
  below \(N\) and their negatives variable, putting every other
  weight at one in the product of \(1+z_i X^i\). Compute the
  exact binary rank across the two sets after applying the scalar.
  Test whether a choice of fewer than \(2^{36}\) variable weights
  forces rank at least \(\varphi(N)\) across every split with at
  least one third on each side, including any ordering and binary
  contraction tree. A rank obstruction for independent weights
  must be kept separate from fixed evaluation.
* **All weights equal to one.** Try a cancellation by fixing
  subset size to \((N-1)/2\), and a second one by deleting both
  binary sets before multiplying. For
  \(g(t)=\lambda(X^t E_N)\) test adjacent shifts and the dyadic
  fractions \(t=\lfloor N/2^s\rfloor\). Seek a closed description
  of the hidden divisor information they require. A positive
  implementation must extract the bit without a factorization,
  a full product, or a comparable hidden cost.
* **Local reads.** Permit individual reduced coefficients and
  adjacent shift differences in the [modular probe model](probe.md),
  including a free test for squarefreeness. Bound the possible
  reduction in tests after trial division through \(2^{26}\) at
  depth 2048 on the full interval. Reject 100-fold improvement
  if the unconditional ceiling is below that threshold. Account
  for square divisors beyond trial division, exceptional prime
  paths, proof and independent replay. Also test the stronger
  10-fold threshold for the union of **all** positions with
  up to seven signed binary terms of exponents below \(2m\),
  and all positions within \(2^{64}\) of any
  \(\lfloor N/2^s\rfloor,\ 1\le s\le m\). Allow arbitrary
  choice of positions from this union for prime-safe rejection.
  Compare the subset-size formula against differences between
  consecutive slices to identify any new local observations.

Use exact finite checks, with no training or selection. For
odd \(7\le n\le127,\ n\equiv7\bmod8\), calculate the two-block
rank by elimination on Boolean evaluations. Check the fixed
weight cancellations separately. For odd \(3\le n\le255\),
compare every adjacent difference and all dyadic fractions
through \(s=8\) with the literal product and a divisor formula.
For odd \(3\le n\le31\), check every subset size by a second
recurrence. Exhaust the small odd multiplier intervals for
\(m=6,\ldots,10\) with a common sieve through 7. Compare free
squarefreeness and coefficient reads at \(1,\ldots,97\)
against division through 97. Count retained primes by trial
division. Leave the earlier confirmation inputs unused.

### Dyadic refinement before the finite checks

For odd \(a<2^s\), try all \(g(\lfloor aN/2^s\rfloor)\)
together. Use the group of odd residues modulo \(2^{s+1}\)
to classify exactly when **any** of them detects a composite.
Test whether the least such precision for a semiprime is
\(v_2(p^2-1)\) for its smaller prime factor. For every odd
\(n\le255\) and \(2\le s\le8\) check every odd numerator and
the predicted finite differences after indexing by powers of
five. Track square factors. Price the complement of this
information by giving the entire panel away for free through
\(s=5\) on TF26 survivors. Reject 10-fold enrichment if this
is already impossible. Conversely, bound a precision by which
every composite in a random block should have a detectable
shift, with exceptional probability below 0.001, including
the cost of locating one or combining the tests. Require a
formula from the input before crediting any target saving.

## The variable-weight rank

Write \(n\) for any odd modulus and use representatives \(0\le j<n\).
Let \(C\) be the product of the fixed factors, and let \(A,B\)
partition the variable indices. The coefficient of each monomial
in the weights is
\[
 \lambda(C X^{u+v}),
\]
where \(u,v\) are the subset sums from its two parts. Equivalently
the bit counts subset sums whose least residue is odd. For the
full unweighted product the unreduced exponent sum across all
subsets is even for \(n>2\). Since \(n\) is odd, exactly the
parity of the total number of wraps remains.

Suppose every variable index is a unit, at least one factor
is fixed, and both sides have subset sums covering the whole
cyclic group. Then the binary matrix of these coefficients
has **rank exactly \(\varphi(n)\)**. Replacing coefficients by
evaluations at all Boolean assignments gives the same rank by
the invertible subset-sum transform on each side.

Indeed the matrix consists of a cyclic convolution matrix with
some rows and columns repeated or permuted. Fourier inversion
over a splitting field diagonalizes this matrix up to index
reversal. For a primitive root \(\zeta\) the value \(C(\zeta)\)
is nonzero. At each nontrivial proper order \(d\mid n\) the
factor with index \(d\) is still fixed. At 1 a fixed factor
also vanishes. The remaining Fourier multiplier from the odds
mask at any \(\zeta\ne1\) is
\[
 \zeta+\zeta^3+\cdots+\zeta^{n-2}
 =1/(1+\zeta)
\]
or its value at the inverse. Thus the support has size
\(\varphi(n)\). Rank is preserved under extension of the field.

Take \(b=\lceil\log_2 n\rceil,\ A=\{2^i:0\le i<b\},\
B=-A\bmod n\). Each side covers the group by binary expansion.
An overlap would give \(n=1+2^i\), impossible for \(n=7\bmod8\).
At \(n=7\) there are no fixed factors and the rank is seven.
Every target input has fixed factors.

### A lower bound for every ordering

On a TF26 survivor every nontrivial divisor has least prime
factor above \(Y=2^{26}\), and
\(\varphi(N)/N\ge1-2m/(26Y)>4/5\). There exists a set of
\(L=160(2m)=53,150,849,280<2^{36}\) distinct unit indices
such that **every subset of at least \(L/3\) covers the group
by subset sums**. The argument is probabilistic and requires
no construction of the set during the search.

Sample the indices independently from uniform units. For each
frequency \(a\ne0\bmod N\) and sample \(x\), put
\(Z=\cos^{12}(\pi a x/N)\). Expansion in complex exponentials
gives
\[
 \mathbb E Z\le {12\choose6}/4096+1/(Y-1).
\]
For the nonconstant terms the orders of \(ja\) for
\(1\le |j|\le6\) are the same \(d>1\), with normalized
Ramanujan sum \(\mu(d)/\varphi(d)\). Hoeffding at \(11/40\)
gives probability below \(\exp(-2m\log2-128)\) for each
frequency to exceed that sample mean. Union over \(a\) and
add at most \(L^2/(2\varphi(N))\) for a collision, still
below one.

Fix successful indices. On any subset \(T\) of at least \(L/3\)
their mean \(Z\) is at most \(33/40\). The absolute Fourier
coefficient of a uniform random subset sum in \(T\) is
\[
 \prod_{x\in T}|\cos(\pi ax/N)|
 \le (33/40)^{L/36}<1/N
\]
by the arithmetic-geometric mean inequality. Fourier inversion
over the complex numbers gives positive mass at each residue.
The preceding binary rank result applies at every balanced cut.
In particular any binary tree on these leaves has such an edge.
Descend into a child with more than two thirds of the leaves
until neither child does, then take the larger child.

Any exact sum of products of functions on opposite sides needs
at least that many summands. This bounds the dimension on a
single separating edge for linear tree contractions, and the
product of dimensions if a cut crosses more edges. A direct
evaluation at one assignment is outside this argument.

## What actually cancels at fixed weights?

### Two short binary products

Set \(r=2^b-n\), positive and odd. On the two binary sets,
the all-ones product is
\[
 X^{1-2^b}\Big(\sum_{i=0}^{2^b-1}X^i\Big)^2 .
\]
As \(C(1)=0\), it kills a full period of the geometric sum.
The fixed product \(C\) is invariant under exponent reversal.
Consequently
\[
 E_n=C\sum_{j=-(r-1)/2}^{(r-1)/2}X^{2j},\qquad
 \lambda(E_n)=\sum_{j=(r+1)/2}^{(n-1)/2} [X^{2j}]C .
\]
For the second identity pair the opposite shifts. All nonzero
indices in \(C X^{2j}\) pair with their negatives in \(C X^{-2j}\),
giving the sum of the coefficients away from zero, equal to
\([X^{2j}]C\). Also \(\lambda(C)\) is the sum of the positive
even-indexed coefficients by symmetry. At target length the
remaining interval has \(N-2^{2m-1}\ge2^m-1\) terms.

### Fixing subset size

Put \(S_j=[Z^j]\prod_{i=1}^{n-1}(1+Z X^i)\). At a root of
order \(d\mid n\) the generating function is
\((1+Z^d)^{n/d}/(1+Z)\). Hence
\[
 S_j(\zeta)=\binom{n/d-1}{\lfloor j/d\rfloor}\bmod2 .
\]
At \(j=(n-1)/2\) this becomes a central binomial coefficient,
even unless \(d=n\). Thus a **single central slice equals
the full projector**. It still includes exponentially many
subsets even in the value of \(n\).

For \(P(Z)=\sum_j\lambda(S_j)Z^j\), there is also an exact
description of every first difference,
\[
 (1+Z)P(Z)=
 \tfrac{n-1}{2}(1+Z)^n+
 \sum_{\substack{p\mid n\\p\equiv3\bmod4}}
 \sum_{e=1}^{v_p(n)}(1+Z^{p^e})^{n/p^e}
 \quad\text{over }\mathbb F_2 .
\]
Indeed the order-one projector is the all-ones vector. For
\(d>1\) repeat the coefficients of \(E_d\) periodically \(n/d\)
times. This gives the order-\(d\) projector by Fourier
inversion. Its total is even, so the odd-index sum is the
same as for \(E_d\), which is one exactly for the indicated
prime powers by the [primitive calculation](primitive.md).
For \(0<j<n\), extra terms in the difference can only come
from prime powers dividing \(\gcd(j,n)\). A nontrivial such
gcd already proves compositeness. Summing a long run of
differences without visiting them individually is still open.

## A complete description of the dyadic shifts

Define \(c_j=[X^j]E_n,\ g(t)=\lambda(X^t E_n),\
R=\operatorname{rad}n\). The equalities below hold without
assuming squarefreeness. The coefficients are symmetric and
their total is even. The odds mask flips at every step except
the wrap, giving
\[
 g(t)+g(t-1)=c_t=1_{\gcd(t,n)=n/R}.
\]
Summing this over an interval and applying inclusion and
exclusion to the reduced residues modulo \(R\) gives
\[
 g(\lfloor an/2^s\rfloor)+g(0)
 =\sum_{d\mid R}\lfloor ad/2^s\rfloor\bmod2.
\]
The first count runs over multiples of \(n/R\) with reduced
index at most \(\lfloor aR/2^s\rfloor\).

For the target and \(1\le s<m\), every odd \(0<a<2^s\)
gives zero on a prime. The shifted index is odd because
\(2^{s+1}\mid N+1\). Every composite has at least two distinct
prime divisors and \(g(0)=0\). For \(s=1\) its sum also vanishes.
For \(s\ge2\) put
\[
 h=2^{s-2},\quad w(p)=2^{v_2(p^2-1)-3},\quad
 W=\sum_{p\mid N} w(p).
\]
The **entire collection** of shifts at precision \(s\) is
zero exactly when \(W>h\) on these composites. When \(W=h\)
every shift gives one.

To prove this, modulo \(2^{s+1}\) write odd residues as
\((-1)^\epsilon5^x\), where \(x\bmod 2^{s-1}\) is unique.
This follows from \(v_2(5^j-1)=2+v_2(j)\) by repeated
squaring. Bit \(s\) changes by one under negation of an
odd integer. Thus bit \(s\) is the sum of a sign bit and
\(f(x)=\operatorname{bit}_s(5^x)\). In the divisor sum the
sign contributions cancel since every prime appears an even
number of times. With \(T\) the unit shift in \(x\), the
sum is
\[
 \prod_{p\mid N}(1+T^{x_p})f(x_a).
\]
Here \(x_p\) is the exponent associated to \(p\). Since
\(5^h=1+2^s\bmod 2^{s+1}\), the difference
\(\Delta=1+T\) satisfies \(\Delta^h f=1\) and
\(\Delta^{h+1}f=0\). If \(x_p\ne0\), the polynomial
\(1+T^{x_p}\) has order \(2^{v_2(x_p)}=w(p)\) at one.
If \(x_p=0\) the factor vanishes and \(w(p)\ge2h\).
Thus for \(W\le h\) the difference of order \(h-W\)
of the resulting function is the constant one. For \(W>h\)
the function vanishes. Odd \(a<2^s\) cover every class
of \(x_a\bmod h\), the period after the first difference.

For \(N=pq\) with \(p<q\), the first detecting precision is
exactly \(s=v_2(p^2-1)\). Indeed \(p<2^m\), and the only
possibilities with \(s\ge m\) are \(2^{m-1}\pm1\) and
\(2^m-1\). The plus case is divisible by three and the
minus cases have composite exponents since \(11\mid m-1\)
and \(2\mid m\). As \(q\equiv-p^{-1}\bmod 2^m\), its weight
equals that of \(p\). Hence \(W=2^{s-2}\), giving the claim.

### Locating a shift

Try \(h=2,4,\ldots,H\) in turn. At each level try just
\(a=5^u\bmod 2^s\) for \(0\le u<h/2\). At the first
level with \(h\ge W\), the order \(h-W<h/2\) difference
at zero is one. At least one of these arguments must work.
This uses at most \(h-1<2W\) calls on that composite and at
most \(H-1\) calls even on an input with larger weight.
Every prime goes to the limit. Exiting early on a composite
does not pay for the successful prime's path.

### A finite precision sufficient for a whole block

Return to the \(K=2^{m-2}\) uniform raw inputs and write \(D=2^m\).
For \(0\le j\le s-2\), the condition \(w(p)\ge2^j\) is
\(p\equiv\pm1\bmod A,\ A=2^{j+2}\). Count only composites.
A prime \(p<D\) itself gives a divisor \(1<d<D\) in those
classes. A prime \(p>D\) gives the complementary divisor
\(d=N/p\) in those classes. Count both possibilities. For
fixed odd \(d\), the raw frequency of multiples is at most
\(1/d+1/K\). When such multiples occur the quotients have
step \(2D\).

In a band \(2^i\le d<2^{i+1}\), \(i\ge j+2\), each residue
gives \(2^{i-j-2}\) terms. There are at least \(2^{m-i-3}\)
quotients per \(d\) when \(m-i-3\ge0\). Use the
[Gram bound](probe.md) on the progression in which the prime
is required, with \(u=i-j-2\) in the small-prime case and
\(u=m-i-3\) in the large-prime case. Its prime fraction is at
most one for \(u\le70\), and at most \(6/(u-64)\) otherwise.
The primes counted exceed the Gram cutoff in each application.
Summing over bands costs at most \(71+6\log m+3\) per type.
The rounding term \(1/K\) adds at most
\(\sum_{i<m}2^i/K<4\) inside the same sum. Account separately
for \(d=A-1\) at cost \(2/A\) per type. The raw expected
number of such prime factors is therefore at most \(C/A\) with
\[
 C=2\big(2(71+6\cdot28\log2+3+4)+2\big)
\]
where the code rounds \(\log2\) upwards.

For TF26 survivors the *other* progression also avoids all
primes through \(Y\). At length at least \(2^{2000}\) the
even Bonferroni bound of order 62 is below
\(0.068+5^{63}/63!+2^{62\cdot26-2000}<0.069\).
Here the reciprocal prime sum is below five, the product bound
comes from the [TF26 calculation](overlap.md), and each single
intersection contributes at most one endpoint error per
progression. For small primes apply this bound separately to
the quotient progression of each prime. For large primes
restrict the allowed \(d\)'s first, then bound primality in
each quotient progression. In the at most 2,003 edge bands
where the other progression is short, the prime progression
has \(u-64\ge m-2120\) for \(s\le51\). The total per type
and sign there is at most \((2003+4)6/(m-2120)<0.0001\)
inside the bound. For \(A-1\) the quotient progression is
long, allowing the TF26 or prime bound directly. This replaces
\(C\) by \(0.069C+0.001\) while keeping the raw denominator.

For \(H=2^{s-2}\), a weight truncated at \(H\) is one
plus the sum of \(2^{j-1}\) over \(1\le j\le s-2\) for
which the threshold holds. Thus the expected sum of truncated
weights, charging zero off the relevant population, is at most
\[
 C\Big(\tfrac14+\sum_{j=1}^{s-2}2^{j-1}/2^{j+2}\Big)=Cs/8
\]
with the corresponding \(C\). If \(W>H\) the truncated sum
is at least \(H\). Markov and a union bound over the \(10^8\)
offsets in the random block give the following probabilities of
any composite without a detecting shift.

* On all raw inputs the probability is below **0.000886**
  at \(s=51\).
* On TF26 survivors the probability is below **0.000901**
  at \(s=47\).

At \(s=47\) even storing \(2^{45}\) output bits per survivor
for 5.6 million inputs takes 2.4389 years at 320 GB/s. The
early-exit locator has a much smaller upper estimate of
\(6.339\cdot10^{10}\) calls on composites in expectation
over blocks. One successful prime path still takes
\(2^{45}-1\) calls, allowing only 0.585 microseconds each
even if the entire post-reserve budget were spent there.
No fast evaluation of a shifted bit has been obtained.

## What can the short probes save?

### Positions of individual coefficients

On a squarefree input every individual coefficient is exactly
a coprimality bit. The read at one detects failure of
squarefreeness. In the numerator of the population fraction,
give the screen every nonsquarefree survivor for free. For
\(Y<p\le2^{2m/3}\), summing \(1/p^2+1/K\) costs below
\(1/Y+2^{-m/3+2}\). For larger repeated primes the cofactor
\(v=N/p^2<2^{2m/3}\) determines \(p^2\bmod D\) with at
most four choices of odd \(p<D\). Thus the total loss in raw
fraction is at most \(1/Y+2^{-256}\).

The [generic modular transcript proof](probe.md) therefore
applies with its survival floor reduced by this amount. Include
the original trial division through \(Y\) in the product
budget. The resulting replacement cutoff is 2,121 bits for
depth 2,048, the same as in that proof. Use the full interval
with no raw-bit observations. A prime that departs from a
generic path divides the nonzero probe product. Over \(2^{40}\)
uniform screened proposals its probability remains below
\(2^{-166094200}\) by the product bound and TF26 survival
above 0.057. A zero coefficient caused by a formally zero
index has its expected generic value.

For the complete set of signed positions remove a lowest
power of two and the sign of that term. The remaining integer
is one plus at most six signed powers drawn with repetition
from \(4m\) choices. For the dyadic windows use
\[
 2^s(\lfloor N/2^s\rfloor+c)\equiv1+(c-1)2^s\bmod N
\]
for \(1\le s\le m\). Omitting zero integers, the total base-two
logarithm of their product plus trial primes is at most
\[
 (2m+3)\sum_{i=0}^6{4m+i-1\choose i}
 +(m+65)m(2^{65}+1)+26\cdot2^{26}<3\cdot2^{194}.
\]
The replacement cutoff is therefore 196 bits. This counts
the union, allowing a decision to probe any of these positions.
It bounds elimination by their coefficient outcomes. Scoring
the positions themselves with extra input information would
require a new argument. The same bounds apply to adjacent
differences indexed by the corresponding coefficient.

### Even free access to the first five dyadic levels

By the exact shift test, only \(W\le8\) can be detected.
Charge all nonsquarefree survivors as above. Set
\(b=\lfloor(m-69)/9\rfloor=18455148,\ z=2^b\).
On every remaining affected input some prime exceeds \(z\)
since \(z^8<N\). The product \(d\) of the primes in
\((Y,z]\) thus has at most seven factors, of total weight
at most seven. For each possible \(d\) the quotient progression
has length at least \(2^{2b+64}\) and step \(2D\). The
fraction avoiding all primes through \(z\) is at most
\(2(1+2^{-36})/(b\log 2)\) by the same Gram proof. Charge
the initial divisibility by \(d\) at \((1+2^{-64})/d\).

Primes of weight one are exactly those with
\(\chi(p)=(2/p)=-1\). Let \(a_-,a_+\) be the reciprocal
prime masses of the two signs in \((Y,z]\). We use
\(a_-+a_+<13.6\) and \(a_-<8.04\). The first follows by
the [Euler estimate](probe.md) with
\(\log(b/26)<13.5\) and error at most
\(1.41/\log Y+3/\sqrt Y\). For the second, use the following
direct truncated character bound.

For \(x=Y,z\), compare
\(\sum_{p^j\le x}\chi(p)^j/(j p^j)\) to
\(\log L(1+1/\log x,\chi)\). With
\(J(t)=\sum_{p^j\le t}\log(p)/p^j\), the error is at most
\[
 \frac1{\log x}\int_{1^-}^{\infty}
 F(\log t/\log x)\,dJ(t),\qquad
 F(u)=
 \begin{cases}(1-e^{-u})/u & 0<u\le1,\\
 e^{-u}/u & u>1.\end{cases}
\]
Use \(F(0)=1\). The decreasing weight and \(J(t)\le\log t+3\)
bound this by \(\int_0^\infty F(u)\,du+3/\log x\). The
bound on \(J\) follows from \(nJ(n)\le\log(n!)+\psi(n)\)
and \(\psi(n)\le(2n+\lceil\log_2 n\rceil)\log2\), as in
the binomial argument. On \([0,1]\) integrate
\(1-u/2+u^2/6\). In the tail use \(1/u\le1/2\) beyond 2.
The integral is at most \(29/36+1/e-1/(2e^2)\).

For real \(v\ge1\), \(7/15\le L(v,\chi)\le1\). Indeed the
partial sums starting at three lie in \([-2,0]\), and those
starting at seven are nonnegative. The same first partial
sums give \(|L'(v,\chi)|\le2\log3/3\), since
\((\log n)n^{-v}\) decreases from three on. Thus the two
logarithms differ by less than 0.088. Removing higher prime
powers in the interval costs at most \(3/\sqrt Y\).
Combining gives the asserted negative mass bound.

The reciprocal sum over all admissible \(d\) is bounded by
\[
 \sum_{i+2j\le7}\frac{a_-^i a_+^j}{i!j!}
 \le \sum_{i+2j\le7}\frac{8.04^i 5.56^j}{i!j!}<6861.41 .
\]
At fixed total the polynomial increases with \(a_-\), since
the difference of the two partial derivatives is the coefficient
of \(u^6\) in \(\exp(a_-u+a_+u^2)\). This explains using
the full remaining mass 5.56 in the bound. Multiplication by
the quotient sieve and endpoint costs gives an affected raw
fraction below **0.001072765** in addition to square divisors.
The initial bounds 8.61 and 0.001253388 gave a weaker combined
ceiling of 9.824. The derivative and integral refinements above
followed independent review.

### Cost and scope

The following caps grant free features, trial division,
preparation, training, evaluation, rejection and retries.
They use the same uniform population as the [TF26 budget](overlap.md).
The years column assumes independent ordinary prime probabilities
multiplied by the whole saving ceiling, 26.11 days per completed
test including the successful Lucas proof, one equally fast
independent replay and 365.25 days per year. The union bound
uses the true-prime Gram ceiling on raw inputs, divided by
generic survival, with the exceptional prime term where needed.

| Free information on TF26 inputs | Test reduction below | 12-test union bound | Optimistic modeled years |
| --- | ---: | ---: | ---: |
| Coefficient indices from depth 2,048 modular probes | 89.163× | 0.05467% | 3,987 |
| All literal signed positions and dyadic windows | 8.318× | 0.005100% | 42,736 |
| Dyadic shifts through \(s=5\) and squarefreeness | 1.01919× | 0.000746% | 348,759 |
| Literal positions and shifts through \(s=5\) together | 9.574× | 0.005870% | 37,129 |

For the combined case subtract both losses on the same inputs.
The survival floor is
\((1-\delta)P(196)-1/Y-2^{-256}-0.001072765>0.007103\)
with the order-eight band error from the modular proof.
The raw TF26 fraction is below \(0.068+2^{-255}\).
For shifts alone compare the loss directly to survival above
0.057. These bounds concern the full-population fractions and
uniform sampling in each stated model. The timing estimates
assume the historical T4 speed transfers to this test.
The cost of proof, replay and a working evaluator at target
length remains unmeasured.

## Finite checks

Run [python3 -B subset.py](subset.py). All 149,824 Boolean
evaluations gave the predicted 16 ranks, including the empty
fixed product at seven. The 15 eligible all-ones intervals,
255 cardinality slices, 16,383 adjacent differences and
32,385 dyadic shifts matched the formulas. The 455 composite
panels with at least two distinct prime factors split into
118 zero and 337 nonzero panels. The short locator worked
on all 65 first detecting levels. The multiplier intervals
gave 93 semiprime checks below the precision boundary and
one case at or beyond it. Independent review confirmed the
rank and dyadic arguments, supplied the all-ones interval and
locator, and checked the joint sieve bounds.

Of 496 small minus-sign inputs, 226 passed trial division
through seven. There were 221 squarefree survivors. Reading
the 97 coefficients via factors and gcds left 121 inputs,
identical to trial division through 97 on this population.
Both retained all 90 proved primes, a uniform 1.86777× lift.
Including generation, screening, full testing and proof
replay took 0.00133 seconds on the common sieve, 0.00136
for deeper trial division and 0.00233 for the local reads.
Independent trial labels took another 0.00149 seconds.
These timings are single small runs. On Apple M4, Python
3.14.6, the whole script took 0.15 seconds wall, 0.13
seconds CPU and under 22.5 MiB peak RSS.
