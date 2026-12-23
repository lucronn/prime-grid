# Repeated factors and a Proth family with a single theta coefficient

## Protocol · 2026-12-18

Start with the [quadratic pool and 25-bit mask](quadratic_band.md)
and the [aggregate cost gap](quadratic_projection.md). Test two
ways of removing the large logarithm and coefficient weights.

1. On the original pool, use the parity character at three
   in a finite Heath-Brown identity. Compare the exact geometric
   residual, binomial expansion and Frobenius simplification
   against prime powers on every eligible integer through 2048.
   Test nonzero errors when the cutoff is too small. Test
   whether the residuals are exactly removable by a support
   bound on the actual sieve. Account for the unweighted
   products and their bilinear terms. Check the independent
   prime-researcher proposal to lift primitive pairs and triples
   to moduli eight and nine with a logarithm. Include proper
   powers and compare both methods to direct labels.
2. Replace the mask by a new Proth construction. Let
   \(m=166096422,\ D=2^m,\ R=13332059,\ B=2^{25}\).
   Take \(C\) the largest even power of two with
   \(C(2R)^2\le D/2\), meaning the exponent is even.
   Use all positive odd \(s<2R\) and
   \(N_s=T-DCs^2,\ T=1+Dk_0\). Choose \(k_0\) odd
   in \(C[(2R)^2-R,(2R)^2+R)\) with \(T\) a nonsquare
   unit at every odd prime through \(B\), including the
   residue \(3DC\bmod5\). Sample one admissible start
   uniformly in the resulting CRT progression. Verify
   size, supply, witness availability, pair independence
   of the residue constraints beyond the wheel, and a
   rigorous bound on the chance of any false half-divisor
   parity in a whole block. Charge all preparation.
3. Test the half-divisor parity on every nonsquare
   \(1\bmod8\) through 16,384 by direct positive lattice
   counts and divisor pairs. For complete small blocks
   verify CRT, witness selection, primorial avoidance,
   pair gcds, support at both ends, primality proofs,
   single and grouped theta coefficients. Use direct
   enumeration of the lattice at tiny sizes and a separate
   representation count for larger toy moduli. Include
   both signs of the slope and every dyadic child.
   Stress the witness at slope one and false positive
   composites. Compare prices against direct testing.
4. Measure feasible parity query schedules under explicit
   prime-count assumptions. Test the 16-bucket design against
   a schedule requiring only the two overall prime-count
   moments. Try to keep every query a single unrestricted
   theta coefficient by partitioning signed slopes in
   arithmetic progressions. Price setup, failures, one proof
   and independent replay. Reject a speedup if it requires
   table expansion, supplied factorizations or unaffordable
   coefficient extraction. No new prediction samples,
   full masks, large modular powers, GPU or Colab.

### Additions before measurement

Check the stronger raw multiplicity estimate \(e<2^{24}\)
by lifting the slope roots of all eligible primes through
\(2^{20}\), stopping each branch as soon as it leaves the
26-bit label interval. Check every surviving higher power
by direct modular powering. Also test squaring the primitive
ordered-pair series once and twice. Require the respective
counts modulo four and eight after normalization to be
exact on all nonpowers. Compare with the earlier unweighted
prime bit via the divisor class modulo three.

### Further tests before the block and decoder controls

For the original pool test a proposed sharp minimax budget
in a restricted model of anonymous labels and aggregate
answers. Use a uniform invertible binary affine map and the
primitive-pair square modulo four. Compute the exact crossing
at 36,190,766 raw positions and test the 4–6-hit cases
against complete cancellation. Compare with the earlier
affine interval and with using survivor ranks.

For the new family, verify the support of the restricted
ternary form directly and as a product of odd-square
series. Include the independent valuation reduction at
large powers of two in the second coordinate. Use a
single nonresidue class per prime with a random start in
its CRT progression. Bound the false hits at small \(w\)
in \(N_s=w^2r\) by Brun–Titchmarsh, and beyond \(2^{100}\)
by splitting at \(D^{2/3}\). Require total loss below
\(10^{-6}\). Compare the extra assumption of uniform
conditional prime positions with the two-moment model
using a random AP modulus. Separate the costs of building
the progression and actually finding the coefficient.

### CRT setup measurement

Benchmark a balanced product tree grouping trial primes
by common nonresidue, then combine the groups by CRT.
Start at 20 bits. If that pilot predicts a low-priority,
single-core full wheel within 45 CPU seconds and 300 MiB,
try one full setup at 25 bits. Use a deterministic central
representative for the arithmetic timing. Check the CRT
residues and both extreme multiplier inequalities, compare
prime counts to the independent floor-quotient sieve, and
report a compact fingerprint. Keep the random-start model
separate from this deterministic control. No target
primality tests or per-candidate sieve rebuilds.

## What the Heath-Brown truncation saves

Use Dirichlet products, with identity \(\delta\). Let \(Z\)
be one on 3-units and zero elsewhere. Write \(h\) for
\(\mu\) on 3-units truncated at \(Y\) and \(U=\delta-Z*h\).
Let \(L\) count prime factors \(2\bmod3\) with multiplicity
on units and vanish on multiples of three. Its derivative
\(g=Z^{*-1}*L\) is one on powers of primes \(2\bmod3\)
and zero elsewhere. The finite geometric identity gives
\[
 \begin{aligned}
 g-g*U^{*K}
 &= L*h*\sum_{j=0}^{K-1}U^{*j}\\
 &= \sum_{j=1}^K (-1)^{j-1}\binom Kj
 L*h^{*j}*Z^{*(j-1)} .
 \end{aligned}
\]
The error is zero below \((Y+1)^K\) since \(U\) vanishes
through \(Y\). For \(K=2^a\), reducing modulo two leaves
only the final column. Squaring places the coefficient
at \(d\) at index \(d^2\). Denote such a dilation by a
subscript in brackets. The survivor is
\[
 L*h_{[K]} *\mathop{\Large *}_{j=0}^{a-1}Z_{[2^j]},
 \qquad
 \text{error}=g*U_{[K]}\pmod2 .
\]
The two forms and the error agreed on every index through
2,048 at six parameter settings in the [arithmetic checks](quadratic_heath.py).
At \(Y=1,K=2\) there were 111 errors on the 683 inputs
\(2\bmod3\), first at 8, 20 and 44. At \(Y=2,4\) and
\(K=4\) the only error in this residue class was
\(1250=2\cdot5^4\). At \(Y=3,K=5\) even the integer
error vanished in the test range, since the first possible
nonzero \(U\) is at 5. The other two settings \(Y=2,K=8\)
and \(Y=8,K=4\) also gave zero errors.

On the earlier 25-bit survivors, \(Y=2^{25}\) gives
\(h=\delta\) on every divisor lattice. At \(K=2^{24}\)
the error vanishes by size. In fact this works modulo two
even at \(Y=1\) on the entire raw pool. A prime with
exponent at least \(2^{24}\) would be below \(2^{20}\).
For every splitting prime through that limit, lift both
simple roots of \(N_i=0\) in the label coordinate,
stopping as soon as the least nonnegative representative
leaves the interval. There are no possible factors below 31.
The two lifts at each step of the original quadratic are
unique on their respective branches. Among 41,110 splitting
primes the maximum-exponent histogram was

| Maximum exponent anywhere in the pool | 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primes | 39,938 | 1,108 | 54 | 8 | 2 |

The check verified 1,994 lifted incidences beyond the
first level in 0.712741 CPU seconds. Every divisor exponent
is therefore below \(2^{24}\). This also permits the
[ordered factor count](dirichlet_lift.md) with \(K=2^{24}\)
for a bit modulo \(2K\) before division, or \(K=7^9\) for
a digit modulo \(7K\). Since every raw candidate is free
of proper powers, a mixed input has at least one exponent
coprime to the base prime and another positive exponent.
The local valuations in the earlier proof then suffice.

### A bilinear term survives

In \(\mathbb F_2\), \(L(n)=[n=2\bmod3]\) on 3-units.
The unweighted product of the \(Z_{[2^j]}\) is the
squarefree indicator on divisors with exponents below \(K\).
Indeed at a prime it is
\(\prod_{j<a}(1-X^{2^j})^{-1}=(1-X)/(1-X^K)\).
One obtains the parity of squarefree divisors in the
class \(1\bmod3\) for \(n=2\bmod3\). Either class works,
since the two counts are \(2^{\omega(n)-1}\) by the
nontrivial sign on the prime-support subsets. All 683
comparisons agreed. The class one version contains
\(d=1\) and omits \(d=n\). Every other contributing term
is a proper factor. Taking \(Y\) larger or regrouping the
powers leaves the cost of locating these terms. An ordered
sum truncated to the known 25-bit divisors on the old
survivors returns the prime value everywhere.

### Small unweighted counts, including repeated factors

Define \(A(n)=2^{\omega(n)}\), the number of ordered
coprime factor pairs, with \(A(1)=1\). Its local series
is \((1+X)/(1-X)\). Squaring and squaring again give,
for a prime \(r\) and \(e>0\),
\[
 A^{*2}(r^e)=4e,\qquad
 A^{*4}(r^e)=8e(e^2+2)/3 .
\]
Hence on nonpowers \(n>1\), \(A^{*2}(n)/4\bmod4\) and
\(A^{*4}(n)/8\bmod8\) both give the exact prime bit.
One square of the primitive-pair series modulo 16 thus
suffices for a count modulo four. It still requires
computing that series and its product.

The independent logarithmic version uses \(V=(A-\delta)/2\)
and \(W=(A_3-\delta)/3\), where \(A_3\) counts ordered
triples with common gcd one. For \(r=2,3\) the series
\(A_r=Z_0^{*r}*Z_{0,[r]}^{*-1}\) uses the unrestricted
ones \(Z_0\). The formal Dirichlet logarithm of \(A_r\),
divided by \(r\), has coefficient \(1/e\) at prime powers
with \(r\nmid e\), zero otherwise. For nonpowers,
expanding in \(V,W\) yields respectively
\[
 V-V^{*2}+4V^{*3}\pmod8,\qquad W+3W^{*2}\pmod9.
\]
In the first expansion the fourth power contributes
\(-2V^{*4}\), zero modulo eight by free cyclic rotation
off squares. Higher coefficients vanish by valuation.
In the second the cubic term vanishes off cubes by
Frobenius. The four counts matched all 1,990 nonpowers
through 2,048 including 309 primes. Among the 57 proper
powers, 52 failed at least one logarithmic rule. The
agent's independent integer implementation gave the same
totals. These identities remove large output moduli, with
the same unresolved input costs.

## A sharp budget for anonymous hit-only queries

Suppose an aggregate returns the number of primes modulo
four in any specified subset, and charge one unit per
queried position, including repeats. The only free data
are the pool size \(n\) and the [two moment bounds](quadratic_band.md).
Assume an empty observation is indistinguishable from
any other all-zero input. Write \(D_j=1-\binom{n-k}j/\binom nj\).

The prior with masses \((33,21,26)/80\) at \(H=0,2,3\)
and positions uniform given \(H\) has mean 1.5 and second
factorial moment 2.475. Until a queried set touches a hit
the answers are fixed. The union on that path, plus a
final guess, has size at most \(k\) for \(k-1\) charges.
Consequently the worst-prior success cannot exceed
\((21D_2+26D_3)/80\) for this cost. The two exact
crossings from the [schedule check](quadratic_schedule.py)
and the agent's integer calculation are

| Pool | First \(k\) | Upper at \(k-1\) | Achieved at \(k\) |
| --- | ---: | ---: | ---: |
| 67,108,864 raw slots | 36,190,766 | 0.499999995909 | 0.500000002597 |
| 13,332,059 ranks | 7,189,772 | 0.499999981452 | 0.500000015117 |

Use a uniform subset of \(k\) positions, probing the
smaller half first, taking it for a nonzero count and
the other half otherwise. A nonzero parent always yields
a nonzero chosen child. For \(h=1,2,3\) the success
probability is \(D_h\). For \(h=4,5,6\) use \(D_3\)
and subtract \(2\binom h4(\lceil k/2\rceil/n)^3\).
Failure on a nonempty sample requires at least four
hits in one of the initial halves. Bounding the chance
of a fixed three of those four suffices. Therefore
three-wise uniformity is enough. On the raw 26-bit
space a uniform invertible binary affine transformation
has this property since any three distinct points are
affinely independent. Survivor ranks can use a uniform
shuffle, requiring about 53.3 MB for 32-bit entries.
The price includes generating the ordering and any
irregular weight access.

The quadratic
\((D_2-D_3/3)h-(D_2/2-D_3/3)h(h-1)\) lies below the
six bounds and is nonpositive from seven onward. Taking
expectations gives the lower envelope at \(\lambda=1.5\)
by the two concave endpoint checks. This proves sharpness
in the restricted model. The raw calculation treats
all positions as anonymous even though the actual prior
sieve is available. The rank version uses that mask.
No lower bound follows for algorithms observing other
information or charging a whole progression as one unit.

## A new family with no survivor mask

Use the protocol's \(R,B,m,D\) and set
\[
 e=m-52=166096370,\quad C=2^e,\quad
 \rho=m+e=332192792,\quad J=2^{\rho/2}.
\]
Let \(L\) be the product of the odd primes through \(B\).
Choose one nonzero quadratic nonresidue \(t_q\) at each,
using \(3DC\bmod5\) at five. Require
\[
 T=1+Dk_0=t_q\bmod q,\qquad k_0=1\bmod2,\qquad
 C(4R^2-R)\le k_0<C(4R^2+R).
\]
These are one CRT class modulo \(2L\) in the multiplier.
The [quotient sieve](cf_sieve.py) gives 2,063,688 odd
primes and \(\log_2 L<49323715\), by charging each
prime its bit length. The interval contains
\(W\ge\lfloor CR/L\rfloor>2^{116772678}\) starts.
The probability arguments below use a uniform choice
among them. Each choice gives a full block of \(R\)
new integers
\[
 N_s=T-J^2s^2=1+D(k_0-Cs^2),\qquad s=1,3,\ldots,2R-1.
\]
This block has the same size as the previous survivor
count by design. Its inputs and probability model are new.

### Size, factors, and proof

For the largest allowed slope the odd multiplier is at
least \(C(3R-1)>D/2^{27}\). At the next odd slope
it is negative. Also \(k_0<0.16D\). Consequently
\(2^{332192817}<N_s<2^{332192842}\), covering the
100-million-digit threshold, and the multiplier is below
\(D\). At each wheel prime the comparison is a nonsquare
against a square, so no prime through \(2^{25}\) divides
any label. An odd prime dividing two different labels
would divide \((s-s')/2\) or \((s+s')/2\), both nonzero
and below \(B\) in absolute value. Thus they are pairwise
coprime. Labels in different blocks cannot coincide either,
since \(L\mid(s^2-s'^2)\) would force equal slopes and
then equal starts.

For \(s>1\), take any prime \(r\mid s\). Reciprocity
gives \((r/N_s)=(T/r)=-1\) since \(N_s=1\bmod8\).
For \(s=1\), use \(r=5\) since \(N_1=2DC\bmod5\).
All labels are nonsquares. An odd proper power would
have base \(1\bmod D\) by its 2-adic valuation and
would exceed the size bound. Each prime is guaranteed
to pass the Proth test with this explicit base. A
successful congruence \(r^{(N_s-1)/2}=-1\bmod N_s\)
is a deterministic proof. Only the small slope needs
trial division to choose a base.

### Probability of a false half-divisor parity

For a nonsquare, odd \(\tau(N)/2\) requires a single
odd exponent, equal to 1 modulo four. A composite pass
therefore has \(N=w^2r\) with \(r\) prime and \(w>B\).
Let \(P=2DL\), the step of each individual label as
the start varies. The progression is reduced modulo
\(P\). For fixed \(B<w\le2^{100}\) coprime to \(P\)
there is one start class modulo \(w^2\). Its quotients
\(r\) form a reduced progression modulo \(P\) over an
interval of length at most \(P(W/w^2+1)\). By the
interval Brun–Titchmarsh inequality, dividing by \(W\)
bounds the probability for this \(w\) by
\[
 \frac{2(P/\varphi(P))(1+2^{-100})}
 {w^2(116772678-200)\log 2}.
\]
The inverse Mertens product \(P/\varphi(P)\) is below
\(1.782\log B(1+1/(2\log^2B))<32\) by the explicit
Rosser–Schoenfeld bound. Summing over all integers
\(w>B\) costs the prefactor divided by \(B\).
[Interval bound](https://doi.org/10.1112/S0025579300004708)
· [Explicit prime estimates](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full)

For \(2^{100}<w\le D^{2/3}\) use \(w^{-2}+1/W\).
For larger \(w\) the cofactor is below \(D^{2/3}\)
and fixes \(w^2\bmod D\) since \(N_s=1\bmod D\).
There are at most four roots among \(0<w<D\), each
fixing at most one start for that slot. Combined, the
large-\(w\) probability per slot is at most
\(2^{-100}+5D^{2/3}/W\).
A union bound across all \(R\) slots gives
**less than \(3.04\cdot10^{-7}\)** for any composite
parity hit. This is over the uniform start and uses
no assumption on the expected number of primes. The
[finite checks](quadratic_theta_block.py) reproduce the
constants. A deterministic demonstration start has no
per-start guarantee from this averaging argument.

### Full target-size preparation

The [GMP implementation](quadratic_wheel.cpp) uses \(-1\)
for primes \(3\bmod4\), 2 for \(5\bmod8\) except the
special rule at five, and the least odd nonresidue for
\(1\bmod8\). It verifies every symbol with GMP. Group
primes by the chosen value, multiply each group with a
balanced product tree, and merge by CRT. Solve for
\(k_0\bmod 2L\). For a deterministic test choose the first
member at or above \(4R^2C\), still within the defining
interval. Verify every group's congruence on that member.
This constructs the block implicitly from one common
integer.

The 20-bit pilot used 0.263409 CPU seconds. A 22-bit
pilot used 3.0443 CPU seconds, reduced to 2.83862 and
39,616,512 bytes with a direct central representative.
Scaling the latter time by \(8(25/22)^2\) gave about
29 seconds. The estimate allowing for fixed memory was
below 300 MiB. The actual 25-bit run took 65.28 seconds
wall time and **44.14 seconds CPU**, with **320,765,952
bytes** peak RSS, about 306 MiB. This exceeded the
pilot's memory estimate by about 6 MiB. The CPU split
reported internally was 1.39528 for primes and products,
11.151 for CRT, 25.8559 for lifting and 5.72133 for checks.
Build time is separate.

The 2,063,688 primes matched the independent count and
formed 18 groups. The actual product has **48,402,919
bits**, giving more than \(2^{117693474}\) starts.
The control multiplier modulo 1,000,000,007 and
1,000,000,009 was 493,531,967 and 151,108,857 respectively.
The executable regenerates it without saving a huge
integer or allocating a table of individual targets.
Uniform sampling would compute the first and last valid
CRT indices and rejection-sample between them, requiring
about 14.7 MB of bits per draw. At 128 attempts the
exhaustion probability is below \(2^{-127}\). Random
generation and I/O remain in the reserve.

## One unrestricted coefficient for a group

For any nonsquare \(N=1\bmod8\), the number of positive
solutions of \(x^2+8y^2=N\) has parity \(\tau(N)/2\).
In the Euclidean ring \(\mathbb Z[\sqrt{-2}]\), each
split prime of exponent \(a\) admits \(a+1\) allocations
and inert primes require even exponents. The two units
and four sign choices give half the product of split
counts for positive solutions. The second coordinate in
\(x^2+2z^2\) is even modulo eight, and both axes are
absent. Even inert exponents give odd factors in \(\tau\).
If any inert exponent is odd, at least two are odd since
\((-2/N)=1\), so both parities vanish. This version
removes the earlier restriction at three.
[Earlier representation](<../experiments/short-transform-332268407/race/common-power/folded-lucas/proth_diffusion_fareyternary.md>)

In \(\mathbb F_2[[z]]\) put
\[
 \Delta=\sum_{x>0,\ x\ {\rm odd}}z^{x^2},
 \qquad F=\sum_{y>0}z^{8y^2}
          =\sum_{j\ge0}\Delta^{2^{3+2j}}.
\]
Taking both signs of an odd slope with the convention
\(s=1+4i\) picks exactly one signed representative per
absolute value. The coefficient
\[
 [z^T]\ \Delta F
 \sum_{v\in\mathbb Z} z^{\,2^\rho(1+4a+4bv)^2}
\]
is therefore the required parity for the whole residue
class \(i=a\bmod b\). The sign convention also handles
zero residues. The upper bound on \(T\) removes every
unwanted large slope automatically. For the whole block
the answer becomes
\[
 [z^T]\,H,\qquad H=\Delta^{1+2^\rho}F,\quad F+F^4=\Delta^8 .
\]
Only \(R\) terms of the slope factor lie in range. A
formal Frobenius power is a dilation of the exponents.
Computing the coefficient of the remaining product is
the open step.

### Top layers and a universal lookup obstruction

Write \(y=2^j v\) with \(v\) odd and \(\gamma=3+2j\).
If \(\gamma\ge m\) then \(x^2=1\bmod D\).
As \(0<x<0.4D\), only \(x=1\) is possible. This would
give \(\gamma=m\) by the odd multiplier, impossible by
parity. Thus \(j\le83048209\). The exact valuation
of \(x^2-1\) is then \(\gamma\), so
\(x=2^{\gamma-1}h\pm1\) for positive odd \(h\).
For fixed \(x\),
\[
 v^2=(T-x^2)/2^\gamma\bmod 2^{\rho-\gamma}.
\]
The size bound \(v<\sqrt{T/2^\gamma}<2^{\rho-\gamma}/4\)
leaves at most one of the four odd roots. The remaining
quotient must be the exact square of an allowed slope.
This checks the top \(w\) layers with \(O(4^w)\)
values of \(h\), charging large arithmetic per value.
Already at \(j=0\) the literal loop has more than
\(2^{166096400}\) possible \(h\) before filtering, since
\(T>D^2/8\). The short upper layers supply no decision
for the bottom layers.

There is also no fixed finite-state table for the whole
series \(H\) on unrestricted binary indices. For
\(n=1+2^\rho\) one has
\[
 H^4+\Delta^{3n}H+\Delta^{4n+8}=0.
\]
If \(H\) were algebraic over \(\mathbb F_2(z)\),
\(\Delta\) would be algebraic by transitivity.
By Christol's theorem the odd squares would then be
binary automatic. But \((2^j+1)^2\) has word
\(1\,0^{j-2}1\,0^j1\). Pumping an even positive length
\(2u\) in the first zero run would accept
\(2^{2(j+u)}+2^{j+1}+1\), strictly between consecutive
squares. The agent supplied this proof. It leaves open
the CRT-restricted section and direct arithmetic at one
index.

### Reduced checks

Among 1,984 nonsquares \(1\bmod8\) through 16,384,
the divisor and lattice parities agreed in every case.
All 464 primes passed and 133 composites passed, starting
at 153, 369, 425 and 657. These test integers lack the
large sieve. For 352 small blocks, 2,304 slots gave
278 primes by both the Proth witness and FLINT.
All pair gcds were one within each block. On the small
enough blocks, the direct lattice enumeration, the
odd-square layers and divisor counts agreed, including
280 dyadic group tests. The separate root routine made
124,152 probes where the quarter-modulus bound applied.
The complete toy block tests used 0.512873 CPU seconds.
These blocks test identities and provide no measured
prime density at the target length.

## Parity schedules and prices

Assume for this new random-start family
\(1.5\le\lambda=E H_0\le2.2\) and
\(E[H_0(H_0-1)]\le1.1\lambda^2\), where \(H_0\)
counts actual primes. Subtract \(1/3000000\) for any
false parity and \(2^{-100}\) for random draw exhaustion.
The latter covers both start and schedule with 128
rejection attempts per parameter. The number of primes
in each actual block is unknown.

### Only the global moments

Take the \(R\) signed indices \(i=(s-1)/4\), a consecutive
interval. Choose one of the 40 prime powers \(b=p^a\le113\)
with weight \(\lfloor1000\log_2 p\rfloor\).
Their weight sum is 169,333. Two distinct indices can
share a residue only if \(b\) divides their difference.
Each occurrence of \(p\) in that difference pays its
logarithm once, so their collision probability is at most
\(\eta=23669/169333=0.1397778343\ldots\) by
\(|i-i'|<R\).

Probe each residue bucket except the largest, stopping
at the first odd parity. Take the last bucket if all
probes were even. Within the chosen bucket probe the
smaller of its two subprogressions, selecting it on
odd parity and the other otherwise. This finds a hit
if any bucket was odd. All calls have the single theta
form above. There are at most **129 calls**, averaging
at most 77.9921 over the modulus before early stopping,
and at most \(R-1\) slot visits. For \(h\) odd there
must be an odd bucket. For \(h>0\) even, failure needs
a fixed hit to share its bucket with at least one of
the \(h-1\) others. The lower bounds 1 and
\(1-(h-1)\eta\) respectively imply the minorant
\[
 ((5-3\eta)h-(1+\eta)h(h-1))/8 .
\]
It suffices to check integers through five, as it is
nonpositive thereafter. Concavity in the mean gives
endpoint lower probabilities 0.50625587 and **0.50116080**
after both losses. No exchangeability is required for
this schedule. The 73,020 reduced residue schedules agreed
with the odd-bucket guarantee and the visit bound.

### Additional exchangeability assumption

For a prime \(q>B\), every set of \(h\) slots excludes
exactly \(h\) random-start residues modulo \(q\).
The relative \(h\)-tuple singular factor above the wheel
is \(\prod_{q>B}(1-h/q)/(1-1/q)^h\), independent of
the chosen positions. This motivates a second model of
uniform locations conditional on the prime count.
Exchangeability does not follow from the local factors.

In this model 16 balanced buckets have pair collision
probability below \(1/15\), yielding a lower estimate
of 0.56999967 by the same argument. A smaller selection
uses ten even classes \(0,2,\ldots,18\bmod24\), then
3 and 7 modulo 20, then 1 modulo 16. The classes are
disjoint. Use the last, largest, class implicitly and
split it by parity when necessary. The union covers
**7,721,482 positions** with at most 32 calls and
7,721,481 charged positions.

On the all-zero path, split that final class into its
tested lower halves and a final singleton. Write \(u\)
for the unsampled fraction and \(S\) for the sum of
squared bucket proportions after splitting. With
independent uniform positions and replacement, success
for one through three hits is at least
\(1-u,\ 1-u^2-S,\ 1-u^3-3uS\), respectively. For
\(4\le h\le6\) use \(1-u^h-\binom h2 S\) or zero
if larger. Interpolate the same quadratic at zero, two
and three as in the anonymous bound. The script checks
the other integer inequalities, and subtracts
\(\binom h2/R\) for coupling to sampling without
replacement. The two endpoints give **0.50086748**
and 0.56336564 after all losses.

### Cost model and decision

The central equal independent rate scenario uses
\(1.7810724\cdot25/332192842=1.34039041\cdot10^{-7}\)
per slot, from the inverse Mertens product and the
prime number heuristic. The mean is 1.7870164 primes.
Independence and both prior models are unverified at
these moduli. There is no claim of discovery priority.

The hardware scenario uses the [historical T4 step](LEDGER.md)
of 6.6899224 ms per square or multiply. Allow
\(332192842+166096422\) steps per Proth path by binary
powering, **38.58237 days**, with a separate replay at
the same budget. This rate on the new multipliers
needs measurement. Reserve 75 days plus 1 ms per slot
for construction, sampling, I/O, retries and other
overhead. The direct equal-rate median is 5,171,234 tests
plus replay, or **546,626.20 T4-years** in this scenario.
The 365-day selection limits are

| Step cost multiple | Days after reserves and proofs | Seconds per full slot | Seconds per sampled slot | Days per call, 129 | Days per call, 32 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 212.681 | 1.3783 | 2.3798 | 1.6487 | 6.6463 |
| 2 | 135.516 | 0.8782 | 1.5164 | 1.0505 | 4.2349 |
| 3 | 58.351 | 0.3782 | 0.6529 | 0.4523 | 1.8235 |

The amortized per-slot limits are for all queries
together. The measured CRT construction fits easily.
The unrestricted coefficient still has no affordable
evaluator. No search acceleration is credited to the
new family. The preceding quadratic family retains its
separate 376,890.98 T4-year model.

## Reproduction

Use the [one-core Python command](quadratic_prefix.md)
with each listed file. Primary M4 measurements were

| File | Wall seconds | CPU seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| quadratic_heath.py | 2.00 | 1.77 | 63,520,768 |
| quadratic_schedule.py | 0.28 | 0.26 | 32,292,864 |
| quadratic_theta_block.py | 0.82 | 0.70 | 37,896,192 |

For the wheel on this Mac use GMP with a temporary binary.
Replace 25 by 20 or 22 for the scaled pilot parameters.

~~~sh
rtk proxy nice -n 19 python3 -B -c 'from tempfile import TemporaryDirectory
from subprocess import run
with TemporaryDirectory() as folder:
    binary = folder + "/wheel"
    run(["clang++", "-std=c++17", "-Wall", "-Wextra", "-Werror", "-O3",
         "-isystem", "/opt/homebrew/opt/gmp/include", "quadratic_wheel.cpp",
         "-L/opt/homebrew/opt/gmp/lib", "-lgmpxx", "-lgmp", "-o", binary], check=True)
    run(["/usr/bin/time", "-l", binary, "25"], check=True)'
~~~

## Additional protocol · truncating the square layers

The valuation test above leaves 83,048,210 possible
layers. Before running further checks, test whether the
random-start construction permits truncating to **128**
with probability below \(2^{-60}\) of losing even one
representation anywhere in the block. Put \(y=2^{128}v\)
and count a modular conic in a rectangle using both
the power of two and all wheel primes. Use the classical
Weil bound at the odd primes and prove the 2-adic estimate
directly by translations. Require finite constants for
all Fourier errors, including frequencies supported on
one coordinate and both signs of \(x\). Test the complete
sums at small odd primes and powers of two, the lifting
rule at small powers and rectangular counts on previously
defined small blocks. Leave the probability loss explicit
in the model and charge all surviving layers.

### Refinement after the 128-layer test

The full rectangle passed. Try a thinner cover using the
variation of \(T\) across the permitted progression. Use
\(2^{36}\) equal intervals in \(x\) for an analytic bound
only. Include the displacement of the fundamental cells
at both axes. Test the enclosure at 96, 64 and 56 layers,
including the extra Fourier errors. Require the 56-layer
loss plus the preceding false-positive bound to fit the
\(1/3000000\) allowance already used for the parity schedules.

## A uniform-start cutoff for the square layers

It suffices to retain **47 of the 83,048,210** possible
layers in the second coordinate for the probability
budgets above. A union bound for the *entire block*
charges every omitted representation, including ones
that would cancel in pairs. This estimate uses uniform
sampling of the start. It does not require a distribution
for the prime locations.

### Congruence and complete sums

Let \(k\) be the number of retained layers, \(36\le k\le128\),
and \(g=3+2k\). An omitted representation has
\(y=2^k v\) with \(v>0\) arbitrary. Since \(g<m\),
\(x^2=1\bmod2^g\). The two choices
\(x=\pm(1+2^{g-1}h)\) use signed \(h\) and cover every
positive \(x\) once. For a fixed slope all starts have
the same \(N_s\bmod P\) for \(P=2DL\). Dividing through
by \(2^g\) gives
\[
 h+2^{g-2}h^2+v^2=t\bmod Q,\qquad
 Q=P/2^g,\quad t=(N_s-1)/2^g\bmod Q .
\]
For each sign and slope a point of this conic in the
allowed region determines at most one actual start, by
the integer value of \(x^2+8y^2\). Bound the number of
such starts by counting points before division by \(W\).

For an odd prime \(p\mid L\), completing the square gives
\(x^2+2^g v^2=N_s\bmod p\) with nonzero right side.
The zero-frequency count is \(p-(-2/p)\), using the
Legendre symbol. For a nonzero frequency the absolute
exponential sum is at most \(2\sqrt p\). Indeed insert
an additive character for the equation. The zero
multiplier contributes zero, and the two quadratic
Gauss sums at a nonzero multiplier have product \(p\)
times a fixed unit phase times an inverse-multiplier
phase. After normalization the remaining sum is a
classical Kloosterman sum with nonzero linear coefficient.
Apply Weil's bound, or the trivial Ramanujan sum when
the inverse coefficient is zero.

At \(2^a\parallel Q\) there is one \(h=h(v)\) for
each \(v\) because the derivative in \(h\) is odd
and the equation has one solution modulo two. Removing
the common power of two in a frequency pair leaves a
primitive pair \((u,w)\) at conductor \(2^n\).
For \(n\ge2\) translate \(v\) by
\(b=2^{\lceil n/2\rceil}\). The difference of \(h\)
is \(-2bv/(1+2^{g-1}h)\bmod 2^n\). The sum on such
a translation orbit vanishes unless
\[
 w=2u\,v/(1+2^{g-1}h(v))\bmod 2^{\lfloor n/2\rfloor}.
\]
For even \(u\) this is impossible. For odd \(u\) at most
two classes of \(v\) modulo \(2^{\lfloor n/2\rfloor}\)
qualify. The map \(v\mapsto v/(1+2^{g-1}h(v))\) is
an isometry since
\[
 h(v)-h(v')=-(v-v')(v+v')/
       (1+2^{g-2}(h(v)+h(v'))).
\]
The primitive sum is at most
\(2\cdot2^{\lceil n/2\rceil}<3\sqrt{2^n}\).
The trivial bound covers \(n=0,1\). Restoring common
powers and multiplying over the CRT components, every
frequency \((r,s')\) has absolute sum bounded by
\[
 3\cdot2^{\omega(L)}\sqrt{Q\gcd(r,s',Q)}.
\]
The independent prime-researcher review checked the
stationary condition, the two signs and the odd factors.

### Finite rectangle error

For an interval of at most \(Q\) indices the normalized
Fourier mass at zero is at most one. At a nonzero
frequency \(r\) it is at most \(1/(2|r|)\) for the
least absolute representative. On nonzero multiples
of \(d\mid Q\) the mass is at most \(U/d\) with
\(U=1+\log Q<2^{28}\). Majorize
\(\sqrt{\gcd(r,s',Q)}\) by the sum of \(\sqrt d\)
over common divisors. For every rectangle the nonconstant
terms then cost at most
\[
 3\cdot2^{\omega(L)}\sqrt Q
 \sum_{d\mid Q}\sqrt d\left(2U/d+U^2/d^2\right).
\]
At \(k=128\), \(Q<2^{215419879}\) and
\(\tau(Q)<2^{2063688+28}\). Even bounding each summand
by \(2^{57}\) gives a per-rectangle error below
\(2^{111837403}\). Allowing both signs and all slots
and dividing by \(W\) gives less than \(2^{-4935250}\).
Decreasing \(k\) to 36 costs at most 130 more bits in
this bound. Another \(2^{36}\) rectangles per sign and
slot still leave an error below \(2^{-4900000}\).
The intervals fit since \(x<0.4D\), \(y<0.15D\),
\(2^{g}\ll L\), and \(Q=2DL/2^g\).

The zero-frequency density is
\[
 \frac{1}{Q}\prod_{p\mid L}(1-(-2/p)/p).
\]
With the coarse product bound 32, the whole rectangle
at \(k=128\) already suffices. The lengths in \(h,v\)
are at most \(D/2^g,\ D/2^{k+2}\). With
\(W>DR/(2^{53}L)\) the main term after summing all
slots and signs is at most \(2^{56-k}=2^{-72}\).

### Annulus refinement

For fixed \(s\) the possible norms lie in an interval
of length \(A=2DCR>D^2/2^{28}\). Divide \([0,D)\)
into \(2^{36}\) equal strips in \(x\). In each take the
full interval of positive \(y\) compatible with that
strip and the norm interval. This is an analytic cover,
requiring no enumeration. For either sign give every
included lattice point its positive quadrant cell of
sides \(2^{g-1},2^k\) in \(x,y\). These cells have
disjoint interiors within one sign. Varying \(x\)
within a strip changes \(x^2\) by at most \(D^2/2^{36}\)
since \(x<0.4D\). The extra change in \(x^2+8y^2\)
inside a cell is below \(A/1024\) since \(m-g>100\).
The two enlarged endpoints together cost less than
\(2A/256+A/1024<A/64\). Hence the rectangles' total
number of lattice positions per sign times the cell area
is at most \((65/64)\pi A/(4\sqrt8)\), the area of an
enlarged quarter of the elliptical annulus.

Through 4,096 evaluate the odd zero factors directly.
For remaining primes bound each by \((1-1/p)^{-1}\).
The earlier upper bound 32 includes 2, giving an upper
bound for the odd zero product of
\[
 16\prod_{3\le p\le4096}
 (1-(-2/p)/p)(1-1/p)<1.936
\]
with the product over primes. Using \(W>0.99A/P\)
and both signs, the combined main term is bounded by
\[
 \frac{R}{2^k}\frac{65}{64}\frac{100}{99}
 \frac{\pi}{\sqrt8}\,(1.935653461)
 <\frac{29715951}{2^k}.
\]
The [exact rational checks](quadratic_layers.py) use
\(22/7\) and \(14/5\) in the numerator and denominator
bounds respectively.

A second improvement applies to the earlier
Brun–Titchmarsh estimate. Any \(w\) between \(B\)
and \(B^2\) with no prime factor through \(B\) must
itself be prime. The dyadic binomial estimate gives
at most \(2^{j+1}/j\) primes in \((2^j,2^{j+1}]\).
Thus the reciprocal-square charge is at most
\(4/(25B)+1/B^2\) including the integer tail above
\(B^2\). The full false-hit probability is below
\(5.086\cdot10^{-8}\). Combining this with the annulus
calculation gives the following upper bounds, rounded up.

| Retained \(k\) | Any omitted representation | Total including false hits |
| ---: | ---: | ---: |
| 96 | \(3.76\cdot10^{-22}\) | \(5.09\cdot10^{-8}\) |
| 64 | \(1.62\cdot10^{-12}\) | \(5.09\cdot10^{-8}\) |
| 56 | \(4.13\cdot10^{-10}\) | \(5.13\cdot10^{-8}\) |
| 48 | \(1.06\cdot10^{-7}\) | \(1.57\cdot10^{-7}\) |
| 47 | \(2.12\cdot10^{-7}\) | \(2.63\cdot10^{-7}\) |
| 36 | \(4.33\cdot10^{-4}\) | \(4.33\cdot10^{-4}\) |

Thus \(F\) may be replaced by
\(\sum_{j=0}^{46}\Delta^{2^{3+2j}}\) under the existing
\(1/3000000\) allowance, for every adaptive query at once.
This is a probabilistically charged approximation.
The final proof and independent replay remain required.
The reduction removes the high layers where the explicit
enumeration was cheapest. It gives no measured gain
on the dominant low layers, including \(j=0\).

Checks covered 84 binary prime-power Fourier tables,
6,096 translations, 296 odd-prime tables and 84 signed
toy rectangles with 30 actual representations. FFT
checks are numerical controls. The bounds use the
argument above and rational inequalities. The first
and refined runs used 1.42 and 1.26 wall seconds,
1.27 and 1.19 CPU seconds, peak 56,639,488 bytes
on one low-priority M4 core. Use the same Python command
as for the preceding controls.
