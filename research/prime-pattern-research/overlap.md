# Can simultaneous quadratic nonresidues reveal compositeness?

## Protocol · 2026-12-16

For odd \(N\) and units \(a,b\), let \(x_q(a)\) be the bit
that equals one when \(a\) is a quadratic nonresidue at \(q\).
Write \(J_N(a)\) for the negative Jacobi bit. Test
\[
 F_N(a,b)=\sum_{q^e\parallel N} e\,x_q(a)x_q(b)\pmod2,\qquad
 D_N(a,b)=F_N(a,b)+J_N(a)J_N(b)\pmod2 .
\]
The proposed composite signal is \(D_N=1\). Its definition
requires hidden factors. Assess its potential separately from
whether it can be evaluated from the input.

* Prove the rejection probability under independent uniform
  units, including repeated prime factors. Test whether adaptive
  queries on products of previously drawn units can improve the
  worst case in a model revealing only Jacobi and overlap bits.
  Examine the relation to testing for a square modulo a composite.
* Try an unconditional small-input refinement on the full
  [binary interval](digit_sieve.md). Draw the two arguments
  independently from the first \(2^{128}\) positive odd integers.
  Use character sum bounds on each squarefree divisor, splitting
  small divisors, those close to the multiplier size and those
  with small complementary divisors. Target at most \(2^{-48}\)
  of raw candidates with any character bias above \(1/256\).
* Price a search using 100,000,000 consecutive inputs from a
  uniform random starting offset, wrapping at the end. Use
  trial division through \(2^{26}\), 48 pairs per survivor with
  early exit and fresh draws, a limit of 20 million queries and
  a complete proof plus independent replay. Check the variance
  of the actual sieve size and the probability of any missed
  composite. Use the ordinary independent survivor model only
  to price the existence of a prime. Determine a time per query
  including setup, discarded inputs, retries and verification.
* Try a candidate evaluator from the double cover of the
  orthogonal group. Multiplication by \(a,b\) gives commuting
  residue permutations. The commutator of their lifts gives
  an alternating bit, as does \(D_N\). Test equality and derive
  the contribution of each additive order. Check also the
  quotient by simultaneous negation, the units alone and the
  strata of prime-power order. Reject an evaluator on any
  discrepancy. Check whether fixed reciprocity characters can
  provide a substitute.
* For the finite checks exhaust unit pairs on odd moduli
  3 through 65. Independently evaluate the lift by joint cycles
  and at small sizes by Clifford products of transpositions.
  Exhaust the two-query strategies on three independent formal
  inputs in a rank-two space. Check character moments of orders
  two and eight on short odd progressions, and the sieve variance
  by exact cyclic shifts. On both signs at \(m=10,12,14\)
  sieve all odd multipliers through 17, compare with extensions
  to 97 and 997, and use 12 fresh pairs of odd integers below
  \(2^{13}\) with seed 20261216. Report nonunit gcds separately.
  Use direct factors only as labels and as an explicitly priced
  implementation of the hypothetical bit. Compare with the
  uniform-unit prediction and charge generation, trials, full
  proof and replay to each method.

The small-population checks use no trained predictor or
selection on the earlier confirmation sets. The one-year
criterion requires a usable evaluator and independent validation.

## What would suffice

An **exact** implementation of \(D_N\) on two positive odd
arguments of at most 129 bits, costing one second per query
including argument generation and gcds, would meet a conditional
one-year model on the plus-sign population below. The calculation
gives a lower estimate of **53.95%** assuming ordinary independent
survivor odds, the stated timing allowances and a previously
unsearched population. The tested implementation computes the
prime factors first. The permutation shortcut tested below
loses the signal. The one-second evaluator remains an open
mathematical problem.

The bit has a direct interpretation. For \(N=pq\) with distinct
odd primes, take a unit \(u\) with \(J_N(u)=1\). Up to exchanging
the primes its two local bits are \((1,0)\). For a unit \(b\)
with \(J_N(b)=0\), \(D_N(u,b)\) is exactly the bit saying that
\(b\) is a nonsquare modulo \(N\). Conversely, given this
square decision for every Jacobi-positive unit, let \(c(a)\)
be the nonsquare bit of \(a u^{J_N(a)}\). Its local bits are
\((c(a),c(a))\), so
\[
 D_N(a,b)=J_N(a)c(b)+J_N(b)c(a).
\]
This equivalence is for unrestricted unit arguments. The proposed
search needs only small arguments and an extremely small fraction
of exceptions in a specified population.

## Statistics of the hidden bit

Let \(t\) count the primes of odd valuation in \(N\). Use their
local bits as column \(x(a)\in\mathbb F_2^t\). Then
\[
 J_N(a)={\bf1}^{T}x(a),\qquad
 D_N(a,b)=x(a)^T(I+{\bf1}{\bf1}^T)x(b).
\]
The form is alternating. Its rank is \(r=t\) for even \(t\)
and \(t-1\) for odd \(t\), with kernel spanned by \({\bf1}\)
in the latter case. For independent uniform units, CRT gives
independent uniform columns. The first column lies in the kernel
with probability \(2^{-r}\). Otherwise the second column gives a
fair bit, so
\[
 \Pr(D_N=0)=(1+2^{-r})/2.
\]
Every prime passes. For \(t\ge2\) the probability of passing a
query is at most \(5/8\), while \(t=0,1\) are invisible to this
comparison.

### Can reusing draws improve this?

Give a predictor independent, uniform, otherwise hidden unit
columns and all their Jacobi bits. It may test \(D_N\) on any
products of sampled units and adapt to previous answers. Freeze
the coins and Jacobi bits and take the all-zero branch with \(h\)
queries. The \(i\)-th pair of products has binary coefficient
vectors \(u_i,v_i\) with
\(A_i=u_iv_i^T+v_i u_i^T\) of rank at most two.

For odd \(t\) the Jacobi bit fixes the kernel coordinate, leaving
a uniform symplectic space of dimension \(r\). Expand the
indicators of zero as sums of signs. Each independent symplectic
pair of coordinate rows \(X,Y\) contributes
\(\mathbb E(-1)^{X^T A Y}=2^{-\operatorname{rank}A}\) for
\(A=\sum c_i A_i\). Hence
\[
 \Pr(\text{all pass})=
 2^{-h}\sum_{c\in\mathbb F_2^h}
 2^{-(r/2)\operatorname{rank}(\sum c_iA_i)}
 \ \ge\ ((1+2^{-r})/2)^h .
\]
Use \(\operatorname{rank}A\le2|c|\). Fresh pairs attain the
bound. For even \(t\ge2\), split off the symplectic pair
\(e_1,{\bf1}\). The first coordinate is the known Jacobi bit.
The average for this pair is zero or one according as the
remaining linear sign is nonconstant or constant. All terms
are nonnegative, giving a lower bound \(2^{-h}\). One fixed
Jacobi-negative anchor with fresh partners attains it. Choosing
fresh first arguments with negative Jacobi bit works in both
cases. In this observation model the worst detectable case is
three odd-valuation primes. Additional information from the
actual integers lies outside the optimality proof.

## Short arguments on the target interval

Take \(m=166096404,\ L=2^m,\ K=2^{m-2}\), and sample a uniform
index among the \(K\) odd \(m\)-bit multipliers in \(N=Lk\pm1\).
Let \(X=2^{128}\), \(\epsilon=1/256\), and
\[
 B(d)=X^{-1}\sum_{0\le i<X}\left(\frac{2i+1}{d}\right).
\]
The following unconditional bound allows using 129-bit inputs
even though the hidden prime factors may have millions of bits.
For either sign, **fewer than \(2^{-66}\)** of the raw candidates
have any squarefree divisor \(d>1\) with \(|B(d)|>\epsilon\).

### Moment bound

For a nonprincipal primitive character modulo odd \(f\), a sum
over any interval has absolute value at most
\(\sqrt f(1+\log f)\). Expand in additive characters. Each
nonzero Fourier coefficient has magnitude at most \(1/\sqrt f\)
by the Gauss sum formula. Pair positive and negative frequencies
and use \(f/(2j)\) for the geometric sum at frequency \(j/f\)
up to \(f/2\). The same bound works on a progression with step
prime to \(f\) by translating the argument. For squarefree
odd \(d>1\) the Jacobi character is primitive, so this already
settles \(d\le2^{224}\) after dividing by \(X\).

For a progression \(\mathcal I\) of \(H\) odd integers with
step a power of two divisible by four, put \(W=2X\). For
positive integer \(j\),
\[
 \sum_{d\in\mathcal I} B(d)^{2j}
 \le H(2/X)^j(1+\tfrac12\log W)^{\binom{2j}{2}}
       + W^j(1+2j\log W).
\]
Expand the product of \(2j\) arguments. If it is a square,
pair the appearances of each prime in the squarefree parts.
Each argument is its own square factor times one odd edge
factor for each incident pair. For fixed edge factors the
number of choices of square roots is at most \(W^j\) divided
by the product of all edge factors. Sum each odd edge variable
to \(W\) using the odd harmonic bound \(1+\frac12\log W\).
This may count a tuple several times. After dividing by \(X^{2j}\)
it gives the stated coefficient of \(H\).

For a nonsquare product \(P=fv^2\) with \(f>1\) squarefree,
quadratic reciprocity gives a constant sign on \(\mathcal I\)
times \((d/f)1_{(d,v)=1}\). Expand the indicator by Möbius
inversion. Terms imposing a divisor sharing a prime with \(f\)
vanish. On every other term divide by the imposed divisor.
The resulting progression still has the same step. The interval
bound therefore costs at most
\(2^{\omega(v)}\sqrt f(1+\log f)\le\sqrt P(1+\log P)\).
This proves the second term of the moment bound, including
imprimitive characters.

### From integer progressions to divisors

Denote the two terms after division by \(\epsilon^{2j}\) by
\(H\rho_j+R_j\). This bounds the count of bad \(d\) in the
progression, even counting nonsquarefree denominators. Split at
\(2^m\) and \(2^{m+c}\) with \(c=221\).

* For \(2^{224}\le d<2^m\), a given odd \(d\) in the band
  \([2^i,2^{i+1})\) divides a fraction at most
  \(1/d+1/K\le3/2^i\) of inputs. Split each band into the two
  odd classes modulo four. With \(j=1\), summing gives at most
  \(3(m\rho_1/2+4R_1/2^{224})\).
* In the middle range each \(d\) divides at most one input.
  Use \(j=4\) on the two odd classes modulo four to bound this
  contribution by \(2^{c+1}\rho_4+2R_4/K\).
* For \(d\ge2^{m+c}\), fix the odd cofactor \(v=N/d<2^{m-c}\).
  As the input index varies over multiples of \(v\) in the
  progression, the quotients \(d\) form a progression of step
  \(2L\) and length at most \(K/v+1\). There are at most
  \(2^{m-c-1}\) possible cofactors. Use \(j=1\) to get
  \((1+m\log 2+2^{1-c})\rho_1+2^{1-c}R_1\).

The base-two logs of the bounds are below \(-67.92,-67.59,-67.50\).
The original calculation with all integer edge variables,
all cofactors and \(c=208\) already gave a total below \(2^{-52}\).
Independent review verified the three ranges and supplied the
odd harmonic refinement. No hypothesis on zeros of L-functions
or on the number of primes in this interval enters this result.

### From character bias to rejection

Draw two arguments independently from these \(X\) odd integers.
Any nonunit gives a proper gcd since both arguments are below
the candidate. On the other inputs compute \(D_N\). Write
\(\eta\) for the chance that a single argument is a nonunit.
For every nonzero linear combination of the local bits, the
absolute expectation of its sign restricted to units is at most
\(\epsilon+\eta\). Its unrestricted Jacobi version is among
the bounded \(B(d)\), and the nonunits contribute at most \(\eta\).

For an input outside the exceptional set, expanding the kernel
indicator bounds the chance of a unit first argument in the
kernel by \(2^{-r}+\epsilon+\eta\). For a first argument outside
the kernel, a unit second argument passes with unconditional
probability at most \((1-\eta+\epsilon+\eta)/2\). Therefore
\[
 \Pr(\text{both units and }D_N=0)
 \le (1-\eta)(1+\epsilon)/2+(2^{-r}+\epsilon+\eta)/2
 \le 5/8+\epsilon=161/256
\]
whenever \(t\ge2\). This applies separately to every covered
integer and every fresh pair.

## Why the proposed fast evaluations fail

### Commuting permutations

Let the units act by multiplication on a union of additive-order
strata modulo \(N\). Lift the two commuting permutation matrices
to the Pin double cover of the orthogonal group. Their commutator
is \(+1\) or \(-1\), independent of the two lift choices. Real
character lines give a simple formula. Let \(x_i,y_i\) be the
negative eigenvalue bits for the two operators on these lines,
including multiplicities. Conjugate pairs of nonreal characters
give real rotation planes whose lifts commute. On a real line a
negative sign lifts to a Clifford generator. Distinct generators
anticommute. Moving one product of lifts past the other therefore
gives the bit
\[
 C=\left(\sum x_i\right)\left(\sum y_i\right)+\sum x_i y_i .
\]

The stratum of additive order \(d\mid N\) is the regular action
of the units modulo \(d\) pulled back to the units modulo \(N\).
Its real characters are all products of subsets of the quadratic
characters for primes dividing \(d\), each once. Each prime
power stratum gives the local bit in the first sum and the local
overlap in the dot product. A stratum with precisely two distinct
primes \(p,q\) gives zero in both linear sums but contributes
\(x_p y_q+x_q y_p\) to the dot product. Every stratum with
more distinct primes gives zero throughout by even multiplicity.

Keeping only additive orders that are prime powers gives
**exactly \(C=D_N\)**. On all residues, the two-prime
contributions cancel this bit identically. Equivalently the
multiplicity of the real character on a subset \(S\) of the
prime divisors is
\[
 \prod_{q\in S}e_q\prod_{q\notin S}(e_q+1).
\]
Only the subset of odd-valuation primes has odd multiplicity.
Projecting to invariants under any subgroup of units keeps
each real character in full or drops it altogether. Hence the
same cancellation holds after folding by negation or by any such
subgroup. For example \(N=15,a=2,b=7\) gives \(D_N=1\), while
both full and folded commutators vanish. Keeping only units
works for two distinct primes of exponent one, but misses
other cases. Constructing the prime-power strata directly
already asks which divisors of the input are prime powers.

### Fixed reciprocity data

For fixed arguments with independent rational square classes,
the two quadratic bits on primes are independent characters on
units modulo a sufficiently divisible fixed modulus \(M_0\).
Take classes \(g,h\) with respective bits \(10,01\). By Dirichlet's
theorem choose three distinct primes in the classes
\(g,h,(gh)^{-1}\) and three others in \(gh,1,(gh)^{-1}\).
All can exceed any fixed sieve depth. Both products are
\(1\bmod M_0\), and their global Jacobi bits match, but their
overlaps are one and zero. This survives any enlargement by a
fixed finite collection of Dirichlet characters. It obstructs
a universal evaluator from that information. This argument
does not assert those examples occur in the finite target interval.

## An explicit budget for a working evaluator

Use the plus sign, a uniformly random starting index and a block
of \(A=10^8\) successive distinct raw inputs. The starting index
has \(m-2\) bits. Each position is marginally uniform, including
at wraparound. Sieve by odd primes through \(Y=2^{26}\). A
segmented implementation can strike one offset class per prime
using a common start and step, with 12.5 MB for the input bitmap.

**Supply.** Write \(P=\prod_{3\le p\le Y}p\) and
\(V=\prod_{3\le p\le Y}(1-1/p)\). The elementary factorial
and Euler product estimates in [probe.md](probe.md) give
\(\log_2 P\le2Y+26\) and \(0.057<V<0.068\).
For the latter use the two-sided error
\(1.41/\log Y+3/\sqrt Y\) and \(1.78<e^\gamma<1.782\).
The lower constant follows from \(H_{4096}-\log4097\).
Replacing the start by a uniform residue modulo \(P\) and
ignoring wrap costs less than \(2^{-255}\) in probability.

For this random translate the survivor count \(S\) has mean
\(AV\) and variance at most \(AV\). Indeed the joint survival
at distance \(h>0\) equals
\[
 C\sum_{\substack{d\mid P\\d\mid h}}\prod_{p\mid d}(p-2)^{-1},
 \qquad C=\prod_{p\mid P}(1-2/p).
\]
Sum with weight \(2(A-h)\) for \(1\le h<A\). Multiples of
\(d\) contribute at most \(A^2/d\) by integration. The resulting
Euler product is \(A^2V^2\), bounding \(\mathbb E S(S-1)\).
Consequently \(5.6\) to \(6.9\) million survivors suffice as
a planning range with probability of falling outside it at most
\(0.00068+2^{-255}\) by Chebyshev.

**Composites with \(t\le1\).** Write \(N=p f^2\) with \(p\)
prime or 1. A composite survivor has \(f>Y\). Up to
\(f\le2^{m/4}\), the possible \(p\) form a progression with
step \(2L\) of length at least \(2^{m/2-3}\), entirely above 1.
The [Gram bound](probe.md) gives a prime fraction below
\(7\cdot10^{-8}\). Sum the input frequency bound \(1/f^2+1/K\)
over these \(f\). Up to \(2^{2m/3}\) in the remaining range
use the same frequency bound without requiring primality. For
larger \(f\), there are at most \(2^{2m/3}\) possible cofactors,
each fixing \(f^2\bmod L\), with at most four roots below \(L\).
The total raw probability is below
\(7\cdot10^{-8}/Y+2^{-256}\). Across all offsets the union
bound is below \(1.036\cdot10^{-7}\). For exceptional short
arguments the corresponding block risk is below \(1.282\cdot10^{-12}\).

**Calls and errors.** Draw fresh pairs until rejection or 48
consecutive passes. At the first input to pass all 48, spend
one complete Proth test and an independent verification on
success. Count a composite reaching that test as a failed run.
At most \(6.9\cdot10^6(161/256)^{48}<0.001483\) probability
is lost to false passes on the covered composites. Conditional
on the block, preassign independent random streams to its inputs.
The sum of all covered composite query counts, plus 48 for
a first prime, has expectation at most 18,593,733. Each count
is between 1 and 48. Hoeffding puts the chance of exceeding
20 million below \(2^{-256}\). These are upper bounds even
when the process stops early.

**Conditional discovery.** Assume a previously unsearched block,
independent prime indicators conditional on the sieve with
marginals \(p=e^\gamma26/(2m)\), and the stipulated proof and
replay speeds. This is a density scenario for the actual block,
including a short interval relative to the size of the candidates.
It would ordinarily need 4,972,340 tests plus a replay or
355,449 T4-years. The modeled chance with the exact bit is at least
\[
 1-(1-p)^{5600000}-0.002163 > 53.95\%.
\]
The ordinary \(p\) is about \(1.39401\cdot10^{-7}\).
A marginal \(1.246\cdot10^{-7}\) still suffices under this model.
Dependence or prior discoveries could change the forecast.

Reserve 30 days for setup, sieve, generation, I/O and cleanup,
45 days for interruptions and retries, and 26.11 days each
for the deterministic proof and separate replay. The remaining
time permits **1.02828 seconds per query**, including sampling,
proper gcds, Jacobi symbols and evaluating the overlap. At
one second per query the cap is 358.702 days. These are design
allowances. The proof rates extrapolate historical T4 arithmetic.
The fast overlap operation has no measured implementation.
The ledger's discovery estimate receives no discount.

## Finite checks

Run [python3 -B overlap.py](overlap.py) and
[python3 -B overlap_check.py](overlap_check.py). The unit-pair
checks exhausted 31,872 cases with 2,994 nonzero disagreement
bits. The full and folded permutations missed all 2,994.
The units-only calculation disagreed 702 times. Prime-power
strata agreed on all inputs. A second implementation multiplied
the Clifford words of transpositions directly on 224 cases.
For the 4,096 two-query strategies on three formal inputs the
all-pass counts out of 64 were 28, 40 and 64 with frequencies
1,512, 2,100 and 484. Two fresh pairs would give 25 out of 64.
All 24 moment expansions and 75,075 sieve shifts passed.

In the small binary check, 3,886 of 10,752 inputs survived
through 17. Of these, 1,181 were prime and all passed. The
12-pair gcd control kept 3,063. Adding the factor-assisted bit
kept 1,199, a 3.24103× yield at this small size. Trial division
through 97 and 997 kept 2,606 and 1,726. A sequential replay
on the composites used 7,029 pairs, rejecting 263 by a gcd,
2,424 by the overlap and leaving 18. Uniform **unit** draws
would leave 30.32 in expectation, including all 21 blind
composites. Small nonunits can reject even these. This was one
fixed-seed arithmetic control using the true factors.

The timed implementation performs all gcds before evaluating
the surviving overlaps. Including generation, tests, proof and
replay, the baseline took 0.0228 s, gcds alone 0.0315 s,
gcds and factored overlap 0.1443 s and trial division through
997 took 0.0299 s. Independent labels and early-exit replay
cost another 0.0887 s. Both scripts ran on Apple M4, Python
3.14.6, in 0.73 s wall, 0.68 s CPU, under 25 MiB peak RSS.
Independent mathematical review agreed on the query optimality,
finite character bounds, blind cases and reciprocity obstruction.
