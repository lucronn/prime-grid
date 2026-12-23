# One nonlinear parameter for many short roots

## Protocol · 2026-12-16

The [fitted-bank result](bank_rank.md) concerns
linear forms of common free residues. Test whether
a single residue \(\theta\bmod N\) and rational
functions \(P_i(\theta)/Q_i(\theta)\) of low degree
can encode many short signed roots. Allow all
coefficients to be fitted **after** observing the
candidate and challenges. Require each evaluated
denominator to be a unit modulo the candidate.
Use the existing TF28 supply, 32 scalar or 13
torus trials, two proof paths and 76 days reserved.

1. Over the rationals let \(u_i^2=d_i\) for
   independent signed prime arguments and set
   \(\theta=\sum u_i\). Try recovering \(u_i\)
   from the polynomial of the sum with term \(i\)
   omitted by substituting \(\theta-u_i\) and
   reducing \(u_i^2=d_i\). Check the denominator
   and identify the minimum possible rational
   degree for any one parameter in characteristic
   zero using private valuations and the number
   of conjugates above a fixed coordinate. Try
   evaluating all maps by sharing products or
   compressed compositions. Price the generation
   of a parameter passing the checks separately.
2. At finite \(N\), clear each denominator in the
   checked equation to get \(G_i(T)\). Remove any
   common numerator and denominator factors without
   assuming they stay units implicitly. Look for
   an explicit small integer in the ideal when
   the \(G_i\) have no common complex root.
   Try a low-degree Bézout matrix or generic linear
   combinations and a resultant. Bound coefficient
   growth, possible vanishing equations and constant
   outputs. Obtain actual degree cutoffs for 128-bit
   and 192-bit fitted coefficients, and for independent
   sixth-power traces if possible. Address the effect
   of large coefficients stored implicitly.
3. On the reused TF64 inputs with deterministic
   proof and replay, try the first two through
   five primes above 13 as signed arguments.
   Check reconstruction from every sign pattern on
   known primes. Count poles and collisions, including
   a planted dependent example and one composite
   with an aggregate root. Independently evaluate
   the polynomials by a second recurrence or
   quotient algebra. Compare literal powers, the
   aggregate check, uniform and TF997 through proof
   and replay. Include the cost of every proposed
   parameter and all failed inputs. Do not treat
   parameter generation from known roots as an
   achieved speedup. Keep all reserved sets untouched.

### Controls fixed before the main run

Use \(d=\ell(\ell/N)\) and \(u=\ell^{(N+1)/4}\).
Compare direct verification with generating the sum
by all the powers, then checking the polynomial and
one derivative gcd. Include the cost of an alternative
pair construction by first extracting a square root of
\(d_1d_2\), then one of \(d_1+d_2+2\sqrt{d_1d_2}\).
On a multiple root, record the collision and check
the individual proposed powers as a fallback when
available. Time these branches, counting all powers
and all candidates. Use Newton identities for an
independent polynomial check and compare the sum
polynomial with the resultant of its two halves
at the test parameters. Reproduce the agent's four
auxiliary primes 7, 79, 103 and 127 and its two
planted examples at 55. For the saturation test
take planted solutions in two scalar or two trace
equations, introduce a repeated common factor
with a nonmonic primitive part, and test content,
a denominator failure and constant equations.

Price groups of 1, 2, 3, 4, 5, 8, 16 and 32 with
a shorter final group when needed. Charge a group
as soon as it is reached. Use the 32-argument
[short scalar law](signed_root.md), one full proof
and replay and the same overrun allowance as
[signed_price.py](signed_price.py). Assess simple
roots for small groups by a norm and for the full
bank by an independent random weighting.

### Compressed monomials

Also test an extension suggested by the agent.
Allow \(r\) arbitrary initial units, followed by at
most 395 multiplicative gates, each taking at most
two earlier units with either sign of exponent.
Fit a new rational factor of height \(2^H\) into
**each gate** and again at each output. Require
32 signed roots of distinct short prime arguments.
Seek a small integer dependence of the gate and
output equations. Bound the relation lattice using
reverse elimination of the graph where all gates
double one parent, after maximizing a sum of squared
minors. Compare direct determinants and the
elimination on tiny graphs, including divisions
and short multipliers. Check the height cutoff by
rational arithmetic at \(H=128,192\). This is
a test of a successful full bank. Determine whether
the same obstruction applies to an early exit.

## What the single value certifies

Let \(u_i^2=d_i\) with \(d_i=\pm\ell_i\) for distinct
odd primes. For a subset \(S\) write
\[
 F_S(T)=\prod_{\epsilon\in\{\pm1\}^S}
 (T-\sum_{j\in S}\epsilon_j u_j),\qquad F_\emptyset(T)=T .
\]
Write \(F_{S-i}(T-u_i)=A_i(T)-u_i B_i(T)\) by reducing
the square. Thus \(F_S=A_i^2-d_iB_i^2\) over the integers.
At \(\theta=\sum u_j\), one recovers \(u_i=A_i/B_i\).

Over a field of odd characteristic with all \(d_i\)
nonzero, the denominator vanishes at that sum exactly
when another tuple yielding it reverses sign at \(i\).
This follows by evaluating both \(A_i-u_iB_i\) and
\(A_i+u_iB_i\). The simultaneous unit condition on
the denominators at a modular root is therefore
\(\gcd(F'_S(\theta),N)=1\), checked over the algebraic
closure at each prime divisor. In particular if any
local radicand is a nonsquare, Frobenius moves the tuple
while fixing its sum, forcing a multiple root. Given
the unit check, the recovered fractions square to the
required values directly modulo the entire \(N\),
even with repeated factors. Require \(2\prod_i d_i\)
a unit throughout. At 55 the two radicands 17 and 127
give a spurious root zero with zero derivative. Neither
has a square root. The pair 59 and 331 gives a simple
root 3, derivative 48, recovering 2 and 1.

An independent formula from implicit differentiation is
\[
 u_i=-2d_i\,(\partial F_S/\partial d_i)(\theta)/F'_S(\theta).
\]
Differentiate the identity with the \(u_i\) as
indeterminates and multiply by \(u_i\). Squaring the
cleared expression and subtracting \(d_i(F'_S)^2\)
gives zero modulo the monic \(F_S\), since it vanishes
at every generic sign tuple. The integer remainder
identity specializes even on composite inputs.

### Degree and collisions

In characteristic zero a field containing all \(t\)
roots has degree at least \(2^t\). Each private prime
is unramified in the other fields and the corresponding
root has valuation \(1/2\). All sign sums are distinct
by the independent sign changes. For the regular
[sixth-power traces](bank_rank.md) the same field bound
is \(6^t\) using the private valuation \(-1/6\) and
unramifiedness in the other splitting fields. Here
require actual distinct split primes above \(2^{28}\),
not merely norm integers known to be nonsixth powers.
A denominator six forces extension degree at least six
by ramification at any prolongation. For either degree
\(a\), an algebraic parameter giving all outputs has
at least \(a^{t-1}\) conjugates over a fixed output.
A nonconstant map \(P_i/Q_i\) must have degree at least
that large by \(P_i-u_iQ_i=0\). The signed sum attains
the bound, since \(A_i\) has degree \(2^{t-1}\).

Even modulo a TF28 **prime**, collisions are impossible
for at most 22 distinct short arguments. A collision
gives a zero signed subsum on some support of size
\(s\). For \(s=1\) the unit guard suffices. Otherwise
take the product of all signed sums on that support
with one sign fixed. This is a nonzero rational integer.
Flipping the fixed sign changes an even number of signs
after reindexing, and all other flips permute the terms.
One factor reduces to zero, so \(N\) divides the product.
Its absolute value is at most
\((s2^{96})^{2^{s-1}}\le2^{211812352}<N\) for \(s\le22\).
This gives an unconditional guard on the *first group*
with no numerical independence assumption on its roots.

For 32, weight each \(u_i\) by a uniform independent
integer in \(1,\ldots,2^{192}-1\), using its square
to scale \(d_i\). A collision requires one of
\((3^{32}-1)/2\) nonzero linear equations up to sign.
Fixing all but one active weight leaves at most one
solution. Thus the risk for all signs at the first
true prime is below \(2^{-142}\). Reject or factor
nonunit weights on composites. Independent weighting
costs 768 extra bytes. The first prime is defined by
a fixed candidate order, independently of weights.
If arguments repeat, resample or charge this event
before using the private-prime bound. In the weighted
law the probability of a repeat or a draw below the
sieve limit is at most
\((\binom{32}2+32\cdot 2^{28})13400/2^{192}<2^{-145}\)
using the maximum mass in [the packing test](quotient_rank.md).
The prices charge this event as a failure.

### Computational cost

A balanced split gives
\[
 F_S(\theta)=\operatorname{Res}_Z(F_A(Z),F_{S-A}(\theta-Z)).
\]
The two inputs have degree 65,536 for a full bank of
32, compared with degree 4,294,967,296 for the expanded
polynomial. A dense array of just 65,537 fixed-width
residues at this size needs over 2.7 TB, before any
polynomial arithmetic. This is a cost of that layout.
At a simple root the unique common root of the two halves
can also be recovered by a linear gcd over a field.
Any compressed arithmetic circuit for \(F_S\) with
variable radicands could share its products when
computing all partial derivatives by reverse differentiation.

Generating a random \(\theta\) succeeds on at most
\(2^{32}/N\) of the prime field. Splitting \(F_S\)
by quadratic characters with a random shift still
uses an exponent of \(N\)-scale bit length in a
polynomial algebra. For two, one may first take
\(v=(d_1d_2)^{(N+1)/4}\), then take the same power
of \(d_1+d_2+2v\). On primes the latter is the
square of a sum or difference, so the second power
gives an aggregate root. The construction still
costs two long powers. Reusing a root for arguments
\(r_i^2d_0\) collapses the distinct square classes to
one and forfeits the repeated composite suppression.

### Reused controls and prices

Run `/usr/bin/time -l nice -n 15 python3 -B bank_parameter.py`.
Newton identities and a split resultant agreed with
the direct recurrence on 76 TF64 prime/size pairs and
16 auxiliary pairs. On the 19 primes of the 25-position
TF64 pool, all 1,140 sign tuples gave unique sums and
all 4,864 fractions recovered their coordinates. On
the auxiliary primes 60 of 240 tuples collided and 244
of 1,024 fractions had poles, exactly matching the
agent's direct enumeration. Repeating an argument
gave two collisions among four tuples.

Uniform retained all 25 with 19 primes. TF997,
direct powers, sums and the pair construction each
retained exactly the 19 primes, for a descriptive
lift of 25/19 and full recall on this reused pool.
Every retained input went through Lucas proof and
each prime through independent replay. In one run
uniform and TF997 took 0.143 and 0.257 ms. For sizes
2 through 5 the literal checks used 44, 63, 82 and
101 powers, taking 0.168, 0.192, 0.200 and 0.219 ms.
The sums used 50, 75, 100 and 125 powers and took
0.305, 0.441, 0.745 and 1.771 ms, including 0.122,
0.235, 0.523 and 1.529 ms in verification. The pair
construction used 50 powers and 0.467 ms. Counts are
more informative than these submillisecond timings.
No new ranking labels or holdouts were used.

With 32 independent [weighted short draws](signed_root.md)
under the same Dirichlet GRH and supply assumptions, a
group starting after \(j\) previous checks is reached
on composites only if those checks were soluble. Use
the same necessary even character for all draws at
each composite. Its ideal prefix has probability
\(2^{-j}\), and the shared-draw pair variation
allowance is \(32\cdot10^{-16}\). Thus for group size
\(g\), the first and second moments of the dominating
group count use sums of \(2^{-ig}\) and
\((2i+1)2^{-ig}\) over \(0\le ig<32\). The previous
variance and one-sided overrun calculation applies,
allowing one first prime. At 32 exactly one group is
charged for every candidate. Subtract the false-pass
union, overrun, sampling error and any pole risk.

| Group | Allowed seconds per reached group | Product times | Conditional chance |
| ---: | ---: | ---: | ---: |
| 1 | 1.31637 | 196 | 68.338% |
| 2 | 1.96916 | 294 | 68.594% |
| 3 | 2.29565 | 343 | 68.630% |
| 4 | 2.45779 | 367 | 68.645% |
| 5 | 2.53799 | 379 | 68.651% |
| 8 | 2.61065 | 390 | 68.655% |
| 16 | 2.61840 | 391 | 68.655% |
| 32 | 2.64459 | 395 | 68.655% |

These are requirements on **generation plus checking**,
with 76 days reserved, a millisecond per position for
access, one 25.72-day proof and a second independent path.
The historical T4 rate is extrapolated. Current generators
already exceed the allowance on the first power. The
projected direct median stays at 325,150 T4-years.

## A fitted nonlinear formula at the finite modulus

Clear the checked equation to get
\(G_i=P_i^2-d_iQ_i^2\) or
\(G_i=m_i(P_i^3-3P_iQ_i^2)^2-c_iQ_i^6\).
Allow degree \(\le D\) and absolute integer coefficients
\(\le 2^H\) after fitting. Require unit denominators.
A zero polynomial would give a rational-function root
of an irreducible constant equation and hence a rational
constant root, impossible here. Put \(L=\max\deg G_i\).
If \(L=0\), any equation gives a nonzero integer multiple
of \(N\), already too large for the coefficient bounds
below at \(D=0\). The same row norm bound applies to a
nonzero constant at any of the tested \(D\).

Suppose \(L\le aD<a^t\). A common complex zero has
some denominator zero by the degree argument. Thus
every irreducible factor of the primitive rational gcd
\(J\in\mathbb Z[T]\) divides a denominator. Gauss's
lemma gives unit \(J(\theta)\) modulo \(N\), including
repeated factors, arbitrary content in \(G_i\) and
nonmonic \(J\).

Use the original coefficient rows \(T^jG_i\),
\(0\le j<L\), with \(2L\) columns. The rational row
span contains \(J\). Divide out \(J\) for this span
argument alone. If the quotients are constants the
claim follows at once. Otherwise choose one of
maximal degree \(b\) and a rational linear combination
coprime to it. Such a combination avoids finitely
many proper subspaces since the total gcd is one.
Bézout gives multipliers of degree less than \(b\)
for these two polynomials, taking a constant inverse
if the second is constant. Multiply back by \(J\).
Choose a nonsingular maximal rank minor \(\Delta\)
in the **original** rows. By Cramer's rule on its
columns, \(\Delta J\) is in their integer span.
Evaluating at \(\theta\) forces \(N\mid\Delta\).
This eliminates the potential height cost of factoring
out a common base point, including on composite moduli.

For the norm use
\[
 C_a(D)=[X^{aD}]\, (1+\dots+X^D)^{2a}
 =\sum_{j(D+1)\le aD}(-1)^j {2a\choose j}
 {aD-j(D+1)+2a-1\choose 2a-1}.
\]
By coefficient domination the Euclidean norm of a
product of \(a\) inputs is at most \(2^{aH}\sqrt{C_a(D)}\).
The sum of absolute coefficients of the scalar equation
is at most \(2^{192}\), and the trace equation has
\(16m+c\le20m\le3260\cdot2^{192}\). By Hadamard,
with \(b=1,3260\) respectively,
\[
 \log_2|\Delta|\le aD\left(2(192+aH)+
                  \log_2(b^2 C_a(D))\right).
\]
When the right side is below \(n-1\), divisibility
is impossible. The largest degrees excluded by this
bound for a full bank are as follows.

| Height exponent | 32 signed squares | 13 sixth-power traces |
| ---: | ---: | ---: |
| 128 | 175,267 | 26,320 |
| 192 | 138,109 | 19,313 |

Run `/usr/bin/time -l nice -n 15 python3 -B bank_saturation.py`.
Rational logarithm enclosures checked both sides of
each crossing, matching the agent's cutoffs. Fitted
solutions modulo \(59^2\) and \(337^2\) gave nonzero
multiples before and after inserting \((3T+2)^a\)
and nontrivial content. The common factors caused
the ordinary resultants to vanish. Original-row
minors of ranks 4, 6, 12 and 18 had lengths 66,
88, 705 and 922 bits. With \(P=Q=T\) at zero modulo
55, the minor 256 shows why the unit guard matters.
Large coefficients represented implicitly can avoid
the height bound. High formal degree can be cheap
by repeated squaring. The [multiplicative case](bank_forest.md)
requires a separate argument.
