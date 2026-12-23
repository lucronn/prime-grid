# Can a short argument be evaluated by cubic reciprocity?

## Protocol · 2026-12-16

The [short bank](cubic_short.md) needs local noncube
information for at most 61 small positive arguments.
Try replacing it by an oriented cubic Jacobi symbol,
or by a small set of precomputed residue classes of
the candidate. For the first route allow an oracle
giving the oriented product at zero cost, even when
a generator or a square root of minus three would
normally be required. For the second, allow any fixed
finite set of rational congruences, including those
on the multiplier. Identify which conclusions apply
at fixed exponent and finite supply.

* For a candidate with only split factors, the local
  cubic labels of independent uniform unit bases form
  vectors over \(\mathbb F_3\). The global label is a
  fixed linear combination with orientations and
  prime multiplicities. Prove or refute that on the
  TF28 family it has exactly the prime law even with
  adaptive monomials of the bases. Quantify the
  best achievable rejection at fixed prime recall,
  including allowed unit checks and observations of
  the raw bases in the statement of scope. Compare
  the local twist rule, global nonzero-label surrogate
  and constant-one control. Test ternary vectors up
  to four factors, all nonzero weight vectors and
  a complete anchor/challenge pair.
* On every split prime through 127 and each product
  of two distinct such primes, enumerate the global
  and local bits on all residue classes using direct
  exponentiation. Include both relative orientations,
  triple powers and nonunits separately. Compare
  with the linear calculation. Look for a way to
  compute a second independent orientation without
  already finding a factor. Check the gcd consequences
  of two inequivalent roots of \(X^2+X+1\).
* For independent rational prime arguments, investigate
  the intersection of their simultaneous cubic
  splitting field with cyclotomic extensions. Test
  the prime-researcher agent's prediction of uniform
  labels up to simultaneous inversion in every fixed
  compatible rational progression in the limit.
  Distinguish the infinite progression from the finite
  TF28 block. Check small exact counterexamples among
  primes below 65,536 at \(7\bmod24\) with identical
  residue modulo \(24\cdot5\cdot7\) for arguments
  2, 5 and 7. Avoid fitting or spending a holdout.
* At the actual exponent \(n=332192807\), test whether
  arguments in the span of 2, \(k\) and rational cubes
  automatically align at every prime divisor of
  \(k2^n-1\). If so, try the first independent argument
  \(k+1\) and determine whether low-degree algebraic
  identities again force alignment. Require a proof
  for any exclusion and retain the full query and
  verification costs until an evaluator is available.

### Added before calculation

Group residues of \(p^3\) by their identical lifts from
\(p\), with a literal check through \(p=31\).
For each relative orientation at \(pq\), compare
the two directions of bit error, not just the marginals.
Use exact counts for the hidden-label experiment.
Include a bound on discarded nonunits over the actual
mask and extend the global-label argument to the GRH
short bank when possible.

For the fixed-exponent comparison, substitute
\(k=2^{-n}\bmod p\) for every prime dividing the
candidate. The agent suggested forcing independent
valuation witnesses in a short progression of arguments
\(k+u+j,\ 0\le j\le20\). Use the first 21 primes above
20, CRT for \(u\), and add the product at most 21 times
to avoid divisible squares. Check at the actual exponent
using modular powering. Count the raw exceptional
\(k=1\bmod3\) for which the odd part of \(k+1\) is a
cube and bound their contribution without running a full
sieve. Generalize the [sparse-root lift](pell_roots.md)
to cube roots with 128-bit coefficients. Seek a bound
simultaneously for every nontrivial monomial of 21
distinct 192-bit prime bases above the trial sieve,
as well as the 61 individual probes. Test by small
literal roots and deliberately planted positive controls.

A separate rational-denominator idea from the
prime-researcher agent will use \(X=2^{(n-1)/2}\),
\(d=2k\), and \(A=X+t\sqrt{-3}\). Can the cubic
symbol of \(A\) over \(N=dX^2-1\) be computed over
the tiny denominator \(C=1+3dt^2\)? Derive how it
identifies the factorization type of a depressed cubic
modulo a prime. Test the global product against the
local rule even on inert factors and repeated primes.
[Separate protocol](cubic_resolvent.md).

### Explicit sparse checks before running

For \(n=7,9,11,13\), \(k=1\bmod3\) through 64,
use all \(N+1\) free of proper powers and every pair
of common shifts \(0,j\) with coefficients \(-2\)
through 2, both positions occupied and positive
denominator. For radicands \(2,5,7,k+1\) compare
every literal solution to the folded linear constraints,
including nonunits. For \(n=67,127,521,4099\) plant
roots of \(2^a k\) by taking \(a=n\bmod3\), and
roots of literal cubes. Use a unit denominator and
a nonconstant common multiplier. Verify lifted
identities by independent Laurent reduction, including
the quotient correction. Count the exceptional
\(k+1\) via the exact cube-class condition. For the
depressed cubics verify the gap estimates for every
pair within the 21-tag construction and for \(1,2\).
Use the simple incidence bound without optimizing
the number of shifts.

## What a single orientation measures

Suppose \(N\) has only split prime divisors \(p_i\)
and is prime to 3. Choosing a primitive cube root at
each gives additive cubic labels \(v_i\in\mathbb F_3\)
on a unit. Changing those choices changes signs. The
global cubic Jacobi label is
\[
 J(v)=\sum_i w_i v_i,\quad w_i=\pm v_{p_i}(N)\bmod3 .
\]
The weight vector is nonzero because the TF28 candidates
cannot be cubes. On independent uniform units the vectors
are independent uniform by CRT. Every nonzero linear
functional therefore gives independent uniform scalar
labels, exactly the prime law. Every adaptively selected
monomial in the same independent bases has the label
of that same linear combination of the already sampled
scalars. Coupling the initial scalars and any external
coins couples entire decision trees, even when only
zero versus nonzero is observed.

Thus on these inputs a selector observing only this
transcript and retaining fraction \(r\) of primes
also retains fraction \(r\) of composites in expectation.
It has unit yield lift for an individual blind decision
at any positive recall. This statement grants a fixed
orientation, not its construction or the predicate
that one exists. It does not cover candidates with
inert factors, choosing bases using their numerical
values, unrestricted access to the modulus, or general
relationships across shared numerical draws. At a
nonzero global anchor, exactly one global label of
\(b,ab,a^2b\) is zero, regardless of compositeness.
The shortened constant-one control passes everything.

For \(t\) factors and \(s\) nonzero weights, the count
of label vectors with both a true local unit bit and
a nonzero global label is
\(2^{t-s+1}(2^s-(-1)^s)/3\) by the ternary filter.
Already for two factors half of the genuine local ones
are lost, and two thirds of the global ones are false.

**Nonunits.** On the oriented subset all primes are
\(1\bmod6\), exceed \(B=2^{28}\) and occur at only
one position each. There are at most
\(D=\lfloor S(n+28)/28\rfloor\) distinct primes for
\(S=7766338\). Sum their reciprocals by spacing
at least six, obtaining at most
\(1/B+\log(1+6D/B)/6\). In 21 uniform residue draws
per position, even complete rejection on a nonunit
can affect fewer than 51 positions in expectation.
A shared draw needs just the marginal CRT error added
to this union bound. Under the [short-bank GRH
hypothesis](cubic_short.md) a global character of
the full candidate also has the small bias proved
there. Each nonzero linear combination on up to
four distinct oriented positions has a nonprincipal
primitive character on the active factors, since their
conductors are coprime. Removing any inactive prime
divisors costs at most the previous missing-mass bound.
Total variation from independent scalar labels on
up to four positions is at most \(21\cdot10^{-13}\)
for the whole bank. A one-position decision differs
from its ideal prime counterpart by at most twice this
error when both laws are approximated.

**Two orientations.** If \(x,y\) solve \(Z^2+Z+1=0\)
modulo \(N\), the two roots at any prime above three
are distinct and lift uniquely. Either all local choices
agree, all are reversed yielding \(y=-1-x\), or
\(\gcd(x-y,N)\) is a proper factor. An oracle handing
out two inequivalent roots already supplies a factoring
method. On a prime cube the multiplicity alone kills
the oriented label for every unit.

### Exact finite checks

[Run the controls](cubic_orientation.py) with
\(\texttt{python3 -B cubic_orientation.py}\).
The 116 weight vectors and 544,500 complete label pairs
gave 4,572 local passes counted with the same weight
multiplicities, 363,000 global passes and 544,500
shortened constant-one passes. The literal constant
rule requiring exactly two ones passes zero. Among
866 prime residues the two bits agreed. Grouping the
6,927,962 prime-cube residues by reduction gave
4,570,264 local ones and zero global ones, with 39,190
literal lift checks. At distinct prime pairs in both
relative orientations, 22,334 arguments were nonunits.
The unit counts by (local, global) were (0,0) 72,784,
(1,0) 145,568, (0,1) 291,136 and (1,1) 145,568.
All 364 inequivalent root pairs factored their input.
The other 182 were conjugates.

## Fixed congruences and affine shifts

For distinct rational primes \(a_i\), the simultaneous
splitting field of \(Z^3-a_i\) over the rationals has
Galois group \(\mathbb F_3^r\rtimes\{\pm1\}\) with
inversion. Indeed the classes are independent over
\(\mathbb Q(\omega)\) by taking norms and valuations,
then Kummer theory gives the translations. Complex
conjugation inverts them. The commutator subgroup is
all translations, so the intersection with any
cyclotomic field containing \(\omega\) is exactly
\(\mathbb Q(\omega)\). In any compatible fixed reduced
rational progression at primes \(p=1\bmod3\), Chebotarev
in the compositum therefore gives uniform cubic labels
up to a simultaneous inversion. A zero vector has
frequency \(3^{-r}\), each nonzero orbit \(2\cdot3^{-r}\).
Any single cube bit has best constant accuracy \(2/3\)
within the progression in this limit.

This proof applies also to any independent rational
cube classes. It permits fixed \(n\) with an unbounded
multiplier in \(p=k2^n-1\), even after fixing any finite
compatible list of multiplier residues. It has no
error term for \(1\le k\le2^{28}\). On the small
progressions below 65,536, 20 of 24 cells modulo 840
contained all eight cube-bit signatures for 2, 5, 7.
For example 24,391 and 7,591 are both 31 modulo 840
and give respectively three cubes and three noncubes.

On each local factor \(k=2^{-n}\), so unit arguments
made of 2, \(k\) and rational cubes have all their
label vectors in a single line. Once a genuine anchor
is available every challenge from that span aligns.
At this exponent \(k+1=2^{-n}(1+2^n)\bmod N\),
and \(2^n=5\bmod9\) implies \(v_3(1+2^n)=1\).
Thus 2 and this rational constant are independent
cube classes in the fixed-\(n\) comparison. There
is no corresponding universal alignment identity.

For 21 simultaneous arguments \(k+u+i\), take
\(u=2400273622072029869196952661732368665\).
For the first 21 primes \(\ell_i>20\), the program
verifies that \(1+(u+i)2^n\) has valuation exactly
one at \(\ell_i\) and all other constants have
valuation zero there. To construct \(u\) impose
\(u=-2^{-n}-i\bmod\ell_i\). Adding a multiple of
the product of the primes gives at most one forbidden
multiplier modulo each \(\ell_i\) for avoiding squares.
The first CRT solution already worked. All bases
fit 121 bits at target. Independence holds jointly
with 2 in the same asymptotic sense.

## Sparse cube-root obstruction on the finite block

Write \(C=k2^n=N+1\), free of proper powers on
the ordinary population. Allow
\(A,B\) supported on at most \(t\) common shifts below
\(n\), with integer coefficients of magnitude at most
\(2^{128}\) and \(B\ne0\bmod N\). A congruence
\(A^3=dB^3\bmod N\) forces the rational cube class
of \(d\) into the span of \(C\) whenever
\[
 g=\operatorname{bitlength}\big(k(k+1)(1+d)t^3 2^{384}\big),
 \qquad t3^{t-1}(g-1)<n .
\]
Here \(d\) is positive. A unit denominator is unnecessary.

**Simultaneous lift.** The same argument applies to any
finite family of integer homogeneous cubic equations
on these shared shifts with pre-folding coefficient
mass at most \(M\) per equation. In that case use
\(g=\operatorname{bitlength}(k(k+1)M)\).
Factor out the minimum common shift and follow the
[square-root construction](pell_roots.md). Multiply
by \(k^2\), send each triple exponent \(e=qn+f\)
to \(k^{2-q}2^f\) with \(0\le f<n\), and subtract
\(\ell(k2^n-1)\) for the actual folded quotient.
The folded mass is at most \(k^2 M\), hence
\(|\ell|\le kM\) and mass below \(n\) is at most
\(k(k+1)M\). Each group between gaps of size at
least \(g\) cancels separately by divisibility.

Give shifts formal slopes \(b_i\), first slope zero,
and give \(n\) slope \(r\). Match slopes
\(b_i+b_j+b_l-qr\) within groups, including the
quotient slots with slopes zero and \(r\). Stack
the equations from all the cubics. Each row outside
the last column is a sum of three incidence rows,
using the first position to pad to degree three.
Every order-\(h\) minor there is at most \(3^h\)
by multilinearity. If the kernel forced \(r=0\),
a row basis has a nonsingular minor containing that
last column. The adjugate row selecting it applied
to the actual shifts gives \(n\le t3^{t-1}(g-1)\),
since consecutive residuals are at most \(g-1\).
Thus integral slopes with \(r>0\) exist.

At \(\beta=C^{-1/r}>0\), replacing each shift
\(2^{a_i}\) by \(2^{a_i}\beta^{b_i}\) undoes the
folding and kills the quotient correction. The
equations now hold exactly. The polynomial
\(Z^r-C\) is irreducible by taking norms of its
positive root \(\alpha\) and using coprime prime
valuations of \(C\). Hence \(\alpha\mapsto1\bmod N\)
on the Laurent ring is a well-defined specialization
and a nonzero denominator stays nonzero in the lift.

If \(d\) is a noncube then \(F=\mathbb Q(\sqrt[3]d)\)
lies in \(\mathbb Q(\alpha)\), and \(3\mid r\).
The absolute value of the relative norm of \(\alpha\)
to \(F\) is a real cube root of \(C\), since its
\(r\)-th power is \(C^{r/3}\). Writing it as
\(a+b\sqrt[3]d+c\sqrt[3]{d^2}\), its trace and the
trace of its square vanish. Hence \(a=0\) and
\(bc=0\), proving the class condition.

**Consequences.** The elementary bound suffices for
eight shifts simultaneously for every nontrivial
monomial with exponents 0, 1, 2 in 21 distinct primes
strictly between \(2^{28}\) and \(2^{192}\). A prime
with a nonzero exponent cannot divide \(C\).
For the actual individual probes of at most 576 bits
it covers ten shifts. These statements require the
bank primes to meet the indicated size and distinctness
conditions. At \(d=k+1\) it covers eleven shifts.
Among raw \(k=1\bmod3\), 521 have \(k+1\) with
cube odd part. If \(k+1\) itself is a noncube but
its class is in the span of \(C\), coprimality forces
\(k\) to be an odd cube, with \(k+1\) twice or four
times a cube. Checking bases through 646 leaves only
\(k=1\), outside the ordinary set. The 215 raw literal
cubes give the expected one-term root. Their labels
as prime candidates remain unknown unless already
sieved.

[Integer checks](cubic_sparse.py) with
\(\texttt{python3 -B cubic_sparse.py}\) covered 718,560
small trials, 205 literal congruences including 34
nonunit denominators, 144 positive lifts, 61 cases
forcing zero slope and 48 planted lifts. The three
target bounds on \(n\) were 148,943,448, 201,750,750
and 311,129,181 respectively, all below 332,192,807.
Independent review checked specialization and the
cube-class argument. The restriction concerns a route
to producing a root, not all possible decisions about
its existence. Apple M4 with Python 3.14.6, both
scripts totaled 0.63 CPU seconds, 0.67 summed wall
seconds and below 23 MiB peak RSS per process.
