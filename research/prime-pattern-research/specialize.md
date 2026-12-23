# Can a fixed dictionary produce a signed certificate?

## Protocol · 2026-12-16

For \(D=2^m,\ m=166096404,\ N=1+Dk\), predeclare at
most \(2^{4096}\) primitive pairwise coprime nonconstant
integer polynomials of degree at most 32. Allow as many
nonzero integer constants. Bound coefficient and constant
magnitudes by \(2^{2^{1024}}\). Try proving that outside
a fraction below \(2^{-1000}\) of odd \(m\)-bit inputs
every polynomial value has a prime divisor private to it
against this entire library. Use a common prime threshold
\(2^{16384}\), a product of pairwise resultants, local
interpolation for high prime powers and a Rankin bound
for smooth polynomial values. Include the neighborhoods
of real or complex roots.

Apply the result to signed certificates assembled from
rational functions of \(k\), including arbitrary products
of unit splits as in [the Euclidean study](splits.md).
Compare signs at \(k\) and at \(-1/D\). Require the
formal specialization to respect every comparison,
including choices after observing the candidate. Estimate
how many operations or possible words this allows.
Identify exactly where specializations that vanish or
have poles and nonunit endpoints affect the argument.

Test the local interpolation statement for all primitive
polynomials modulo \(p\) of degrees 1 through 4 with
integer coefficients in \([-2,2]\) and positive leading
coefficient, at \(p=2,3,5\) and \(j=1,2,3\). Compare
the root classes from direct testing on \(0\le k<p^4\)
with the degree bound. Include deliberately singular
examples attaining it. On all odd upper-half multipliers
for \(s=5,6,7,9,10\), use the fixed factors
\(X,X+1,X-1,X^2+1,X^2+X+1\), constants 2 and 3.
Compare private-prime detection by factorization and
by repeated gcd stripping. For the linear factors
\(2^s X+1-A\) of the split experiment remove contents,
group proportional factors, and check directly that
every successful fixed-library sign witness has an
exception to the proposed private-prime criterion.
These are tests of identities, with no extrapolation
of the measured small exception rates.

The fixed split census returned no certificates. To make
the sign check nonvacuous, take every known positive proof
translation at \(s=5,6,7\), with both allowed totals. Use
the *actual* first endpoints at that input as constants
in an affine split library. The valuation solver must
recover a certificate, and some sign-changing irreducible
factor must lack a private prime. For an independent
negative check on the whole fixed census, solve the dual
linear system over the dyadic ring and require an explicit
obstructing character for each failed selection.

## A simultaneous prime divisor bound

Use the following two parameter sets. Write \(2^u\)
for the maximum number of polynomials and separately of
nonzero constants. Let \(H=2^v\) bound their coefficient
or constant log heights, \(t\) the degree bound, \(b\)
the trial threshold in bits. The inputs are the full
odd \(m\)-bit multiplier population. These thresholds
are used for counting and cost no trial division.

| \(u\) | \(v\) | \(t\) | \(b\) | Raw fraction of exceptions below |
| ---: | ---: | ---: | ---: | ---: |
| 4096 | 1024 | 32 | 16,384 | \(2^{-7151}\) |
| 256 | 256 | 1024 | 2,048 | \(2^{-1253}\) |

Except on that fraction, simultaneously every \(f_i(k)\)
is nonzero and has a prime divisor \(q_i>2^b\) that
divides no other polynomial value or constant. For the
proof fix one polynomial \(f\) of degree \(a\le t\).

**Shared primes.** If a prime divides \(f(k)\) and another
polynomial value, it divides the nonzero resultant. By
the Sylvester determinant expansion, every resultant has
log size at most \(2t(H+\lceil\log_2(2t+1)\rceil)\).
The product of all resultants involving \(f\) and all
nonzero constants has at most \(2^w\) distinct prime
divisors, with \(w=5127,524\) in the two cases. At
each such \(q>2^b\), primitivity gives at most \(t\)
root classes. Even for \(q>D\) the probability is at
most \(t(1/q+4/D)\le5t/2^b\). Including all polynomials
costs at most \(5t\,2^{u+w-b}\).

**Near roots.** Except when \(k\) is within \(2^{m-b}\)
of some complex root of \(f\),
\(\lvert f(k)\rvert\ge2^{a(m-b)}\) by the leading
coefficient bound from below. The exception over all
polynomials costs at most \(12t\,2^{u-b}\) by counting
odd positions in each real projection.

**High prime powers.** For any prime \(p\) and \(j\ge1\)
the inputs satisfying
\[
 v_p(f(k))>a(j-1)
\]
lie in at most \(a\) classes modulo \(p^j\). Otherwise
choose \(a+1\) actual solutions in different classes.
In the Lagrange interpolation formula each denominator
has valuation at most \(a(j-1)\). Consequently every
coefficient is divisible by \(p\), a contradiction.
This includes singular roots and primes dividing the
leading coefficient.

**Smooth values.** Suppose \(f(k)\) has no prime factor
above \(2^b\) outside the root neighborhoods. Set
\[
 R=\prod_{p\mid f(k)}p^{\lceil v_p(f(k))/a\rceil}
 \ge |f(k)|^{1/a}\ge2^{m-b}.
\]
Multiply prime factors greedily to get a divisor \(Q\)
of \(R\) between \(2^{m-2b}\) and \(2^{m-b}\). For
each exact power \(p^j\parallel Q\) the preceding
interpolation bound applies. By CRT at most
\(t^{\omega(Q)}\) residue classes suffice. Each class has
probability at most \(2/Q+4/D\le3/Q\), including even
\(Q\).

Put \(\alpha=1-2/b,\ \beta=1+1/b\). Rankin's inequality
and the union bound over all polynomials give
\[
 3\cdot 2^{u-2(m-2b)/b}
 \prod_{p\le 2^b}\left(1+\frac{t}{p^\alpha-1}\right)
 \le 3\cdot 2^{u-2(m-2b)/b}(1+b)^{9t}.
\]
Indeed \((p^\beta-1)/(p^\alpha-1)\le9\), since
\(p^{3/b}\le8\) and \(p^\alpha\ge8\) at \(p\ge11\).
For smaller primes use \(p^{3/b}\le2,\ p^\alpha>3/2\).
The product is at most \(\zeta(\beta)^{9t}\) by the
binomial theorem, and the integral bound gives
\(\zeta(\beta)\le1+b\). Adding the three risks gives
the table. The [integer checks](specialize.py) round
the base-two logs upward throughout.

## The real sign obstruction

Put \(x_0=-1/D\). Consider a fixed library of rational
functions in \(X\) factored into the primitive factors
above and the listed constants. Products and quotients
are permitted, with arbitrary integral exponents. Factor
over the rationals first so that distinct primitive
polynomials are coprime, grouping associates. Require the
functions being used to be defined, finite and nonzero
at \(k\) and \(x_0\), and units modulo \(N\) at \(k\).
Use their actual signs at \(k\) to normalize to positive
rationals in [the signed criterion](relations.md).

Suppose each successful signed comparison used in a
certificate holds with the same sign at \(x_0\). If an
integer combination gives the negative sign and a prime
valuation vector divisible by \(d=2^{m-1}\), the product
at \(k\) is a positive rational \(d\)-th power. At a
private prime of any factor \(f\), its valuation equals
the net exponent of \(f\) times \(v_q(f(k))\). The latter
is positive and at most
\[
 \log_2|f(k)|\le H+tm+\log_2(t+1)<2^{1025}<d .
\]
The net exponent must therefore be even. All nonconstant
factors have even net exponents, so the sign at \(x_0\)
is the same as at \(k\), contradicting the negative sign.
Only factors changing sign between the two points need
private primes for this proof.

**Additive splits.** If \(F(X)=A(X)/(w(1+DX)-A(X))\)
and \(A(x_0)\ne0\) is finite, then \(F(x_0)=-1\).
Every positive unit split congruent to \(-1\) thus
satisfies the premise. This handles **arbitrary combinations,
coefficients and adaptive selections** of such splits
with factorizations in the library. A fixed dictionary
of shifts \(A=2^j,\ j<2m\), the short endpoints and
either allowed total fit. Remove coefficient contents
before counting the linear factors. At \(2^{40}\) uniform
starts of 150 million raw positions the chance of any
exception for the first library is below \(2^{-7083}\).
The bound concerns fixed formulas. Templates chosen to
encode a previously computed witness can fall outside it.

### Comparisons beyond splits

For the first parameter set take at most \(2^{4096}\)
predeclared input labels with a rational constant from
the library and total absolute multiplicity at most
\(2^{1024}\) in each factored expression. For a primitive
factor \(f\), clearing \(D^{\deg f}\) at \(x_0\) gives
an integer of log size below \(2^{1025}\). A whole
specialization has log height below \(2^{2050}\).

In the plus interval any signed primality certificate
already forces \(N\) prime. Count exceptional prime inputs
by the prime divisors of fixed nonzero integers. First
exclude divisors of the constants and nonzero cleared
factor specializations. On every other prime input,
\(k=x_0\bmod N\), and every nonzero factor specialization
is a unit modulo \(N\). An irreducible with zero
specialization is \(DX+1\) up to sign. After cancellation
a label retaining it has valuation at \(N\) different
from zero, disqualifying it as a unit.

Every signed comparison of at most 40,000 input labels
and inverses now holds at \(x_0\) if it holds modulo
\(N\), outside an additional raw fraction below
\(2^{-2000000}\). There are at most
\(2^{4098\cdot40000+16}\) comparison words. A nonzero
cleared difference has log size at most \(2^{2067}\).
Multiply these bounds, count divisors by log size and
divide by \(D/4\). This bound has room for the preceding
constant and factor exceptions. Word selection may use
the full input and earlier outcomes. There is no limit
on how many of the successful rows are combined.

The same argument permits an auxiliary arithmetic circuit
of at most 39,000 binary additions, subtractions, products
or quotients **per comparison** with at most three output
terms. Take the ancestor graph of the terms. With \(g\)
gates it uses at most \(g+3\) input leaves, by counting
edges and components. Label these leaves, list the gates
in topological order and encode two pointers and signed
operation per gate. Fewer than
\(2^{4100(g+3)+40g+100}\) choices suffice at the cap,
including outputs and smaller sizes. Every defined
modular division has a defined rational counterpart by
induction at a clean prime. Height grows by at most
the sum of the two heights plus one per gate, so including
the output comparison the log size is below
\(2^{2050+g+10}\). The prime exception fraction is below
\(2^{-4000000}\).

For this circuit extension the non-dictionary values in
the final signed combination must cancel or have net
exponents divisible by \(d\). Their actual prime vectors
then contribute zero modulo \(d\), and their specialized
signs contribute \(+1\). Require all terms used as
multiplicative labels to be units. An arbitrary positive
integer lift of a residue can itself contain the hidden
power relation, so uncontrolled lifts need a separate
argument.

**Composite inputs for short words.** In fact all signed
comparisons of up to 32 input labels specialize correctly
on composites too, outside a raw fraction below
\(2^{-1070}\). Collect the prime divisors of all nonzero
cleared differences, constants and factor specializations.
There are fewer than \(2^{133300}\). For \(Y=2^{140000}\)
the chance any such prime above \(Y\) divides \(N\) is
below \(5\cdot2^{133300}/Y\). If \(N\) has any larger
prime divisor outside this set, reduction at that one
prime proves the specialization, including the pole
argument. Otherwise \(N\) must be \(Y\)-smooth outside
the exceptional event. Greedily choose an odd divisor
in \((D/Y,D]\). For \(b'=140000\) the probability is
at most
\[
 5\cdot 2^{-(m-b')/b'}(1+b')^6<2^{-1073}.
\]
This uses the same Rankin proof with
\(\alpha=1-1/b'\), \(\beta=1+1/b'\) and only odd primes.
Here \(p^{2/b'}\le4,\ p^\alpha>5/2\) make the ratio
at most six. This argument needs just one clean divisor,
independent of the private-prime estimate.

## Checks

Run [python3 -B specialize.py](specialize.py) and
[python3 -B split_check.py](split_check.py). Of 13,680
local class bounds, 265 attained the degree. Twelve
deliberate singular clusters, products of
\(X-i p^{j-1}\) for \(0\le i<a\le p\), also attained
the bound. Factoring and repeated gcd stripping agreed
on all 2,200 values of the five test polynomials and
4,565 affine split factors. The private counts were
2,151 and 4,365. Every one of 14 positive controls
assembled from complete proof transcripts lacked a
private prime at some sign change. The separate dual
certificate checked all 311 negative selections.
Independent reviews checked interpolation, the simultaneous
estimates, signs and the specialization budgets. These
small controls give no estimate of the frequency of
exceptional target inputs.
