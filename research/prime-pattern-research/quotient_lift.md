# Can fixed short arguments evade the quotient bound?

## Protocol · 2026-12-16

The [rational-branch calculation](signed_quotient.md)
allows recurrences whose constants were prepared for
the whole short bank. Check the complementary case
where a prover may know the full candidate and bank
but produces a sparse dyadic fraction. Use the same
TF28 population with \(C=N+1=k2^n\) free of proper
powers. Allow 128-bit signed coefficients and a
union of \(t\) shifts below \(n\) in the numerator
and denominator. Vary these freely by input.

* For \(a=2,\ldots,64\), test a single answer
  \(V^a=\sigma R^{1-b}\) with \(b=((N+1)/2)\bmod a\).
  Find the largest \(t\) certified by the folded
  [Pell lift](pell_roots.md) at every exponent.
  Prove or refute that a fresh argument prime
  \(2^{28}<R<2^{192}\) makes any such answer
  impossible except the constant \(b=1\) case.
  Seek a full classification even when the argument
  has prime factors in common with \(C\).
* Extend to simultaneous equations, allowing different
  folding quotients. Price a multiplicative verifier
  of arbitrary length in which all values use one
  shift set, with shared or separate denominators.
  Look for an obstruction that also works when the
  endpoint exponent is large. State which step
  needs joint support.
* For \(n=7,9,11\), \(1\le k\le31,\ k=1\bmod3\)
  with \(C\) free of proper powers, use scalar
  arguments 37, 41, 43 and 47, skipping nonunits.
  Test challenges 2 through 8. On literal successes
  put numerator digits at zero and \(\lfloor n/2\rfloor\)
  with denominator one. Test the immediate signs
  separately at \(b=1\). For every literal success
  also expand a binary verification circuit with
  all wires in those two positions. Compare one
  common denominator with different small scalings
  per wire. Check every substitution by reduction
  in the pure radical field, or certify the failure
  of the gap threshold if the slope is forced zero.
* Plant positive controls with \(n=1001a\),
  \(a=2,\ldots,8\), \(k=5\) for even \(n\) and
  7 for odd \(n\), \(R=k\). Use the rational shift
  \(V=2^{(b-1)n/a}\) and also multiply numerator
  and denominator by nine using shifts zero and
  three. Check that the lifted ratio really is a
  single monomial and specializes back. Add tests
  of the monomial criterion in small pure fields.
  Keep ranking holdouts and target-scale powers
  untouched. Any positive claim needs a speed and
  prime-yield calculation on the original supply.

## Simultaneous lift

Write \(C=N+1=k2^n\) and \(K=2^{28}\).
In every homogeneous equation of degree \(d\)
normalize the least shift to zero. For polynomial
coefficient mass \(M\) **after** expanding the
dyadic sums, fold every exponent \(\lambda n+f\)
to \(f\) with coefficient multiplier \(k^{d-1-\lambda}\).
This is multiplication by a unit modulo \(N\).
The folded sum is \(qN\), with
\(|q|\le k^{d-2}M\) for \(d\ge2\) since every
remaining power of two is at most \(2^{n-1}\).
Subtract \(qk2^n-q\). The coefficient mass below
\(n\) is at most \((K+1)K^{d-2}M\). Take its
upper bound's bit length \(G\), maximized over
the equations, padding degree-one equations
homogeneously if necessary.

Use one variable per shift except the anchor and
a final slope \(r\) for \(n\). Within each equation
link adjacent slots at distance below \(G\),
as in [the folded quadratic proof](pell_roots.md).
Each cluster sums to zero exactly. Keep the union
of all these constraints, including different
quotients for different equations. Ignoring the
last column, each row is a sum of at most \(d\)
incidence differences. By multilinearity and
total unimodularity, every order-\(j\) minor
on those columns is at most \(d^j\). If \(r\)
is forced to zero, an independent subsystem with
a nonsingular minor including the last column,
and its adjugate row isolating that column, give
\[
                    n\le t d^{t-1}(G-1).
\]
Indeed the true shifts have an error below \(G\)
in each constraint. This uses at most \(t\)
independent rows regardless of the number of
original equations.

When this inequality fails, set \(r=1\) and
solve on a nonsingular minor of the other columns,
setting free coordinates to zero. Cramer's rule
and clearing denominators give a simultaneous
integer solution with \(1\le r\le d^{t-1}\).
Put \(\alpha=C^{1/r}>0\). Replace \(2^{a_i}\)
by \(2^{a_i}\alpha^{-s_i}\) for the recovered
slopes \(s_i\). The cluster identities undo the
fold and the quotient correction at \(\alpha\),
so all original equations hold simultaneously.
The norm argument from the quadratic proof gives
degree \(r\) since \(C\) is free of proper powers.
The specialization \(\alpha\mapsto1\bmod N\)
is well-defined on \(\mathbb Z[\alpha,\alpha^{-1}]\).
A nonzero denominator modulo \(N\) therefore
remains nonzero upstairs.

For \(V^a=\sigma R^{1-b}\), take
\[
 M=(1+2^{192\max(1,a-2)})(t2^{128})^a.
\]
The independent agent calculations and [exact
integer bounds](quotient_lift.py) give the following
maximum sufficient common shift counts for the
indicated degrees.

| \(a\) | 2 | 3 | 4 | 5 | 6 | 8 | 16 | 32 | 64 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(t\) | 16 | 10 | 8 | 7 | 6 | 5 | 4 | 3 | 3 |

For 64 and three shifts the bound is 269,856,768,
below \(n=332,192,807\). Every exponent from
2 through 64 admits at least three shifts in this
exclusion. Throughout the table \(r<2^{28}\).
A prime \(R>2^{28}\) is unramified in this field
by the discriminant of \(X^r-C\). Taking a valuation
above \(R\) forces \(a\mid1-b\), hence \(b=1\).
This also works for several multiplicative equations
at once. For each independent fresh prime argument,
the valuation vector of the lifted witnesses solves
the corresponding integer column problem in
[the matrix test](signed_quotient.md), and the real
embedding solves the signs.

**Intermediate wires.** If all values, inputs
and outputs of a multiplicative verifier share
one denominator \(B\), a multiplication has form
\(A_i A_j=A_l B\). With separate denominators
it has form \(A_i A_j B_l=A_l B_i B_j\).
Clear division by exchanging roles and require
unit wires. Include the constant assignments
\(A_R=R B_R\), padded to a homogeneous equation.
The coefficient mass before expanding any wire
is at most \(1+2^{192}\). This gives **16 shifts
with a common denominator or 10 with separate
denominators, regardless of the length of the
verification circuit**. The shift union now covers
every wire. The endpoint result needs only a
sparse final fraction, with the smaller bounds
at higher \(a\).

## A classification including ramified inputs

The prime-researcher agent supplied a stronger
argument. Suppose \(x\ne0\) in
\(\mathbb Q(\alpha)\) with \(x^a\in\mathbb Q\).
Write \(x=\sum_{j=0}^{r-1}u_j\alpha^j\). The
\(r\) conjugates divided by \(x\) are \(a\)-th
roots of unity. Fourier inversion on the conjugates
puts each \(u_j\alpha^j/x\) in the cyclotomic
field of order \(\operatorname{lcm}(a,r)\).
Two nonzero coefficients put the real number
\(\alpha^{i-j}\) there. Every conjugate must
then be real, since conjugation commutes with
the Galois group of a cyclotomic field.
The embedding \(\alpha\mapsto\zeta_r\alpha\)
forces \(|i-j|=r/2\). Thus there are at most
two terms. Their conjugate magnitudes would be
proportional to \(|u_i+u_j\sqrt C|\) and
\(|u_i-u_j\sqrt C|\), unequal for two nonzero
rational coefficients. Thus \(x=u\alpha^j\).

Consequently any lifted quotient with rational
unit argument satisfies
\[
              \sigma R^{1-b}=u^a C^v,\qquad
              v=ja/r\in\mathbb Z .
\]
The integrality follows from the prime valuations
of \(C\) having gcd one. Conversely such a rational
identity specializes to the immediate answer \(u\)
modulo \(N\), since all primes dividing \(N\)
have valuation zero in \(u\). This converse gives
a modular solution, without promising a particular
sparse representation for \(u\). The same argument
applies in Smith coordinates to arbitrary systems
of monomial equations with rational unit constants.
The constrained transformed variables become
monomials and free variables can be set to one.
Remaining constant equalities must hold exactly.
Thus tying an argument to \(C\) can give a short
answer on composites as easily as on primes.

## Measurements

Run `/usr/bin/time -l nice -n 15 python3 -B quotient_lift.py`.
On the small controls the evaluator checked 3,570
equations. All 236 nontrivial literal successes
forced zero slope in each of the endpoint,
common-denominator and separate-denominator
representations. These checks deliberately used
small \(n\) outside the sufficient bound. Of the
44 literal powers at \(b=1\), five lifted in each
representation. All 114 direct sign answers lifted.
There were 378 failed literal powers and two
skipped nonunit input pairs. All 14 planted
answers lifted, with a nonconstant radical in 12.
Of 27,300 powers in fields with
\(\alpha^r=24,\ 1\le r\le5\), all 220 rational
outputs came from a single monomial.

Apple M4, Python 3.14.6, NumPy, 0.60 CPU seconds,
0.84 seconds wall, under 35 MiB peak RSS. The
checks test necessary representation conditions,
not a trained score. No new candidate evidence.
The direct TF28 projection remains 325,150 T4-years
through replay. Dense outputs and gates with
unrelated supports require a different test.
