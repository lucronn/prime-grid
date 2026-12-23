# Can a short fraction give the modular root?

## Protocol · 2026-12-16

The [Pell experiment](pell.md) shows that primitive
points correspond in pairs to square roots of two.
Generating a root could bypass enumeration of both
coordinates. For \(N=Hk-1,\ H=2^n\) a negative
Jacobi witness \(q\) also makes \(-q\) a square for
every prime input, since \(N=3\bmod4\). Try short
fractions for either case, permitting a different formula
on each input. Use the same TF27 supply and square
subset. Require a provable necessary condition and
measure the scope of any exceptions before estimating
value for the search.

* Test \(A^2-dB^2=0\bmod N\) for \(d=2\) and
  \(d=-q,\ 3\le q\le89\). Give both sums a union of
  17 arbitrary shifts below \(n\) with 128-bit integer
  coefficients. Require \(B\ne0\bmod N\) and \(Hk\)
  not a proper power. Test a lift by folding at exponent
  \(n\), keeping the integer quotient, then using a
  cluster identity at a **positive real** radical of
  \(Hk\). Check the height at both limiting constants.
  Investigate a generalization to higher-degree expressions
  using fewer independent shifts.
* Exhaustively test common supports \(\{0,j\}\),
  \(1\le j<n\), coefficients between −2 and 2 and
  radicands \(2,-3,-5,-7,-11\) for odd \(9\le n\le17\)
  and \(1\le k\le64\), excluding proper powers of \(Hk\).
  Both positions must occur. Fix the sign of the
  denominator by \(B>0\). Keep every nonzero denominator
  modulo \(N\), including nonunits. Compare raw modular
  arithmetic to exact folded and lifted identities.
  Record any successful roots that escape the height or
  rank hypotheses. Reject any violation with a positive
  slope. Include exact sparse examples for square
  multipliers \(1,9,25,49\), \(n=67,127,521,4099\),
  using the literal root, a common shift, and a common
  two-term multiplier. Check formal radical evaluation
  by direct reduction of Laurent monomials. No qualifying
  inputs are labeled by these tests.

### Added after the first small sweep

No negative radicand produced a root in the initial
bounded grid. To exercise that branch independently,
use every prime \(N\) in the same small pool with
\(d\in\{-3,-5,-7,-11\}\) a quadratic residue. Generate
both roots by modular powering, use denominator one, and
split each representative at bit \(\lfloor n/2\rfloor\).
Permit the resulting larger coefficients. Require a
forced-zero certificate in each case. Also check every
pair of exponents in the tested set of shifts in the
formal reduction of the constructed square cases.

## Result for the complete screened population

Use \(K=2^{27}\) for the multiplier limit and \(C=Hk\),
so \(N=C-1\). The 8,054,743 ordinary survivors all
have \(C\) free of proper powers and a negative Jacobi
witness \(q\le89\). Allow
\[
 A=\sum_i u_i2^{a_i},\qquad B=\sum_i v_i2^{a_i},
 \qquad |u_i|,|v_i|\le2^{128},\quad 0\le a_i<n
\]
with at most 17 shared positions. Assume \(B\ne0\bmod N\).
On this population the congruence \(A^2=dB^2\bmod N\)
has the following restrictions.

* For every negative \(d\) with \(|d|\le225\) there
  is **no such pair**. For a prime candidate the local
  witness satisfies \((-q/N)=1\), so a root exists in
  the field but this representation cannot give one.
* For \(d=2\), \(k=s^2\) is necessary and
  \(A=\pm s2^{(n+1)/2}B\bmod N\). Both signs work at
  every square multiplier, even on composites. The
  representation cannot distinguish different CRT
  sign choices at different prime factors.

### Folding and specialization

Factor out the least shared shift, which preserves the
congruence and nonzero denominator. In expanding
\(A^2-dB^2\), the coefficient mass is at most
\(M=(1+|d|)t^2 2^{256}\), where \(t\le17\).
Write each exponent \(a_i+a_j=\lambda n+f\) with
\(\lambda=0,1,\ 0\le f<n\). Multiplying by \(k\) and
using \(k2^n=1\bmod N\), replace \(2^{a_i+a_j}\)
by \(k^{1-\lambda}2^f\). Let the resulting sum be
\(\ell N\). Since its magnitude is at most \(kHM/2\),
\(|\ell|\le M\).

Subtract \(\ell k2^n-\ell\) to obtain exact equality
to zero. The coefficient mass in slots strictly below
\(n\) is at most \((k+1)M\). This is the only part that
can lie below a gap. For \(|d|\le225\) this bound is
strictly below \(2^{299}\). Use the [cluster argument](pell.md)
with formal slopes \(b_i+b_j-\lambda r\) at the folded
slots and \(0,r\) at exponents \(0,n\) of the quotient
correction. After fixing the first slope to zero, there
are at most \(t\) unknowns. The cofactors that select
\(r\) delete its column, so every relevant minor still
has the incidence bound even when an entry in the
deleted column has magnitude two. A forced zero would give
\[
 n\le17\cdot2^{16}\cdot298=332005376<332192807 .
\]
For \(|d|=226\) this estimate becomes 333,119,488 and
no longer proves the claim. For \(|d|=89\) it needs
only 330,891,264.

Take a solution with integer \(r>0\). Multiplying each
slot by \(Z\) raised to its formal slope gives an identity
because each cluster sums to zero separately. At the
positive real number \(\beta=C^{-1/r}\), the quotient
correction vanishes and
\[
 k^{1-\lambda}2^f\beta^{-\lambda r}=k2^{a_i+a_j}.
\]
With \(A(Z)=\sum u_i2^{a_i}Z^{b_i}\), and similarly
for the denominator, this gives
\(A(\beta)^2=dB(\beta)^2\).

For \(\alpha=\beta^{-1}\), the field norm of
\(\alpha^r=C\) shows \(r\mid [\mathbb Q(\alpha):\mathbb Q]\).
Indeed take valuations and use that the exponents of
the primes in \(C\) have gcd one. Thus the degree is
exactly \(r\), and \(\alpha\mapsto1\bmod N\) is a ring
map on \(\mathbb Z[\alpha,\alpha^{-1}]\) since its
defining polynomial is \(X^r-C\). In particular
\(B(\beta)\ne0\). Negative \(d\) is impossible over
the reals.

For \(d=2\), the field contains \(F=\mathbb Q(\sqrt2)\),
so \(r\) is even. The norm of \(\alpha\) down to \(F\)
has \(r\)-th power \(C^{r/2}\), hence its square is \(C\)
because the field is real. A rational square in this
extension is a square or twice a square over the rationals,
by expanding \((a+b\sqrt2)^2\). Since \(C\) is not a
proper power, \(C=2u^2,\ u=s2^{(n-1)/2}\) with \(k=s^2\).
Then \(u A(\beta)=\pm\alpha^{r/2}B(\beta)\). Specialize
and use \(2u^2=1\bmod N\) to obtain the two stated
residues even when \(B\) is a nonunit.

### Higher degrees in a few shifts

Let both expressions be integer polynomials of total
degree at most \(D\) in \(j\) variables \(2^{a_i}\),
each with sum of absolute coefficients at most \(2^{128}\).
The shifts run independently below \(n\). Use the
constant slot for padding. The product terms wrap at
most \(2D-1\) times. Multiply by \(k^{2D-1}\) before
folding. The low coefficient mass for \(|d|\le89\)
is bounded by
\[
 (K+1)K^{2D-2}\cdot90\cdot 2^{256}.
\]
Each constraint outside the last column is now a sum
of \(2D\) incidence rows. With \(g\) the bit length of
that mass bound, the same proof works for
\((j+1)(2D)^j(g-1)<n\).
For degrees \(1,2,4,8,16,64,1237\) this covers respectively
16, 8, 5, 4, 3, 2 and 1 independent shifts. Degree 1,238
on one shift exceeds the displayed estimate. The direct
17-position result allows larger total coefficient mass
because the common minimum shift is factored out.

## Checks, limits and cost

Run [python3 -B pell_roots.py](pell_roots.py).
Of 4,518,925 small comparisons, 36 congruences held,
all with radicand two. Eighteen had nonunit denominators.
All 36 forced zero slope outside the sufficient height
bound. All 48 deliberately constructed square controls
lifted and gave the required signs, including the pure
power \(k=1\) controls outside the ordinary population.
The 184 additional negative-radicand roots forced zero,
with 50, 34, 48 and 52 for the four radicands. Direct
Laurent reduction verified every positive lift. An
independent mathematical review checked the correction,
specialization and sign classification and sharpened the
height bound using only coefficients below \(n\).

Apple M4 with Python 3.14.6 used 1.28 s wall, 0.97 CPU
and 22,937,600 bytes peak RSS in the final run. The
initial grid used 0.96 CPU seconds. The sparse formulas
give no selection benefit for the local witnesses and
recover only the 1,282 ordinary square multipliers for
two. Their modeled discovery probability at the pooled
rate is 0.01856%. This is a restriction on representation,
with no lower bound on a general root algorithm. No
GPU runs or change to proof and replay costs.
