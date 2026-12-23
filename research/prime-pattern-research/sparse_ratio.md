# Ratios of shifted sums in a Proth proof

## Protocol · 2026-12-16

Use [the same common powers](shared.md) on the 53,352,670 inputs
surviving trial division through 97. The [two-shift result](shifts.md)
leaves open sparse fractions and wider sums. Test a representation of
each \(x_t=5^{2^t}\bmod N\) by \(P/Q\), using at most **five terms in
total** across the two sums. Each term is \(a2^e,\ 0<|a|<2^{64}\),
\(0\le e<m\). Require every nonempty denominator subsum to be a
unit. A nonunit gives a gcd to examine. Permit changes in every
coefficient, shift and number of terms at every step and on each input.

Predict at most 98 consecutive covered states. More specifically,
try to exclude 50 covered states spaced two squarings apart.
Use \(P^4 Q'-Q^4 P'\), cluster nearby exponents, then test whether
its exponent equations determine the relative shifts inside both
sums. A free direction would give a Laurent polynomial identity.
Check compatibility of two successive fourth powers and the
height of the resulting lift. Reject the obstruction upon any
counterexample satisfying the hypotheses. A successful representation
alone gives no discovery discount without its construction cost.

* Evaluate all analytic thresholds by integer arithmetic. Also
  test smaller term budgets with different checkpoint spacings and
  find where the same inequalities stop working. Charge the literal
  coefficient writes separately from the full-test scenario.
* At \(m=4100,16388,332192804\), use \(j=0,1\),
  \(R=2^{-m/4}\bmod N,\ R^4=-k\). Start with
  \(2^e(1\pm R)\) and their reciprocals for
  \(e=0,1,\lfloor m/8\rfloor+1,m/4-1\).
  Form both fourth powers in the quartic ring, tracking all
  exceptional subsum gcds and coefficients outside the budget.
  Check each eligible equation and its rational positions, including
  the compatibility of the two jumps. On the two small exponents use
  direct modular powers and gcds as a second calculation. At target
  size use only short coefficients, shifts and norms.
* For a rank-deficient control insert the common factor
  \(1+2^{\lfloor m/7\rfloor}\) on both sides of \(5/1\), with
  next fraction \(625/1\). Test the expected free direction.
  Use arithmetic modulo 10007 as an independent rank check and
  request a second mathematical review. The examples test the
  identities, independently of a prime label or trained score.
  Keep \(n=45\) and the degree-eight confirmation data reserved.

### Refinements before the controls

The first proof used an unnecessarily large bound on the conjugates.
Reusing the position error in the height estimate suggests excluding
97 consecutive states. For compatibility, group the two appearances
of each output vertex in a fundamental cycle. Both multiply powers
of the same input sum. Test the resulting smaller error allowance,
including when only one input sum has multiple terms. Use this to
resolve whether the literal write bound exceeds a year at three
total terms with arbitrary lengths. Report the original prediction
as well.

Before running the quartic controls, a simplification removes the
subsum restriction. Any split into at least two matching weight
groups has a group of just two terms when the total is at most five.
Reduce the ratio of their integer coefficients before specialization.
Test the cancellation argument on a composite with an invertible
denominator but only nonunit individual terms.

### Perturbation after the first controls

All 192 initial jumps had exactly positioned quartic powers.
Repeat them after moving each eligible shift down by up to 23
bits, compensating with its coefficient. Predict the same rational
positions and compatibility even though the measured exponents
now have small residuals. Check the full denominator separately
from nonunit proper subsums. A failure of a complete denominator
invalidates that fraction.

## Result

The five-term prediction holds with the stronger limit of **96**
consecutive states. In fact a chain of 49 covered states at spacing
two is impossible. Only the **complete** denominator must be a unit.
The four smaller-width and spacing calculations appear below. This
argument applies to every candidate, including composites. It uses
the fact that the common chain has a nontrivial cubic symbol.

Write \(C=-k2^m,\ L=-C,\ N=1-C\). Then \(C=1\bmod N\).
The [multiplier bounds](shifts.md) give \(k<2^{66}\) and
\(v_3(k)\) odd and at most 37. Direct integer checks give
\(\gcd(m,v_3(k))=1\) for every such valuation. Consequently
\(\beta^d=C\) defines a field \(K_d\) of degree \(d\) for **every**
positive \(d\). Indeed the norm of \(\beta\) to the rationals,
raised to \(d\), equals \(C^{[K_d:\mathbb Q]}\). Taking valuations
at 2 and 3 forces \(d\) to divide the degree. Thus
\(\beta\mapsto1\) defines a specialization of
\(\mathbb Z[1/(2k),\beta]\) into \(\mathbb Z/N\mathbb Z\).
Fractions with invertible denominator in the image can also be
specialized. This is the [radical lift used for reverse powers](<../experiments/short-transform-332268407/race/common-power/folded-lucas/lifts.md>)
with the degree verified for this population.

## From modular equalities to position equations

Let \(T=2,\ldots,5\) be the term limit, \(B\) the coefficient bit
limit, \(g\) the number of squarings in one jump and \(D=2^g\ge T-1\).
On each covered state choose a representation with the fewest
terms under these restrictions and invertible complete denominator.
Use that same representation at both incident jumps. In particular
no nonempty subsum on either side vanishes modulo \(N\), since
otherwise it could be deleted. Both complete sums are units.

For successive fractions \(P/Q,P'/Q'\) expand
\[
 P^D Q'-Q^D P'=0\bmod N.
\]
Keep the individual multinomial terms, including coincidences.
The number of terms is at most
\(J=2(T-1)\binom{T-2+D}{T-2}\).
For \(b=\lceil\log_2(T-1)\rceil\), use
\[
 G=(D+1)(B+66+b)+1 .
\]
When \(JG<m\), some gap around the exponent circle modulo \(m\)
exceeds \(G\). Rotate to start immediately after a largest gap
by subtracting its endpoint \(s_0\in[0,m)\). For each raw exponent
\(E_i\) write \(E_i-s_0=m n_i+f_i,\ 0\le f_i<m\).
Here \(-1\le n_i\le D\). Multiply by \(k^D\) and use
\(2^m=-1/k\bmod N\). The new coefficients have absolute sum below
\(2^G\), since the original sum was below
\(2^{1+(D+1)(B+b)}\), and clearing costs at most \(k^{D+1}\).
All \(f_i\le m-G\). Hence the new sum is zero as an integer.
At each subsequent gap of at least \(G\) the lower part is
divisible by the starting power of the upper part, yet smaller
in magnitude. Each resulting cluster sums to zero separately.

Introduce a rational position variable for each shifted term in
the four sums. For an expanded monomial \(i\) let \(w_i\) count
how often it uses each variable. For each neighboring pair within
a cluster impose
\[
 (w_i-w_j)\cdot z=n_i-n_j.
\]
The actual vector of exponents satisfies these equations with
right sides multiplied by \(m\) and errors of magnitude below \(G\).
Anchor the first terms of \(P,Q,Q'\) at zero. If their original
exponents are \(a,b_0,c\), subtract these values in their respective
sums and subtract \(D(a-b_0)+c\) in \(P'\). This subtracts
\(Da+c\) from every expanded exponent, leaving all differences intact.

Set \(r=T-2,\ s=T-1,\ n=r+s\). There are at most \(r\) remaining
input and \(s\) remaining output coordinates. Every row restricted
to input positions is a sum of \(D\) differences of coordinate
vectors, with deleted columns allowed. The output restriction
is a single such difference. Minors of a matrix of coordinate
differences are \(0,\pm1\) by the incidence matrix property
(expand columns with at most one entry, or use row sums).
Multilinearity and expansion by the input columns therefore bound
all minors by
\[
 M_0=\binom{n}{r}D^r.
\]
For smaller minors use the same bound by monotonicity in each
column count. If the equations are inconsistent, a minimally
dependent set of at most \(n+1\) rows gives an integral relation
on the left, with weights bounded by \(M_0\) from the minors.
On the right it gives a nonzero integer. Multiplying by \(m\)
contradicts the error bound if \((n+1)M_0G<m\).

## Why the positions are unique

Take a rational solution with denominator \(d\), and an integral
homogeneous direction \(u\) obtained by clearing denominators.
In all four sums replace each term by
\[
 a_i2^{e_i}\beta^{-d z_i} X^{u_i},\qquad \beta^d=C .
\]
This gives Laurent polynomials over \(K_d\). Within each cluster
the exponent of \(X\) and \(n_i-w_i\cdot z\) are constant.
Factoring out those common factors recovers exactly the canceled
integer cluster, up to a common nonzero scalar. Thus as functions
of \(X\),
\[
 (\widetilde P/\widetilde Q)^D=\widetilde P'/\widetilde Q'.
\]
No coefficient indexed by an occupied weight can vanish. Its
specialization would be a nonempty zero subsum modulo \(N\).

A nonzero Laurent polynomial with \(j\) terms cannot have a
nonzero root of multiplicity \(j\) in characteristic zero. Apply
\((X\,d/dX)^i\) for \(0\le i<j\) and use the Vandermonde matrix
of distinct exponents. Any finite nonzero zero or pole of the
input ratio would force multiplicity at least \(D\) in one output
polynomial, which has at most \(T-1\le D\) terms. Thus the input
ratio is a monomial times a constant, as is the output ratio.

For either fraction the numerator and denominator weight groups
now match after a translation. If at least two groups occur, at
most five total terms ensure that some group consists of a single
term on each side. Its ratio gives the constant at \(X=1\).
Reduce the two integer coefficients to coprime \(a'/b'\) **in
the field** before specializing the cross-product. In the first
fraction this gives
\[
 b'2^f P=a'2^e Q\bmod N .
\]
Any prime dividing \(b'\) and \(N\) would divide \(a'\), since
\(Q\) is a unit. This gives a shorter valid two-term representation
with the original shifts and no larger coefficients, a contradiction.
The same proof works on the output. This step handles nonunit
proper subsums.

Each side has only one weight. The three anchors fix three of
them to zero, and the power identity then fixes the fourth. Thus
no nonzero homogeneous direction exists. The positions are unique,
and their least common denominator \(d\) divides the determinant
of any nonsingular square subsystem. In particular \(d\le M_0\).

## Compatibility along a path

For any two terms within one side, the difference between their
actual exponent difference and \(m\) times their position
difference has magnitude below \(E/d\), where
\[
 E=n\binom{n-1}{r}D^r G.
\]
Re-anchor the side at one of the two terms before applying
Cramer's rule, so a single coordinate suffices. For output terms
the cofactor deletes an output column. Deleting an input column
instead gives the smaller bound \(\binom{n-1}{r-1}D^{r-1}\)
when an input coordinate exists. There are at most \(n\) errors
to sum. The determinant in the denominator is at least the **local**
least common denominator. The same reasoning bounds each anchored
coordinate against the translated exponent, including the relative
output offset.

Now use the internal output differences as the next input positions,
anchoring the two sums separately. In the next system the output
columns are the incidence matrix of a graph on all its output
terms with one anchor omitted. The graph is connected by full rank.
Assign positions along a spanning tree. It suffices to check each
remaining edge around its fundamental cycle, including loops and
parallel edges. Such a cycle has at most \(s+1\) vertices.

Sum the actual exponent equations around the cycle. Output
coordinates cancel. At each vertex both incident monomials use
the same output term, so both use degree \(D\) in the **same**
input sum. Their position errors after multiplying by the preceding
local \(d\) differ by at most \(DE\), by the internal diameter bound.
A monomial input side contributes zero. Use \(c_0=0,s,s+1\)
respectively for \(T=2,3,\ge4\). In the three-term case at least
one input side is a monomial, and the opposite output side has
at most \(s\) terms. The discrepancy after multiplying by \(d\)
is a multiple of \(m\) with magnitude below
\[
 (s+1)M_0 G+c_0 D E .
\]
If this is less than \(m\), every cycle closes. The tree uses
only integer differences and positions with denominator dividing
the preceding \(d\). By uniqueness the new denominator divides
the preceding one. These arguments allow varying jump lengths
by using the largest \(D\) in the bounds and \(D\ge T-1\) on
each jump.

For \(T=5,\ B=64,\ D=4\) the values are \(M_0=2240,\ G=661\),
\(E=5922560\). The cycle bound is 125,854,400, below
\(m=332192804\). The term-count and consistency inequalities
also hold. The original ungrouped cycle estimate was 244,305,600.

## An invariant with growing height

Use the **first** denominator \(d\) as the common field degree.
Normalize both sides of each state by subtracting their own first
positions. With these internal positions take the ratio of the
lifted sums at \(X=1\), denoted by \(A_i\). It specializes to
the actual residue. The lost output offset is a power of \(\beta\),
so \(A_{i+1}=A_i^D\beta^{b_i}\) for an integer \(b_i\).
With \(\nu_i=v_2(\operatorname{Norm}_{K_d/\mathbb Q} A_i)\), put
\[
 \Gamma_i=A_i^{dm} C^{-\nu_i}.
\]
Since the absolute norm of \(\beta\) is \(L\),
\(\nu_{i+1}=D\nu_i+mb_i\). Thus \(\Gamma_{i+1}=\Gamma_i^D\).

If \(\Gamma_i\) is a root of unity, taking norms and valuations
at 3 gives \(m\mid\nu_i\) by coprimality. Then
\(A_i/\beta^{\nu_i/m}\) is a root of unity. Every such root in
\(K_d\) belongs to \(\mathbb Q(\sqrt{-3})\).
Indeed write the root and its inverse as
\(\sum_{j<d}a_j\beta^j,\sum_{j<d}b_j\beta^j\) over the rationals.
At each embedding \(\beta\mapsto\beta\zeta_d^\ell\) the inverse
is the complex conjugate. Comparing Fourier coefficients gives
\(b_{d-j}=a_j L^{2j/d}/C\) for \(0<j<d\). Rationality and the
two coprime valuations require \(d\mid 2j\) whenever \(a_j\ne0\).
Only the constant and possibly \(\beta^{d/2}=\pm u2^{m/2}\sqrt{-3}\)
remain. The six Eisenstein units specialize to the same set in
either orientation. This contradicts the [nontrivial cubic
symbol of every common state](shared.md).

Use absolute logarithmic height in bits. The previous estimates
give \(|z_i|<2\) for internal positions. Clearing both sums with
\(C^2\) gives algebraic integers with all conjugates smaller than
\(2^H\), where
\[
 H=3m+E+4\cdot66+B+b.
\]
Indeed \(e_i-m z_i\) differs from the anchor exponent by less
than \(E\). The projective height of the pair bounds \(h(A_i)<H\)
and the two integral norms have binary logs below \(dH\). Thus
\(|\nu_i|<dH\) and \(h(\Gamma_i)<d(2m+66)H\).

For completeness use \(p=10007>4M_0\), verified prime, in all
reported cases. A nontorsion nonzero algebraic number \(\alpha\)
of degree \(a\le d\) has
\[
 h(\alpha)>\frac{1}{2d(p+1)}.
\]
For nonintegral \(\alpha\) its primitive polynomial has leading
coefficient of magnitude at least two, which suffices. For integral
\(\alpha\), its conjugates and their \(p\)-th powers are \(2a\)
distinct numbers. A conjugate equal to any such power would force
height zero, hence torsion. For distinctness within the powers,
the relative norm of \(\alpha\) down to \(\mathbb Q(\alpha^p)\)
raised to \(p\) is \((\alpha^p)^e\) with \(e\le a<p\).
Bézout makes \(\alpha^p\) a \(p\)-th power already in that field.
A nontrivial \(p\)-th root of unity in \(\mathbb Q(\alpha)\)
would require degree at least \(p-1\). Thus \(\alpha\) belongs
to the smaller field and both fields coincide.

The Vandermonde product on these \(2a\) numbers has absolute
value at least \(p^a\). Both individual discriminants are nonzero
integers, and the cross-resultant is divisible by \(p^a\) since
the two monic polynomials agree modulo \(p\) by Frobenius.
Hadamard bounds it above by
\((2a)^a M(\alpha)^{(2a-1)(p+1)}\) with
\(\log_2 M(\alpha)=a h(\alpha)\). This proves the lower bound.

Across a span of \(W\) squarings the height grows by \(2^W\).
Consequently every such path satisfies
\[
 2^W<2M_0^2(p+1)(2m+66)H.
\]
For five 64-bit terms the right side is below \(2^{96}\).
The original \(5m+4\cdot66+B+b\) height estimate gave \(2^{98}\).
The strengthened estimate excludes 49 states spaced by two, so
every 97 consecutive states include an uncovered state.

## Numerical bounds and controls

The third column is the first total span excluded for covered
checkpoints with any sequence of gaps in the second column.
The last three columns use the **smallest** gap in each row and
the largest \(B\) certified by the same inequalities. Count one
coefficient of at least \(B+1\) bits per mandatory larger state,
with one write per state and candidate. Use each residue class
of times modulo the chosen gap separately.

| Total terms | Gaps at 64 bits | Excluded span | Larger B | Large states per full path at least | Unshared T4-years over 18,865,889 trials, rounded down |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 1–20 | 74 | 55,365,400 | 4,429,237 | 57.26650 |
| 3 | 1–5 | 87 | 1,677,674 | 4,152,410 | 1.62682 |
| 4 | 2–3 | 93 | 7,917 | 7,221,582 | 0.01335 |
| 5 | 2 | 96 | 280 | 6,779,444 | 0.00044 |

Run [python3 -B sparse_ratio.py](sparse_ratio.py) and
[python3 -B ratio_check.py](ratio_check.py). The 192 original
links and 192 perturbed links gave 4,938 distinct-within-link
equations and 192 compatible joins. Every position matched the
quartic prediction. Both rank procedures found the six deliberately
redundant fractions deficient by one. The 256 direct small power
checks passed. All 144 complete quartic sums were units. Of 1,584
subsum checks, 96 gave a nonunit, always the factor 7 at \(j=1\).
This is already in the sieve through 97. Direct gcds agreed on
the 1,056 smaller checks. The symbolic gcd uses the norm of
\(a+bR+cR^2+dR^3\), computed by multiplying first at \(R,-R\)
and then at the two roots of \(Y^2=-k\). Every common divisor
divides this norm, so reduction modulo the gcd of the norm and
\(N\) recovers the exact answer without constructing the target.

At \(N=110593=49\cdot2257\), the denominator \(49+2257\cdot2^3\)
is invertible while both terms are nonunits. Multiplying by 5
in the numerator gives a fraction reduced by the singleton
argument. Independent review verified the position, cancellation,
height and cycle proofs, including the three-term charge.
Apple M4, Python 3.14.6, 0.34 s elapsed, 0.31 s CPU combined
and under 17.4 MiB peak RSS.

The literal bounds assume the [same 320 GB/s write model](shifts.md)
with free arithmetic and complete separate paths. They rule out an
affordable T4-year for two or three literal terms under this model.
They leave room for extra terms, larger checkpoint gaps, shared or
fused computation, and early composite detection. The artificial
quartic links test representation identities. They produce no new
survivor rejections, fitted ranking or measured end-to-end gain.
The [full screening, test and replay scenario](shared.md) still
requires about 1,348,634 T4-years before overhead.
