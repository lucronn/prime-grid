# Mutual rounding and a primitive arc at one generalized Fermat input

## Protocol before checks · December 21, 2026

The [interior line](gfn_circle_line.md#one-circle-and-the-class-of-filters)
allows large errors in the radius. A two-square evaluator could round
each coordinate from the other and discard every pair away from the
target circle before using any periodic tables. Test whether even the
remaining points require long explicit tables. Use the same shift-four
inputs and fix one input at a time. Require primitive pairs, even first
coordinate, odd second coordinate, the whole odd 44-bit wheel and at
least half of the trailing zero bits of X in the squared residual.
Treat all prefilters as free. Allow the tables to use the residual
after exact division by this wheel and this power of two.

* On an arc strictly inside the circle, predict radial error below
  \(2^{-57048197}\), both coordinates the nearest integers from the
  other, and a sequence of at least \(2^{17599220}\) indices before
  primitive filtering. Seek explicit total period above
  \(2^{2599000}\) for exact pointwise selection over any field, or
  above \(2^{640000}\) for real or complex weights with at most
  one half total absolute leakage. Reject on any failed physical
  inequality or invalid primitive deletion. Check the scope against
  signed cancellation, a stricter valuation test and finer annuli.
* Test \(X=B^{16}\) at even B from 10 through 50, with W equal
  to 1, 3 or 15, taking every multiple of the step in the final
  1/64 of the parameter interval. Verify the norm, nearest-integer
  inequalities, congruences and gcd by integers. Require at least one
  deletion and a false nearest-integer assertion farther down the
  arc. Check circle parity by literal enumeration for even B from
  98 through 160 at fourth power after the same 32 screen as the
  [unweighted count](gfn_all_positions.md#one-unweighted-coefficient).
  Compare the parity with independent trial primality and record
  actual position counts.
* Check the recurrence with forbidden classes in characteristics
  two, three, five and seven, including coincidences with forbidden
  primes. For a signed test use periods (4,6), (3,5,8), (6,10,15)
  and (4,9,12) with forbidden moduli (3,5), (5,7) and (3,5,7).
  Check exact conditional reconstructions on all allowed classes
  of each complete period and compare interval sums to the
  inclusion-exclusion bound. Test that cancellation really can
  leave a correct scalar with substantial absolute error. All
  small controls are arithmetic checks, with no inference of
  predictive enrichment or performance at full size.

## Stronger signed test before running the controls

The prime-researcher reviewing the interval argument suggested
decomposing the combined sequence into orthogonal periodic
components on the allowed residue classes. Try odd Bonferroni
truncation at 127 on the squared norm. Require a strengthened bound
above \(2^{8798000}\) for the absolute error criterion. Verify
orthogonality and the truncated mean against explicit complete CRT
periods in the same controls, using orders one and three where
available. Keep the conditional reconstruction as a separate
cross-check. A direct full inclusion-exclusion bound is sufficient
for the original threshold.

## A single bit and many false points

On any of the [3,271,642 survivors](gfn_progression_holdout.md#holdout-results)
put \(X=(16D)^{2^{22}}=Y^2,\ N=X^2+1\).
The [two-square formula](gfn_circle_line.md#one-circle-and-the-class-of-filters)
gives exactly \(2^{\omega(N)-1}\) primitive positive solutions
of \(a^2+b^2=N\) with a even and b odd. Interchanging coordinates
pairs the two possible parities. Since
[proper powers are excluded](gfn_third_prefix.md#exact-criterion),
the parity of this count is the prime indicator. The endpoint
\((X,1)\) contributes one, so the interior parity alone is the
composite indicator. This is one way to replace the random modulus
of the [ordinary count](gfn_all_positions.md#one-random-64-bit-prime)
if primitive solutions can be counted cheaply.

Use \(d=\nu_2(Y)\le20971520\),
\(T=Y^{1/3}=X^{1/6}\), \(H=2^{26000000}\), and W equal to the
odd [44-bit wheel](gfn_all_positions.md#finite-rank-in-odd-characteristic).
With \(c=\lceil(d-2)/4\rceil,\ L=W2^c,\ t=Lj\), use every integer
j in \(T-H\le Lj<T\). Since \(\log_2L<8400779\), their count
satisfies \(n\ge2^{17599221}\). As \(X\ge 2^{166096403}\),
we have \(H<T/64\). Set
\[
 a=X-2t^2,\qquad b=2Yt-1,\qquad
 z=a^2+b^2-N=4t(t^3-Y).
\]
Then \(1<b<a<X\), the first coordinate even and the second odd.
The polynomial \(z/(2^dW)\) in j has integer coefficients since
\(4c+2\ge d\). The odd-wheel congruences and the specified dyadic
precision thus hold for the entire arc.

The residual is strictly negative and
\[
 |z|=4t(T-t)(T^2+Tt+t^2)<12YH.
\]
This is less than b since \(t>63T/64\). In particular both
radicands \(N-a^2,N-b^2\) lie between the square of the other
coordinate and the square of that coordinate plus one half,
where the half is added **before** squaring. Rounding either
square root gives its partner. The radius error is
\[
 0<\sqrt N-\sqrt{a^2+b^2}<12H/Y<2^{-57048197}.
\]
These pairs are distinct. All are false solutions even with
this geometric information supplied for free.

### Which indices are primitive

Since \(2Xa=2X^2-(b+1)^2\) and \(\gcd(2X,b)=1\),
\(\gcd(a,b)=\gcd(2X^2-1,b)\). For each prime \(p\mid 2X^2-1\)
with \(p\nmid L\) forbid just \(j=r_p=(2YL)^{-1}\bmod p\).
All forbidden residues are nonzero. Write r for the number of
these primes and \(P=\prod_p(1-1/p)\) for the allowed density.
Their product is below \(2^{333192840}\). The elementary
\(s!>(s/e)^s\) at \(s=15000000\) gives \(r<s\), so
\(P\ge1/(r+1)>2^{-24}\) and \(\sum_p 1/p\le\log(r+1)<17\).

A sharper count from the independent review uses \(2X^2=1\bmod p\).
Each p is \(1\) or \(-1\bmod8\) by the supplement to quadratic
reciprocity, and exceeds 5,000 by W. Sieve just the 14 odd primes
through 47 from those two classes. Inclusion-exclusion gives at
most \(\rho u+32768\) such integers through u, with
\(\rho=\frac14\prod_{3\le p\le47}(1-1/p)<1/14\) over primes.
The prime in position \(i+32768\) therefore exceeds \(14i\).
At \(s=12840000\), \(14^s s!>(56s/11)^s>2^{333200000}\),
verified by taking the 10,000th root of the last comparison.
Hence \(r<12872768\). These bounds need no list of the primes
at the physical input.

## Exact isolation on the arc

Let F be a sum of residue tables on \(z/(2^d W)\) with periods
\(m_i\), total \(S=\sum_i m_i\) and \(F(0)=1\). Composed with
the arc, write the sequence as \(f(j)\). Each component is
periodic in j with period dividing its own \(m_i\). In particular
\(f(0)=1\), using the formal point \((X,-1)\). The proof also
covers tables of any joint integer polynomial residues in j
with that normalization. The endpoint need not be queried by
the algorithm.

Over an algebraic closure of the coefficient field, multiply
f by one factor \(1-\zeta_p^{j-r_p}\) per forbidden prime, where
\(\zeta_p\) has order p. If p equals the characteristic, replace
its factor by \(j-r_p\). The product at j zero is nonzero.
Expanding all the ordinary factors gives at most \(2^r\) twists
in characteristic zero and at most \(2^{r-1}\) when one factor
uses the exceptional rule. If E shifts j by one, a periodic
component twisted by \(\alpha^j\) is annihilated by
\(E^{m_i}-\alpha^{m_i}\). With the extra linear factor, squaring
that operator suffices. The product of the annihilators has
degree at most \(2^r S\) with nonzero constant coefficient.
This estimate also holds in positive characteristic with no
exceptional factor.

Exact selection on primitive pairs makes the product vanish
throughout the n consecutive indices, since the multiplier
removes every nonprimitive index. A run as long as the degree
would force zero in both directions, contradicting the value
at zero. Thus
\[
                    S>2^{4726453}.
\]
For a polynomial in j of degree \(b_i\) on each residue of
period \(m_i\), use \(S=\sum_i m_i(b_i+1)\) in this exact
bound by taking the corresponding powers of the annihilators.

## Signed absolute error

The independent prime-researcher suggested an orthogonal
decomposition to avoid paying for all subsets of the forbidden
primes. Work in the complete period given by the lcm of all
periods and all forbidden primes, conditioned on j allowed.
Let \(P_i\) average a function given its residue modulo \(m_i\).
These conditional projections commute. Indeed the CRT coordinates
remain independent across primes, and for each prime the residue
partitions at different powers are nested. Thus
\[
 f=\sum_i f_i,\quad f_i=P_i\prod_{k<i}(I-P_k)f,\quad
 D=\mathbb E_{\rm allowed}|f|^2=\sum_i\|f_i\|_2^2 .
\]
The remainder is zero since each original component is fixed
by its own projection. The new components are pairwise orthogonal
by the presence of \(P_k\) and \(I-P_k\) in opposite terms.

On the \(e_i\le m_i\) allowed classes of period \(m_i\), each
class has probability \(1/e_i\). Extend \(f_i\) by zero on
the other classes. Writing \(M=\max_{\rm allowed}|f(j)|\ge1\),
Cauchy–Schwarz gives
\[
 M^2\le S D,\qquad
 \sum_{i,a\bmod m_i}|f_i(a)|\le\sum_i e_i\|f_i\|_2\le S\sqrt D .
\]
Use odd Bonferroni truncation through degree 127 for the
allowed indicator, multiplied by \(|\sum_i f_i|^2\).
Pointwise this is a lower bound on the allowed energy, even
where the zero extensions do not agree with f.

For each subset J of forbidden conditions, a cross term
\(f_i\overline{f_k}\), \(i\ne k\), averages to zero in the
complete unconditioned period with those conditions imposed.
If J contains a prime dividing \(m_i m_k\), one component is
zero there. All other conditions are independent of the pair,
whose unconditioned mean is its allowed inner product times the
allowed density for primes dividing \(m_i m_k\). This vanishes.
Each diagonal contributes its squared norm times the density
for primes dividing \(m_i\), times the truncated product for
all remaining primes. The first omitted Bonferroni term costs
at most \(17^{128}/128!<2^{-192}\) in that product. Hence the
full-period mean of the lower bound is at least
\((P-2^{-192})D\).

For each J and pair of component residues the interval count
differs from n times its full-period density by at most one,
by CRT. The sum of the resulting absolute errors is at most
\(K S^2D\), with \(K=\sum_{k=0}^{127}\binom{15000000}{k}
<2^{2319}\). Dividing the energy lower bound by M gives
\[
 \sum_{\rm arc,\ allowed}|f(j)|
 \ \ge\ \frac M S\left(n(P-2^{-192})-KS^2\right)
\]
when the bracket is positive. For \(S\le2^{8798438}\) the
first term in the bracket exceeds \(2^{17599196}\), and
the second is below \(2^{17599195}\). Therefore even half
a unit of total absolute leakage requires
**\(S>2^{8798438}\)**. Nonnegative real tables with a correct
rounded scalar satisfy the same obstruction if every actual
solution contributes one.

### Interpretation and checks

For a randomized pointwise unbiased rule with all individual
periods at most U, combine the expected tables at each period
first. The resulting sum has total period at most \(U(U+1)/2\)
and zero leakage if the expected selector is exact pointwise.
Even this permits no \(U\le2^{4399219}\). Randomness that is
only required to recover one scalar is a different problem.
The bounds measure explicit periods. A large modulus may have
a succinct rule, and evaluating a scalar may exploit signed
or finite-field cancellation over the entire domain. For
example, weights \(1,7,-7\) give the right total for one
genuine and two false points despite leakage 14.

This arc uses only d of the \(4d\) trailing zero bits of
\(X^2\). Stricter congruences can eliminate arc points.
The [other line](gfn_circle_line.md#a-line-of-admitted-offsets-at-one-target)
allows all those bits and a valuation comparison before
rounding. The two conclusions apply to their own domains.
Neither proves a bound with all the prefilters imposed jointly.

The [checker](gfn_circle_arc.py) found 808 scaled arc pairs,
including 21 nonprimitive ones. All passed mutual rounding
and all failed the full dyadic filter. The distant controls
failed rounding on all 21 bases. Direct primitive parity
matched trial primality for 25 screened inputs, including
seven primes, at 218,194 even coordinates. No imprimitive
solution appeared in this small label panel. The independent
geometry check used \(Y=(100000+u)2^d\) at odd u from 1 to
99, \(d=4,7,10\), W equal to 1, 3 or 5 and \(15T/16\le Lj<T\).
All 1,150 points passed, including 50 gcd deletions.

The finite-field row span tests used 144 intervals and four
characteristics. On 3,328 allowed CRT classes both successive
projections and inversion of the conditional means over all
divisors reconstructed the sequence. All 160 cross sums on
the individual forbidden-pattern cells vanished. Independent
checks at periods 3, 4, 6, 5, 10, 12, 15, 20 and 30 with
residue one forbidden at 3, 5, 7, 11 and 13 found zero in
all 1,152 cross sums for the sum of tables
\(((j\bmod m+3)^3+2m)\bmod11-5\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_circle_arc.py
~~~

Initially the factorial-only bound gave exponent 2,599,221.
Adding the odd-prime congruence check gave 4,726,453. Both
runs together took .27 M4 CPU / .29 wall seconds, peak
18,317,312 bytes. Independent checks used .09 CPU / .10 wall
seconds, peak 17,104,896 bytes. No accelerator use, new
target labels, measured enrichment or campaign saving.
The [annual price](gfn_tag_prefix.md#annual-charges) still
requires a single-index evaluator including preprocessing.
