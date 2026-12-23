# Fitting long residues to the observed short bank

## Protocol · 2026-12-16

The [fresh bit-block test](quotient_rank.md)
leaves open preprocessing chosen after seeing the
actual arguments. Try building a common vector
\(z\bmod N\) of \(d\) arbitrary long residues and
returning each scalar as
\((A_i\cdot z)/(B_i\cdot z)\). Allow **all** entries
of \(A_i,B_i\) to be chosen after seeing the bank
and candidate, of integer magnitude at most \(2^H\).
Do not require \(N\) prime. Test 32 distinct
192-bit rational prime arguments for signed squares,
13 distinct split prime ideals for sixth-power
traces, and the mixed scalar quotient menu through
64. Require all fresh prime norms larger than
\(2^{28}\), with no repeated rational norms,
and unit denominators. Use \(H=128\) first,
then vary the height. For a prime bank charge
the probability of exceptions or redraw them.

* Seek an exact upper bound on outputs per
  dimension using the minimal row determinant.
  Try lifting that determinant by a product over
  all complex roots. Check integrality with the
  proper leading coefficients, private valuations
  at the rational argument primes, poles of
  traces and possible cancellation under
  reduction to composite rings. Use a small
  conjugate bound before converting to TF28.
  Compare ratios, ordinary linear combinations
  and polynomial evaluation at the known arguments.
* On the original seeded ideal bank, verify all
  size and fresh-prime assumptions for the finite
  controls. For small conductors and dimensions
  one to three, compute exact integral products
  by two methods, including cases with nonmonic
  equations. Check divisibility by a known small
  prime or composite at fitted positive examples.
  Include a failure using a repeated norm or a
  nonunit denominator. Test a determinant
  specialization where a chosen nonzero coordinate
  minor is a nonunit.
* Quantify the smallest long-vector dimension left
  possible by these bounds. A new representation
  is useful only if it materially reduces the
  cost of producing a correct answer, including
  fitting on composites, proof and replay. Preserve
  the earlier control pool and all held-out sets.
  Run no target-size products or powers.

### Checks fixed before measurement

For the 21 ideal norms from the original seeded
sampler, check pairwise coprimality, size, coprimality
to \(6\) and every pivot, and a non-sixth-power
witness. Check \(\gcd(\ell_i,x_i y_i)=1\) after
all 37 adjustments. This weaker condition should
suffice for the rank theorem even without proving
primality of the sampled norms. Keep the uncertainty
of the short-prime distribution separate.

For dimensions 1, 2, 3 take the row forms of the
affine example in [the bit test](quotient_rank.md)
in dimension three, the forms \((1,0),(0,1)\)
repeated in dimension two, and \(1,1\) in dimension
one. Use conductors 7, 13, 19, and, separately,
nonmonic scalar equations of degrees 2, 3 and 4.
Compute a determinant norm by iterated polynomial
products and by a multiplication matrix or modular
CRT. Plant a simultaneous solution by choosing the
linear forms at a small modulus where the equations
split. Allow the chosen column minor to share a
factor with that modulus. Check the actual
nonvanishing hypothesis before interpreting any
zero resultant.

## A rank bound after observing every input

Consider a successful representation on at least
\(d\) outputs. Restrict to \(d\) of them. Use the
[minimal-subset argument](quotient_rank.md) over
the rationals, finding \(s\le d\) rows whose paired
span has dimension \(s\). Pick an independent
transversal and \(s\) coordinate columns on which
its determinant is nonzero. Thus the polynomial
\[
              \Delta(U)=\det(A_i-U_iB_i)
\]
on these columns is nonzero and multilinear.
This choice uses integer forms and makes no
assumption on the minor modulo \(N\).

At the proposed values \(U_i\), append one of the
\(B_i\)'s as a final row and the full column \(z\)
of evaluations as the final column. This augmented
determinant vanishes identically over the integers
by the rational span bound. Expanding at the modular
solution gives \(\Delta(U)(B_i\cdot z)=0\bmod N\),
since all other entries of the final column vanish.
A unit denominator forces \(\Delta(U)=0\bmod N\).
This step is valid on composites even if the chosen
coordinate minor is a zero divisor.

Let \(F_i\in\mathbb Z[X]\) be the checked polynomial
on row \(i\), of degree \(a_i\) and leading
coefficient \(m_i\). Put \(D=\prod a_i\).
Form the **integer**
\[
 Z=\left(\prod_i m_i^{D/a_i}\right)
       \prod_{F_i(u_i)=0\ \forall i}\Delta(u_1,\ldots,u_s),
\]
where the second product runs over tuples of
complex roots. This is an iterated univariate
resultant. Eliminate each variable with the degree
bound equal to the product of previously eliminated
degrees, padding a degree drop by leading zeros.
The Sylvester determinant gives an integer polynomial
in the remaining variables and belongs to the ideal
of the two eliminated polynomials. At a modular
solution each elimination therefore still gives
zero, so \(N\mid Z\). Bounding the size of \(Z\)
requires no large resultant at target scale.

### Ensuring the integer is nonzero

For a scalar row the equation is
\(V_i^{a_i}=\sigma_i\ell_i^{1-b_i}\), with
\(0<|1-b_i|<a_i\). At a fresh prime \(\ell_i\)
any root has fractional valuation
\((1-b_i)/a_i\). The other fields are unramified
there since their radicands are units and the
degrees are below \(\ell_i\). Therefore this root
cannot belong to the field generated by all the
others. Write any nonzero multilinear polynomial
as \(H_0+u_i H_1\) and induct on the variables.
Every nonzero coefficient polynomial stays nonzero
and the fractional valuation excludes cancellation.

For a [torus trace](signed_root.md), use
\[
 F_i(U)=m_i(U^3-3U)^2-c_i,\qquad
 c_i=x_i^2\ \text{or}\ 3y_i^2 ,
\]
with \(m_i=\ell_i\) or \(\ell_i\) times a pivot
norm at most 163. Each complex root is
\(W+W^{-1}\) where \(W^6=\sigma D_i/\bar D_i\)
and \(D_i\) is the adjusted Eisenstein integer.
Indeed that expression gives all six traces, with
multiplicity. Their absolute values are at most two.
At the private prime \(\ell_i\), \(c_i\) is a unit,
so the valuation of the trace is \(-1/6\).
For any other row, adjoining the Eisenstein field
and its sixth root is unramified here by the
unit binomial discriminant. This avoids a possible
index divisor of the trace polynomial itself.

For a finite bank of integers with no primality
certificate the same argument works if each norm
is coprime to the others, six, every pivot and
its adjusted \(x_i y_i\), and is not a sixth power.
At some prime of this norm the trace has valuation
\(-v_p(m_i)/6\) outside the integers. The
[bank check](bank_rank.py) verified these weaker
sufficient facts for all 21 sampled norms and 777
adjustments, including a modular non-sixth-power
witness for each norm. Thus this rank check is
deterministic for the stored sampling algorithm
and seed. The prime-distribution assumption used
in pricing the bank is separate.

### Height estimate and consequences

Use Hadamard, then the geometric mean bounded by
the quadratic mean separately in each row. A
uniform root of the trace polynomial has mean zero
and second moment two by the leading coefficients.
Consequently, for entries bounded by \(2^H\),
\[
 \log_2|Z|\le 6^s s\left(
 H+\tfrac12\log_2(3s)+\tfrac16\log_2(163\cdot2^{192})
 \right).
\]
For scalar degree \(a\), each root has the same
absolute value and their mean is zero. Accounting
for the leading coefficient when \(b\ge2\) bounds
the expression by
\[
 a^s s\left(H+\tfrac12\log_2(2s)+
                  192\max(1,a-2)/a\right).
\]
For mixed degrees up to 64 take the worst of
each factor separately, attained at 64.
The bounds increase with \(s\). Whenever the
corresponding expression at \(d\) is below \(n-1\),
the nonzero integer is smaller than \(N\). This
contradicts the forced divisibility.

**At \(H=128\)** a single common vector supporting
a full 32-answer signed-square bank therefore
needs at least **17 long coordinates**. A full
13-answer trace bank needs at least **eight**.
The seven-coordinate trace exclusion holds even
at \(H=134\), where the rational log bound gives
331,989,699 bits as a strict upper bound. For
scalar degrees \(2,3,4,5,6,8,16,32,64\), the
largest dimensions excluded by the displayed
calculation at \(H=128\) are respectively
\(16,10,8,7,6,5,4,3,3\). In particular every
informative choice in the mixed menu excludes
three common coordinates for three answers.

A polynomial of degree \(j\) in a known short
argument has a representation with \(j+2\) long
coordinates, including the constant denominator,
and row height \(192j\). A fitted rational function
uses \(2(j+1)\) coordinates. Thus for the signed
squares even an arbitrarily fitted polynomial
through degree 11 or ratio through degree six
cannot handle an entire bank. For torus traces
as functions of the input norm the corresponding
degrees are four and two. Apply these statements
only where the bank has at least as many outputs
as the stated dimension.

For 32 independent weighted rational primes the
chance of a repeat is at most
\(\binom{32}2\,13400/2^{192}\), and the chance
of an input at or below \(2^{28}\) is at most
\(32\cdot2^{28}\,13400/2^{192}\). For split
ideal norms use the smaller factor 1340 and 13
draws by [the split mass calculation](cubic_moment.md).
Even the two rational bounds together are below
\(2^{-144}\). Charge those exceptional cases
or redraw. The theoretical argument requires
distinct **rational norms**. Opposite orientations
alone do not give independent private primes.

## Exact small checks

Run `/usr/bin/time -l nice -n 15 python3 -B bank_rank.py`.
The first calculation uses interpolation at consecutive
integers and Sylvester matrices. The second uses
a tensor product of scaled companion matrices and
the homogeneous norm of the first linear form.
It removes the exact scaling factor, checking the
division. The two calculations agreed in dimensions
one through three for reciprocal equations
\(7V^2=1,13V^3=1,19V^4=1\) with norm lengths
3, 8 and 105 bits, and for the three trace
polynomials with lengths 5, 45 and 797 bits.
The repeated trace polynomial at dimension two
gave zero as expected.

A search through 257 did not yield the needed
pair of completely split primes. Extending the
auxiliary cutoff to 10,000 gave 277 and 709.
Their product 196,393 admitted the three planted
values 156300, 150415 and 180163. All planted
products were nonzero multiples of that composite,
including a two-column projection with a minor
divisible by 277. Dropping the unit guard at
55 allows \(U=26,\ 31U^2=1\) and
\(11(1-U)=0\), while the resultant is only 30.

Apple M4, Python 3.14.6 and NumPy. The final run
used 0.38 CPU seconds, 0.42 wall and under 36 MiB
peak RSS. The first auxiliary search used another
0.23 CPU seconds. The agent independently derived
the valuation and height estimates. A lower bound
on simultaneous representations does not force a
particular running time. Sequential answers can
reuse storage, and the work on a true prime can
be much higher than the average work on
composites. No gain is assigned to the projected
325,150 T4-year median.
