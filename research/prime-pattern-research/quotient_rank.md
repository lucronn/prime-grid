# Direct bit access and arbitrary block tables

## Protocol · 2026-12-16

The [matrix argument](signed_quotient.md) treats
fresh inputs as field elements. An algorithm using
the bits of a challenge can expose many more than
395 input bits cheaply. Test a different restriction
which permits completely arbitrary functions on two
disjoint blocks. At a fixed target prime choose
\(R=x_i+y\), with distinct row offsets and column
values. For every branch allow
\[
                 V=\frac{A_i\cdot z_y}{B_i\cdot z_y}
\]
where each row has its own coefficient pair and
the column vector has dimension \(d\). Every value
may be precomputed with knowledge of the prime.
The output is credited only on nonzero denominators.
Allow arbitrary input-dependent branch choices.

* Try to bound common successful columns for any
  \(d\) distinct rows by a nonzero determinant
  polynomial in the shifted radicals. Handle rank
  degeneracies and any root choices. Test the signed
  relation \(V^a=\pm R^c,\ 0<|c|<a\) and the
  [sixth-power torus](signed_root.md) with any sign,
  pivot choice and either the scalar Cayley witness
  or its trace. Check where two rows lack independent
  roots. Convert column counts to actual success
  probabilities on a prime and for a shorter word.
* At \(p=127\) use the two square-root signs,
  dimensions one through three, every column in the
  field and row offsets \(0,\ldots,d-1\). Construct
  the product over all signed roots independently
  in the quadratic extension and recover its degree
  by finite differences. Include a collapsed span,
  repeated row coefficients, nonzero determinants
  involving different numbers of radicals and a
  fully generic example. Exhaust the two-row
  selection argument on all pairs of nonzero linear
  forms in dimension two over the field of three
  elements. Check a deliberate repeated-offset
  failure. On the torus use the first prime seven
  modulo 24 above 46,656 and three offsets 0,1,2.
  Enumerate all trace values by the forward map
  and test the necessary determinant on every
  column. Use row pairs \((i^2,1,0),(i,0,1)\).
* Quantify how much dependence on bits is covered
  by the rank calculation at \(n=332192807\).
  Include a ratio of two affine functions of all
  bits, higher multilinear degrees and arbitrary
  column bases up to a million coordinates.
  Separately test a short monomial answer on
  192-bit prime arguments by multiplying distinct
  short samples. Charge coefficient branching and
  preparation. These are representation controls.
  Run no new ranking experiment or target powers.

## A determinant that every common column must satisfy

Take a prime \(p\), with \(p>2a\) throughout, and
work over \(\overline{\mathbb F}_p(T)\). Exchange
the two forms if necessary so \(0<c<a\). Pick
any \(d\) distinct rows. A zero numerator or
denominator row precludes a shared success on units.
Otherwise choose an inclusion-minimal nonempty
subset \(I\) such that
\[
     s=|I|\ \ge\ \dim\operatorname{span}\{A_i,B_i:i\in I\}.
\]
Such a set exists by the dimension restriction.
Equality holds by deleting any one row and using
minimality. Choose coordinates on that span.
There is a nonzero multilinear polynomial
\[
                 H(\lambda)=\det(A_i-\lambda_i B_i)_{i\in I}.
\]
Indeed one can choose an independent representative
from each pair. The criterion is that every subfamily
span at least its own cardinality. To see sufficiency
induct on the number of pairs. If a proper nonempty
subfamily has equality, choose its representatives
first and quotient by their span. Otherwise choose
any nonzero representative and quotient by it.
All remaining rank inequalities persist. The chosen
minor is the coefficient of its own monomial in
\(H\). At a common successful column the functional
given by \(z_y\) on this span is nonzero since it
does not annihilate the denominators. It annihilates
all \(A_i-\lambda_i B_i\), so \(H=0\).

### Signed roots

Write \(e=a/\gcd(a,c)>1\) and \(f=c/\gcd(a,c)\).
Put \(u_i^e=T+x_i\). The \(u_i\) give independent
radical extensions of degree \(e\). For example,
at \(T=-x_i\), every other radicand is a unit
and splits in the local power series field over
the algebraic closure, while this one is Eisenstein.
Every choice of signed answer has
\(\lambda_i=\rho_i u_i^f,\ \rho_i^{2a}=1\).
The multilinear monomials remain independent
over the rational function field, since their
exponents are zero or \(f\) modulo \(e\).
Thus \(H\) is nonzero at **each** such choice.

Multiply over the \((2a)^s\) root choices. The
product is invariant under every conjugation
and integral over the polynomial ring, hence a
nonzero polynomial in \(T\). Its pole order at
infinity is at most \(2c\deg(H)(2a)^{s-1}\).
Every successful column is a zero. A sufficient
uniform cap is therefore
\[
                      B_d=d(2a)^d .
\]
A fixed choice of sign at each row throughout
the columns replaces \(2a\) branches by \(a\).
No independence of the solver's root choices
is needed. The selected subset matters when the
coefficient rows have dependencies.

### The torus and its scalar trace

Write \(s_0^2=-3\bmod p\) and
\(Z_i=(1+s_0(T+x_i))/(1-s_0(T+x_i))\).
With the [fixed pivot](signed_root.md) \(g\),
every legitimate answer satisfies
\(W_i^6=\sigma_i g^{j_i}Z_i\). In split
coordinates the Cayley witness maps to \(W_i\)
by a Möbius transform, preserving the dimension
of the two forms. For the trace use
\(\lambda_i=W_i+W_i^{-1}\).

For distinct row offsets in \([0,2^r)\) with
\(3\cdot2^{2r}+4<p\), the zeros and poles of
these functions are all distinct. An overlap
would require \(3(x_i-x_j)^2+4=0\bmod p\).
One can also allow a proper subset of arbitrary
distinct offsets in the prime field. The oriented
edges from each zero to its pole are a subset
of a single translation cycle of length \(p\).
A proper subset is a forest, so peeling leaves
gives independent classes modulo sixth powers.
Equivalently adjoining the edge functions in
forest order introduces a simple new place at
each step, yielding degree six as above.

Fix one sixth root \(w_i\) of each \(Z_i\).
For each adjustment \(W_i=\rho_i w_i\) with
constant nonzero \(\rho_i\). The monomials of
\(H\) in the traces remain independent: in the
basis of exponents modulo six every occurring
coordinate has exponent one or minus one, and
every absent coordinate has exponent zero.
For \(W_i\) alone the same reasoning needs only
exponents zero and one. Multiply over at most
36 indexed choices per row, counting all six
adjustments and their six roots with multiplicity.
This time the invariant product is a rational
function. At either simple zero or pole in a row
the trace has pole order \(1/6\) in the original
valuation and there are no other poles. The
degree of the pole divisor, hence the number of
common successful columns, is at most
\[
                      B_d=d\,36^d/3 .
\]
The bound is for actual torus answers or regular
traces. A verifier allowing a singular trace
without its guard would accept spurious roots.
The good-input restrictions remove sites.

### Density, branching and bit formulas

Let \(M\) and \(L\) be the row and column counts.
If \(\delta\) is the success fraction over the
rectangle, count \(d\)-element row subsets
through each column. Convexity gives
\(L\binom{\delta M}{d}\le B_d\binom{M}{d}\)
when \(\delta M\ge d-1\), using the convex
extension by zero below \(d-1\). Thus
\[
            \delta\le (d-1)/M+(B_d/L)^{1/d}.
\]
The trivial bound already suffices if \(M<d\).
For different paths the same inequality applies
to the subset assigned to each. Union bound over
their number, including all input-dependent choices
of precomputed formulas. The signs and adjustments
were already included in \(B_d\).

Pad the canonical field representatives to
\(l=\operatorname{bitlength}(p)\) bits with
failures. Split the low \(r\) bits from the high
\(l-r\). The two sets of offsets are separately
injective modulo \(p\), as their sizes are below
\(p\) and two is invertible. This suffices even
if some padded sums repeat in the field. Returning
to uniform units costs a factor at most two.
At TF28 \(l\ge332192807\). Both caps above are
at most \(d\,128^d\) for all \(a\le64\). The
[integer calculation](quotient_rank.py) reserves
one bit for the sum and one for padding.

For a ratio of two polynomials of total degree
at most \(D\) in individual bits, reduce to
multilinear form on the cube. Every term involving
only row bits uses the constant column feature.
Group every other term by its row monomial, whose
degree is at most \(D-1\). Keeping the two sets
of column features separate suffices with
\[
             d=1+2\sum_{j=0}^{D-1}\binom rj .
\]
There is no coefficient height restriction. The
following are conservative exponents \(b\) for a
per-formula success probability at most \(2^{-b}\).

| Bit degree | Low bits \(r\) | Dimension | \(b\) |
| ---: | ---: | ---: | ---: |
| 1 | 83,048,199 | 3 | 83,048,193 |
| 2 | 12,891 | 25,785 | 12,873 |
| 3 | 696 | 485,115 | 675 |
| 4 | 181 | 1,976,885 | 158 |
| 5 | 87 | 4,671,439 | 62 |
| 6 | 56 | 8,432,847 | 30 |

For an arbitrary pair of block tables admitting
the displayed factorization at \(r=352\) with
one million column features, the exponent is
323. Even granting \(2^{256}\) such paths leaves
a bound of \(2^{-67}\) per target prime. For
scalar signed squares on the [short weighted
prime bank](cubic_short.md), the maximum atom
is below \(13400/2^{192}\) by the weight mass
bound. Relative to a full 192-bit rectangle this
costs at most 14 bits, with no padding correction.
Dimensions two through five then give exponents
47, 30, 21 and 14 at the respective splits
63, 49, 38 and 34 bits. These probability bounds
apply to the **fresh** argument. Preprocessing
which observes that argument and changes the
table must be counted as path selection or
included in the operations that produce the forms.
They do not cover arbitrary bit algorithms.

## A direct packing bound for short prime products

For one multiplicative branch on a fresh prime
\(\ell<2^{192}\), a nontrivial residual equation
has \(\ell^h=\pm c\), \(h\ne0\). Work in the
cyclic quotient by signs. Its order is
\(m=(p-1)/2\). The allowed inputs lie in one
coset of a subgroup of size \(D=\gcd(h,m)\).
For \(s\) admitted primes take all exponent vectors
in \(\mathbb Z^s\) summing to zero, with sum of
positive entries at most
\(T=\lfloor(n-2)/384\rfloor=865085\).
Their products lie in the subgroup. No two agree
even up to a sign: on cross-multiplying, both
positive integers are below \(2^{384T}\), so
their sum is below \(p\). Unique factorization
distinguishes them. Consequently
\[
 D\ \ge\ B_s(T)=\sum_{j=0}^{s-1}
 \binom{s-1}j\binom{s-1+j}j\binom Tj .
\]
To count these vectors, subtract two multisets of
equal total size \(v\) on \(s\) letters. A vector
of positive weight \(w\) leaves a common multiset
of size \(v-w\). Thus the generating function for
the cumulative ball count is
\((1-u)^{s-1}\sum_{v\ge0}\binom{v+s-1}{s-1}^2u^v\).
The sum is the derivative of order \(s-1\) of
\(u^{s-1}/(1-u)^s\) divided by \((s-1)!\).
Leibniz gives the stated formula.

The agent extended this to several independent
arguments. Select a nonsingular \(r\)-minor of
the residual integer exponent matrix and freeze
the other inputs. The projected solutions lie
in a coset of its modular kernel of size at most
the absolute determinant, by Smith form. With
\(g\) multiplication, division and inversion
gates every such determinant is at most \(2^g\).
Adjoin one column and defining equation per
intermediate gate. Eliminating the unit triangular
gate block recovers the chosen minor. Each gate
row is a sum of at most two incidence rows,
including a zero vertex, and each comparison row
is a single incidence. Expand the determinant
by multilinearity.

Reveal the \(r\) coordinates in order. The possible
values at step \(j\) given a feasible prefix lie
in a coset whose size \(D_j\) is the ratio of
kernel sizes before and after fixing that coordinate.
Thus \(\prod D_j\le2^g\), and if the successive
support caps are \(s_j\), then
\(\prod B_{s_j}(T)\le2^g\). Multiply the maximum
possible \(\prod s_j\) by the sampler atom bound
to the power \(r\). The [packing calculation](quotient_packing.py)
keeps only the least cost for each support product
and discards dominated states. A 300-gate branch
can support at most 16 prime arguments on one
informative coordinate, 72 pairs at rank two or
216 triples at rank three. Even taking a union
over all 7,766,338 candidate positions, the bounds
are below \(2^{-151},2^{-327},2^{-504}\) respectively,
before branch multiplicity. A shared bank does not
require independence between positions. Distinct
branches still cost a union bound. These claims
require a nonzero residual exponent minor on the
claimed inputs, and apply to multiplication-only
proposals including the final relations.

For comparison allow arbitrary affine combinations
and introduce graph variables for the \(g\)
products and divisions. On the valid denominator
open set, success components of codimension at
least \(r\) in the \(t\) fresh inputs have
probability at most \(2^g(13400/2^{192})^r\).
Indeed the graph is isomorphic to its input
domain, and iterated Bézout bounds the sum of
degrees by \(2^g\), including arbitrary affine
equalities. For an irreducible component of
dimension \(d\) and degree \(D\), independent
inputs of maximum atom \(\lambda\) give a bound
\(D\lambda^{t-d}\). Slice a constant coordinate
at cost \(\lambda\), or slice a varying coordinate
at all its values, dropping dimension by one and
keeping the sum of degrees in each slice at most
\(D\). Apply induction. Linear independence of
the equations alone does not guarantee the needed
codimension. At 300 gates and codimension two this
bound is \(9.29\cdot10^{-18}\) per position.

## Verification

~~~sh
/usr/bin/time -l nice -n 15 python3 -B quotient_rank.py
/usr/bin/time -l nice -n 15 python3 -B quotient_packing.py
~~~

All 4,096 two-row systems over \(\mathbb F_3\)
gave nonzero determinants on the selected spans.
At 127 the seven determinant norms attained
degrees 2, 4, 16, 16, 2, 58 and 96. The last
met its bound. All directly detected row
dependencies forced a norm zero. Repeating a
row offset deliberately made the norm identically
zero. The three-row torus at 46,663 had 46,656
columns with six trace choices, five with four
and two poles. The determinant condition held on
225 columns. It is only a necessary condition.
All 25 brute-force lattice balls agreed. The
agent independently derived the packing formula
and the degree-one through degree-six splits.

Apple M4, Python 3.14.6 and NumPy, 2.35 CPU
seconds and 2.89 summed wall seconds, under
70 MiB peak RSS. The tests used small auxiliary
fields. No new holdouts or target powers. The
previous [TF28 price](signed_root.md) still
requires at most 2.18561 seconds per full torus
attempt, including all table work and validation,
with 76 days reserved and two 25.72-day proof
paths. The bound rules out the specified small
representations. It gives no speed credit against
the 325,150 T4-year direct median.
