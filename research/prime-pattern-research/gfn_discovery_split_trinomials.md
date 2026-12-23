# Reciprocal trinomials at 100 million digits

## Before the finite census · December 21, 2026

Can a free choice of middle coefficient supply enough new
candidates for a high-degree transform? Consider
\[
   f(X)=X^{2D}+A X^D+1
\]
for D a power of two at least \(2^{23}\), signed 32-bit A,
integer radix \(x\ge2\) and
\(10^{99999999}\le f(x)\le2^{340000000}\).
This retains a large known divisor of the predecessor and
offers more than four billion possible coefficients. At
\(A=0\) it gives the [previous high-degree control](gfn_discovery_trace_density.md#three-dyadic-fields-and-the-high-degree-supply).
A sufficiently large pool could justify designing a new
arithmetic path for shared modular squaring.

Require direct, length 2D, fully split pointwise squaring over
distinct prime fields with \(p<2^{32}\), followed by ordinary
centered integer reconstruction of every reduced coefficient
before carrying. Require support at least for unscaled binary
digits at all positions. Grant every admissible field for free.
Inspect the coefficient of \(X^D\) in the reduced square of
\(X^{D+1}+\cdots+X^{2D-1}\). It should force
\(2(D-1)|A^2-1|<\prod p\). The test gives a necessary condition
for this arithmetic, even if we allow all other operations
to cost nothing.

* For \(D=2^{23}\) enumerate the complete set of admissible
  signed coefficients by lifting the possible traces in each
  split field. Prove coverage of higher powers and their native
  inputs by substitution. Predict that only \(A=0,-1,1\) pass
  the necessary size test. Preserve every exception. Check for
  repeated roots, missing negative lifts and the reducible sign.
* Compare the split test with direct root counts and the
  coefficient formula with literal polynomial division on small
  cases. Request independent replication. Use rigorous endpoint
  bounds at the physical height and count odd candidate values.
  Test whether even the combined pool with the two trace families
  can sustain a 50% gross chance if given independent nominal
  post-screen probabilities before screening.
* No new prime labels, sealed data, target-size powers or
  accelerator time for this calculation. Alternative transform
  domains, redundant residues, weighted coefficient estimates
  and special trajectory-only representations are outside the
  test.

## Stronger test after the reciprocal census

The A-only census left exactly −1, 0 and 1. Extend the
class to **all pairs** of signed 32-bit coefficients A and B
in \(Z^{2D}+AZ^D+B\), dropping the reciprocal restriction.
This also includes −1 as constant term and any sparse
construction with a word-sized constant. Require
\[
    Q>2(D-1)\max(|A|,|B|,|AB|,|A^2-B|)
\]
using two binary inputs, with support on
\([D/2+1,3D/2-1]\) and \([D+1,2D-1]\).
Predict that every survivor with \(B\ne1\) is immediately
reducible. Test with a second census, small direct arithmetic
and a separate proof that complete splitting is necessary
even when allowing arbitrary linear changes of basis around
exactly \(2D\) scalar squares per odd field.

## Rank and base-size extension before larger checks

The pair census left four candidates. Two directions could
affect applicability to a useful square algorithm.

* Permit more than \(n=2D\) bilinear products per field with
  arbitrary linear encoding and decoding, including the
  polarization of scalar squares. Test if fewer than \(5n/4\) still
  forces complete splitting. Show that the bound follows from
  a unit in the span of a few vectors dual to the input forms,
  and an upper bound for the number of distinct irreducible
  factors of a nonsplit trinomial. Test odd primes under 50 for
  powers of two through D = 16 and seek equality examples.
* Test the same two coefficients at the actual transform
  length \(n=2^{21}\). For \(2^{20}\le D<2^{23}\) the
  physical size forces \(x>2^{39}\). Require the two test
  vectors scaled by \(2^{37}\), well inside the native
  centered digit range. The product size should force at
  least three word primes. Enumerate every B meeting just
  this count at \(D=2^{20}\), then all A with at least three
  fields in that list. Predict that only the original four
  pairs remain, or that the capacity gate at actual x
  removes every exception. Use a separate enumeration
  for confirmation. This extension concerns shape and field
  capacity. The raw supply count concerns only the higher
  degrees.

## Extension for mixed products before testing a new supply

A review found a strict distinction between scalar squares and
arbitrary products of two linear forms on the same input.
Polarizing the second kind may double the count. Test whether
this can actually reopen the candidate supply. At \(D=2^{23}\)
try all \(A=4,8,\ldots,256\), \(B=1\), even x in the same
height band. Translation by one gives the Eisenstein test at 2.
Seek three primes in \([2^{30},2^{32})\), each −1 modulo D,
with \(A^2-4\) a nonzero square. Require a complete square
algorithm with exactly \(2D\) field products per prime,
including recovery after linear changes of basis. Check the
minimal possible number of fields on the native signed box
with radius \(x/2-1\) and adequacy at radius x.

Require more than 1,619,814 distinct inputs surviving every
prime through 257 in this pilot. Count all removals and compare
a second implementation. Check the mixed-product algorithm
against direct squares and polynomial division on small rings,
with nontrivial recovery and damage controls. State a rigorous
proof path and compare the field count with the incumbent
eleven-field, length \(2^{21}\) square before doing any larger
work. These are new small-prime screens of a separate family.
The earlier 42-bit sample stays sealed.

### Follow-up after the small-prime count

All 64 coefficients qualified and 2,702,206 candidates survived
through 257. Check the fixed panel at the 12-bit and 16-bit
cutoffs of 4,096 and 65,536. A decline proportional to inverse
logarithm suggests fewer than 1,619,814 survivors by the latter.
Use periodic arithmetic, verify the earlier count and compare
against an independent sieve. Stop this panel if it misses that
quota or cannot overcome the 24/11 field-count disadvantage.

### Further rank control

The mixed construction suggests an exact condition at n
products. Test whether the span of quadratic output functionals
representable by one product of two linear forms has dimension
\(\sum_i d_i\min(e_i,\lfloor2/d_i\rfloor)\), where the
irreducible degrees and multiplicities are \(d_i,e_i\).
For a single scalar square predict the number of distinct
linear factors. Enumerate pairs of normalized forms for
all quartics of the indicated shape over 3, 5 and 7. Work in
odd characteristic and require correctness on every input.

## Which field products suffice?

Use the algebra \(R=\mathbb F_p[Z]/f\) of dimension
\(n=2D\), for odd p. The two successful controls below are
mathematical properties of arithmetic representations. They
place no restriction on primality outside these models.

### Scalar squares and bilinear multiplication

A formula with r scalar squares of linear forms and linear
decoding yields a bilinear multiplication formula with r
products by polarization. Correctness on all binary vectors
already suffices, using the basis vectors and pairwise sums.
The same applies to a common nonzero scaling. The two capacity
probes alone would give insufficient information for this step.

Write a bilinear formula as
\(xy=\sum_i L_i(x)M_i(y)c_i\).
At least n left forms must be independent, since a common
nonzero kernel element contradicts multiplication by one.
Choose n and take the dual basis. For each of the t distinct
irreducible factors of f choose a dual vector with nonzero
projection to the associated residue field. At most t basis
vectors suffice. Weight them by distinct powers of an
indeterminate. The sum is a unit over \(\mathbb F_p(T)\)
because each of its residue projections is a nonzero
polynomial. Multiplication by this sum has rank n, and at
most \(r-n+t\) active terms. This gives the usual
Alder–Strassen bound \(r\ge2n-t\) directly here.

For \(B\ne0\bmod p\) each of the at most two possible values
of \(Z^D\) has zero or \(\gcd(D,p-1)\) linear lifts. Since
D is dyadic, a failure of complete distinct splitting gives
at most D distinct linear roots. Hence \(t\le D+D/2\).
For \(B=0\bmod p\), count one zero root and at most D other
factors. Thus **fewer than 5n/4 products for bilinear
multiplication, or fewer than 5n/4 scalar squares, force
complete splitting**. Over p = 17, \(Z^{32}-1\) has 16
linear and eight quadratic factors. Three scalar squares per
quadratic factor attain 40 squares, exactly the boundary.
The [small-field checks](gfn_discovery_split_trinomials.py)
covered 41,848 rings, including 40,576 nonsplit cases and
3,640 attaining the factor-count bound.

### Exact n mixed products for a square

If one gate may multiply two different linear forms on the
same input, polarization may introduce two terms. The previous
threshold does not apply. For an output functional \(\ell\)
realizable as \(\ell(x^2)=L(x)M(x)\), the bilinear form
\(\ell(xy)\) has rank at most two. Its radical is an ideal,
since \(\ell((zx)y)=\ell(x(zy))\). In particular \(\ell\)
annihilates that ideal. If \(f=\prod g_i^{e_i}\) with
\(d_i=\deg g_i\), the quotient by the radical has dimension
\(\sum_i d_i j_i\le2\), with \(0\le j_i\le e_i\).
All such functionals therefore factor through the common
quotient retaining only exponents
\(\min(e_i,\lfloor2/d_i\rfloor)\).

Conversely, each retained component has dimension at most
two. In a quadratic component complete the square so
\(I^2=\delta\), including \(\delta=0\) for a repeated
linear root. Put \(s=uv\) and \(t=(u+v)(u+\delta v)\).
Then
\[
 (u+vI)^2=t-(1+\delta)s+2sI .
\]
Both products are linear combinations of output coordinates.
The span dimension is exactly
\(\sum_i d_i\min(e_i,\lfloor2/d_i\rfloor)\). A single
square gate gives the analogous count of distinct linear
factors. The squaring outputs span all of R by polarization
with one, so n gates require invertible decoding. Consequently
**exactly n mixed products suffice if and only if every
primary component has dimension at most two**. This includes
irreducible quadratics over odd fields. The proof concerns one
layer of products between linear maps.

Enumerating 93,266 pairs of normalized linear forms confirmed
both span formulas on all 83 test quartics. Exactly 54 admitted
four mixed products. The [mixed-product replay](gfn_discovery_quadratic_square.py)
checked 153 rings with 1,122 quadratic components, 918 direct
square comparisons and 918 detected corruptions.

## Complete split census and exact coefficient test

Put \(Y=Z^D\). In the quotient
\(Y^2=-AY-B,\quad Y^3=(A^2-B)Y+AB\).
Squaring the binary vectors on the two intervals above
gives only one exponent divisible by D in each unwrapped
product. Those exponents are \(2D,3D\) with multiplicity
\(D-1\) each. The four resulting coefficients give the stated
necessary range bound for centered reconstruction. We use
ordinary coefficient recovery from the product Q of distinct
prime moduli. Extra parity bits or special trajectory bounds
require a different range calculation.

Complete splitting requires \(p=1+kD\) and two distinct
nonzero roots of \(Y^2+AY+B\) in the subgroup of order k.
Conversely, each such root gives D distinct lifts. Their
product B belongs to the subgroup. Given B, enumerate each
unordered pair \(r,B/r\) in the subgroup and lift
\(A=-(r+B/r)\) to the signed word interval. First bound Q by
the product of all fields supporting B alone, then recompute
it from the fields supporting each pair. For \(B=1\) a
separate trace recurrence found the same answers. The only
additional A appearing twice in this case was −1,509,949,443.
Its \(A^2-1\) equals eight times its entire two-field product.

At \(D=2^{23}\), 44 primes give 22,580 signed B incidences
and 22,513 distinct B. The first size check retains three.

| B | Potential fields | Distinct A | Surviving A and field counts |
| ---: | ---: | ---: | --- |
| −1,509,949,443 | 2 | 506 | None |
| −1 | 24 | 6,093 | 0 (24) |
| 1 | 44 | 11,095 | −1 (10), 0 (15), 1 (17) |

A solution at twice D must also pass at D. The higher power
image is contained in the lower one and the range test is
weaker at D. At \(2^{20}\le D\le2^{22}\) even x equal to
\(2^{39}\) gives fewer than 328 million bits, including the
lower terms. The signed test vectors scaled by \(2^{37}\)
therefore fit inside the native centered box. Their bound
requires at least three word fields because \(B\ne0\).
The census at \(D=2^{20}\) counted 1,642,315 signed B
incidences. Only ±1 appeared three or more times. Of 411,251
A incidences for −1 and 819,128 for +1, the same four pairs
were the only ones in three or more fields. The checks also
covered 8,600 single-parameter root counts, 95,757 two-parameter
root counts, 465 signed lift panels and 996 literal divisions.
Independent subgroup enumeration agreed at both exponents.

### Remaining high-degree candidates

The pair \((0,-1)\) gives a difference of squares. The pair
\((1,1)\) factors as
\((x^D+x^{D/2}+1)(x^D-x^{D/2}+1)\).
For the other two pairs, higher powers are already included
at \(D=2^{23}\) by replacing x with a power of x.
The common integer interval is 912,987 through 1,260,512
by outward logarithms and a second integer enclosure.
Writing \(y=x^D\), we have
\((y-1)^2+1<y^2-y+1<y^2+1\).
The consecutive y values are separated by more than one,
so the two families are disjoint. There are **347,526**
odd outputs for \(A=-1\) and **173,763** for \(A=0\).
This 521,289 is coincidentally equal to the previous count
for three different families. Adding the two trace families
gives at most 868,815 raw values. Even granting every one
the nominal deep-screen odds independently gives 31.279872%
gross, requiring 1.84776× the assumed odds to reach half.

## A larger family using quadratic components

At \(D=2^{23}\), each \(A=4,8,\ldots,256\) makes f translated
by one Eisenstein at two. Its reduction is the leading monomial
alone and its constant is 2 mod 4. The height interval for even
x is 912,988 through 1,260,512. The logarithmic error allowance
in the earlier enclosure covers all these A. At each x the
outputs increase strictly with A. Consecutive even x give
disjoint ranges because \((x+2)^D-x^D>256\).

A deterministic proof path is available. For \(z=x^D\),
\(F=2z\mid f(x)-1\) and \(F>\sqrt{f(x)}\). The prime
decomposition of x gives that of F. Pocklington's criterion
can therefore certify a candidate using the usual full power
and gcd tests for every prime dividing F, with independent
verification. This specifies a path to proof for a survivor.

For the 42 word primes in the stated range with \(D\mid p+1\),
every nonzero base-field element is a D-th power over
\(\mathbb F_{p^2}\) since \(p-1\mid(p^2-1)/D\).
A nonzero square discriminant therefore ensures complete
splitting over that quadratic extension. Over the prime
field all irreducible components have degree one or two.
Each A qualified in 13–28 fields, at least four below
\(2^{31}\). The mixed formula uses exactly n products per
field. At radius \(x/2-1\) the lower product requirement
is at least 52,442,012,277,583,642,290, above \(2^{64}\).
At radius x each unwrapped coefficient has magnitude at
most \(2Dx^2\). Combining the at most three contributions
using \(Y^2,Y^3\) gives a sufficient product greater than
\(4Dx^2(A^2+A)\), below \(2^{90}\). Three of the stated
word primes suffice.

| Screen | Remaining | Cumulative removals |
| --- | ---: | ---: |
| Even x | 11,120,832 | 0 |
| Through 257 | 2,702,206 | 8,418,626 |
| Through 4,096 | 1,860,052 | 9,260,780 |
| Through 65,536 | 1,404,524 | 9,716,308 |

For each small prime and nonzero x residue only one class
\(A=-(x^D+x^{-D})\) is excluded. Above 257 the computation
uses a table of the two roots for each A and composes the
squaring map along 1, 2, 3, 5, 10, 20 and 23. The independent
calculation generated power classes by a primitive root and
a trace recurrence. It reproduced all counts. The largest
remaining group was A = 72 with 65,168 inputs.

**Decision.** This panel falls 215,290 short of the reference
quota before any further screening. Even imposing the same
hypothetical deep-screen prime odds on these 1,404,524 gives
45.470644% gross under independence. Three length-\(2^{24}\)
fields occupy \(24/11\) times the scalar slots of the
eleven-field parity square before linear maps and conversion.
This is an arithmetic comparison only. The new panel has no
observed prime lift or device timing. Retire the 64-coefficient
panel for the matched budget. A broader panel can increase
supply but would still face the arithmetic cost.

## Reproduction

Use the project Python 3.12 environment with python-flint
0.9.0 and NumPy 2.5.5. Both replays run offline.

```sh
python -B gfn_discovery_split_trinomials.py
python -B gfn_discovery_quadratic_square.py
```

The two single-thread checks used 2.62 and 1.83 CPU seconds
and 73,777,152 and 69,599,232 peak resident bytes respectively.
The independent compiled 16-bit census used .403 CPU seconds.
No accelerator work or time credit for this family.
