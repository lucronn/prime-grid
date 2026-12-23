# Sharing products between four transform outputs

## Protocol before the physical root test · December 22, 2026

The [two-instruction limit](gfn_discovery_short_products.md)
priced separate edges. Try sharing across a pair of layers,
including cascades of products with arbitrary coefficients
per root position. Use the [skipped K schedule](gfn_discovery_centered_pair.md)
as the control. A quartet at local depths 1 and 2 takes
four field products, two plain folds, and eight additions
before fusion. K uses ten low multiplications, four signed
high products, two shifts and six remaining additions in
each direction when each low multiply-add counts once.
There are four of these quartets per 16-word run, at four
run bases and 45,056 warp visits per run. One fewer low
product at every such quartet in both directions could
remove 1,441,792 warp visits per square. Replacing a full
three-operation product would triple this gross amount.

* First ask if three field multiplications per quartet can
  do the work of four. Allow arbitrary shared intermediates,
  addition chains and root-dependent scalar choices, with
  fixed addition wiring. Try a rank test on differences of
  the four-by-four matrices for different slots of the same
  kernel. For forward outputs also test whether a three-gate
  circuit forces the fixed additions to implement a square
  root of minus one up to scale. Use the six mandatory
  primes and test free fixed field constants as a control.
* Next allow sharing individual low words, preserving K's
  existing four high products, two shifts, all their exact
  inputs and the exact four signed outputs. Treat the six
  quotient results as extra sources only after checking
  that actual inputs span the augmented affine module
  modulo 2. Work over the full ring modulo 2^32 for the
  product lower bound. Check both directions, all bases
  2, 32, 512, 8192 and both local groups separately. Use
  all the slots of each schedule in the six mandatory
  fields. Test an additional causal restriction on forward
  circuits that complete the first pair of splits before
  multiplying the second layer's plain offset b. Report
  the unrestricted and restricted conclusions separately.
* Compare against direct field evaluation and the physical
  orientation. Use deterministic edge, independent random
  and high-product half-tie inputs. The forward entrance
  includes all centered words and the inverse entrance
  includes the full ordinary residue interval. Check for
  loss of independence with a biased sample. Reverse
  signs and omit corrections as negative controls. Check
  the lower-bound method against exhaustive small rings
  and known achievable circuits. Record any failure of a
  sufficient test. Require independent scrutiny of the proof.
* Use the offline host environment, a single low-priority
  thread and zero GPU time. Keep the held-out outcomes sealed.
  Price a promising implementation with conversions and
  corrections. Require matched verified device times for
  campaign credit. A lower bound for a fixed arithmetic
  contract leaves redesign of the contract open.

## Extension before the independent host test

The local 1→2 low-word variation gave nine forward and ten
inverse Smith factors. A separate last-gate test appears to rule
out nine in the forward direction with up to eight ternary adds
even when the two stages interleave. The key new observation is
that all field moduli are one modulo 2^19. On that shorter ring,
the last multiplication that can see a particular three-coordinate
input must account for a two-dimensional change using just one
output direction. One exceptional direction needs the full
32-bit test across fields.

* Test all local adjacent pairs, including 0→1 and 2→3 and
  the corresponding inverse orders. Choose the first min(B,16)
  slots for each base and group in every mandatory field. Build
  the actual K header on the host. Use independent random words,
  reconstruct the complete affine map from the recorded inputs,
  quotients and outputs modulo 2^32, and check the other rows.
  Compare with the analytical maps at the middle pair. Keep
  each orientation separate and require rank five modulo two
  on differences of (w,u,v,wu,wv) within fields pooled over
  the six choices. Retain failures in small bases. Check the
  first-stage sum and difference explicitly wherever one must
  also remove the plain input fold.
* Calculate the maximum number of common field additions allowed
  by the direct sum proof. Verify a control that spends a fixed
  fourth-root product to reduce the number of varying products.
  For inverse pairs check differences directly on physical
  coefficients. Use the bases with enough positions for fixed
  orientation. A physical check uses the published signed
  contract and does not require every possible input to arise
  on a particular exponent trajectory.

## Result

The regular 16-word K transform has four run bases and
\(1+2+4=7\) parent groups for adjacent layers at each base.
On **all 28 forward and 28 inverse schedules**, the existing
ten low products per quartet are minimal for the contract below.
The forward result allows up to seven separate three-input additions.
The inverse result allows arbitrarily many fixed additions.
The proof lets a product feed any subset of the four outputs
and allows interleaving the two layers. The strongest test
also allows access to the quotient results before their normal
production points.

The [separate field result](#field-products-across-parallel-quartets)
covers different arithmetic contracts. In particular, for the
three larger bases, two parallel forward quartets with the same
roots still require eight full field multiplications with up to
86 binary additions across both. The inverse result covers all
four bases. These product counts give zero new elapsed credit.

### Exact low-word contract

Work in \(S=\mathbb Z/2^{32}\mathbb Z\). Require the four
signed high products and two arithmetic shifts to have the same
inputs and quotient words as K, and preserve its four final
signed words. Allow arbitrary fixed sign changes, copies, any
fixed operand order, and any additive constants including
slot-dependent biases. Charge a low multiplication for each
product by a scalar, including ones by the modulus. The scalar
may be arbitrary in each field and slot. Its instruction may
add or subtract one other word. Count any further addition of
up to three signed inputs separately. The instruction graph is
common across slots and the six mandatory primes. The bound is
per quartet. Extra shifts that scale data, data-dependent
selections, more high products or changing the signed
representatives require separate treatment.

The four high results and two shift results supply six
auxiliary variables. After a slot is fixed, all other operations
are affine in the ten sources consisting of the original four
input words and these six variables. They are linked by the
nonlinear quotient calculations. To justify using them as formal
sources, append a constant one and exhibit eleven actual
evaluations whose determinant is odd. Such a matrix is invertible
in S, so agreement on these evaluations forces identical affine
maps. The [host reader](gfn_discovery_quartets.py) finds the
pivots separately at each setting. It checks the reconstructed
map against all 64 observations and the analytical map. This
is a local contract on independent input intervals. The
deterministic samples need to be admissible local inputs, with
no requirement to occur on a single exponent trajectory.

At the middle pair the promise includes forward inputs in
\([-h,h]\) and inverse inputs in \([0,q-1]\), \(h=(q-1)/2\).
The outer pairs use centered forward and inverse inputs
except for the biased last inverse entrance at base 8192,
which uses ordinary residues. These intervals fit the
[existing range certificate](gfn_skip_layers.md#forward-and-inverse).
The signed differences at a reversed gate use its original
rounding before negation. The replay compares the two inverse
joins against the fused crossing as well.

### Lower bound from the input coefficients

After cutting the low products at their multiplication
outputs, write the homogeneous part as
\[
 g=\Lambda(A X+C g),\qquad Y=B X+U g .
\]
Here \(X\) lists the sources, \(C\) is strictly lower triangular
and \(\Lambda\) is diagonal with the slot's product constants.
The fixed matrices are integral. The additive term in a
multiply-add passes straight through when the multiplication
is cut. Biases drop out of the homogeneous part. The
coefficient matrix of the observable words is
\[
 T=B+H A,\qquad H=U(I-\Lambda C)^{-1}\Lambda .
\]
Thus all rows of all differences \(T_i-T_j\) are in the
row module of A. If the stacked differences have r nonzero
Smith factors over S, any such circuit needs at least r low
products. Indeed the subgroup killed by two has dimension
r over the binary field, injects into the corresponding
subgroup for A, and the latter has dimension at most the
number of rows of A. This works even for differences divisible
by high powers of two.

The observations include the second layer's actual high and
shift inputs. In the forward pairs with a skipped second layer
we removed the two plain intermediate words before the test.
In an inverse pair with a skipped second layer the two plain
sums are already outputs. The table lists all nonzero Smith
exponents, with multiplicities indicated by powers in parentheses.

| Direction | Schedules | Exponents |
| --- | ---: | --- |
| Forward | 20 | 0 (3), 1, 19 (3), 20, 21 |
| Forward | 8 | 0 (3), 1, 19 (3), 20 (2) |
| Inverse | 1 | 0 (2), 1 (2), 19 (2), 20 (4) |
| Inverse | 8 | 0 (4), 19 (4), 20 (2) |
| Inverse | 19 | 0 (4), 19 (2), 20 (4) |

This proves the inverse claim. For the middle forward pair
alone the first-stage differences also need four factors,
and the suffix on the plain offset b and four new quotient
sources needs five. The next argument excludes nine without
any restriction on when b enters a product.

### Why nine forward products fail

Normalize each reversed split by taking its negative second
output and then its first. When this changes the branch order,
exchange the child roots and apply the branch sign to the
already computed child quotient. Call the resulting parent
and two child multipliers w, u, v. Write f for the first
plain fold of b, taking \(f=0\) on the middle pair. Write h
here for the high product on d and \(k_+,k_-\) for the child
high products. Dropping only slot-dependent constants, the
weighted inputs to the children are
\[
 Y_\pm=b-q f\ \pm (wd-qh).
\]
Use the following three observations from the complete map,
formed by taking differences of inputs and of each output pair.
\[
 J=Y_+-Y_-,\qquad V=2(uY_+-qk_+),\qquad W=2(vY_--qk_-).
\]
Final plain folds cancel in these differences. The letter V
in this argument denotes an observed difference.

Delete the column for a, which has zero variation. Suppose
nine low products suffice. Then A on the remaining nine
sources is square and its integer determinant D is nonzero,
since the variation already has nine factors in S. With at
most seven ternary additions all minors of A have magnitude
at most \(3^7=2187\). Start with the coordinate rows and
append one new row at a time. Any minor using a new sum
expands into at most three previous minors. A cut product
leaves at most one signed passthrough. This argument covers
fanout and arbitrary dependencies.

Set \(x_j=\operatorname{adj}(A)e_j\) over the integers.
Choose the last j with a nonzero triple
\[
 (B_0,d_0,h_0)=(b-f,d,h)(x_j).
\]
Such a column exists by invertibility over the rationals.
Use H projected to the three observations. The difference of
its scaled column \(D H_j\) between settings is exactly the
difference of the observations evaluated on \(x_j\). This
uses multiplication by the adjugate, so D need not be a
unit. For every later column J has zero variation in S and
V,W have zero variation modulo \(2^{19}\), because all q
equal one modulo \(2^{19}\). The triangular recursion is
\[
 D H_j=\lambda_j G,\qquad
 G=D U_j+\sum_{i>j} D H_i C_{ij}.
\]
Consequently the J component of G is fixed in S, and all
three components are fixed modulo \(2^{19}\). All scaled
column differences at this precision lie in a single cyclic
submodule.

On the other hand take the feature tuple
\((w,u,v,wu,wv)\). Its differences from settings of the
same field pooled over the six primes have rank five modulo
two for 27 schedules. At base 2, local 0→1, this rank is
only three. Taking differences across fields as well gives
Smith exponents \(0,0,0,0,1\) modulo \(2^{19}\) there. Thus
for every schedule the row module contains twice every
coordinate vector at this precision.

The five coefficients of the observation vector on \(x_j\)
modulo \(2^{19}\) are respectively
\[
 (2d_0,0,0),\quad (0,2(B_0-h_0),0),\quad
 (0,0,2(B_0+h_0)),\quad (0,2d_0,0),\quad (0,0,-2d_0).
\]
Twice each belongs to the cyclic submodule. In a binary word
ring any two elements of a cyclic submodule are comparable
by scalar multiplication, by ordering the valuations of their
scalars. Two nonzero vectors supported on different axes
cannot be comparable. All quantities \(4d_0,4(B_0\pm h_0)\)
have absolute value below \(2^{19}\) by the minor bound.
It follows that \(d_0=0\) and \(B_0=\pm h_0\ne0\) as integers.

One of V,W now has variation \(\pm4h_0\) times the change
of u or v modulo \(2^{19}\). Each coefficient has an odd
change for some pair within a single field. The smallest
valuation of this component's change over all settings is
therefore \(2+\nu_2(h_0)\le13\), attained within one field.
Since G in this component is fixed modulo \(2^{19}\), that
pair also attains the minimum valuation of the change in
\(\lambda_j\). The J change vanishes on that pair. Its gain
is fixed at the full word precision, so every other change in
\(\lambda_j\) also gives zero J change. Yet two mandatory
moduli differ by an odd multiple of \(2^{19}\), giving
\(-2h_0\Delta q\) with valuation at most 31. This is a
contradiction in S.

The middle-only test can use \(J=Y_+-b\) and subtract the two
observed plain intermediates from the corresponding first
outputs, eliminating the factors two on J and the weighted
parts. It then covers eight ternary adds as well. Seven
already suffice for the whole forward comparison. K uses ten
low products, four highs, two shifts and six additions per
quartet. A strict improvement with nine lows and the same
quotients would have room for at most six additions. This
proof permits changing the dependency order. It leaves open
reducing the additions alone or changing the nonlinear nodes.

### Field products across parallel quartets

Independently of the high-word contract, consider a linear
field circuit with fixed integer addition wiring shared across
the six primes. Allow signs and copies for free. Count every
other scalar multiplication, including one with the same
constant in every slot. At a fixed orientation the four
forward outputs can be normalized to
\[
 a+z^{2t}c\pm z^s(b+z^{2t}d),\qquad
 a-z^{2t}c\pm i z^s(b-z^{2t}d),\qquad s,t\in\{-1,1\},
\]
where \(i^2=-1\) is fixed in the field. Equivalently use
\(z=u\), \(s=1\), \(w=u^{2t}\) and \(i=v/u\) on the
normalized host tags. The larger three bases each have
at least four distinct nonzero choices of z with the same
orientation. For base 2 this particular test has too few
settings.

Take m independent copies on the same roots and allow
arbitrary sharing. Set a to zero in each copy and keep the
first three rows. Write the resulting \(n=3m\) dimensional
target as
\[
 T(z)=[z^s B,\ z^{2t}F,\ z^{s+2t}D],
\]
grouping like inputs. The respective columns occupy disjoint
three-row blocks across copies. In a block their entries are
\((1,-1,i),(1,1,-1),(1,-1,-i)\). The block determinant
is nonzero in every field. The four powers including one
have consecutive exponents in some order, so interpolation
at four nonzero distinct z is valid, also for negative
exponents. In particular the differences span both the
input and output spaces.

**Claim.** With k binary additions, if
\(9^m 4^k<\prod_{q\ {\rm mandatory}}q\), at least \(4m\)
scalar multiplications are necessary. This covers respectively
88, 86, 83 and 77 binary additions for \(m=1,2,4,8\).
The products may use arbitrary field constants as functions
of z, including products of precomputed roots.

Cut p such multiplications as before. Call the fixed output
matrix on the product results M. It has rank n by the
difference span. Start with B over the Gaussian rationals
and greedily append columns of M from right to left when
they increase rank. The selected square matrix has nonzero
Gaussian integer determinant. All minors of M have magnitude
at most \(2^k\) by the row expansion argument. Expanding
along B gives at most \(3^m\) unit terms times such minors,
so the determinant norm is at most \(9^m4^k\). Some mandatory
prime preserves both this determinant and its conjugate.
Use this field and the four slots for the rest of the proof.

Write \(L_j\) for the left annihilator of the columns of M
strictly after gate j. For every suffix the greedy independent
set stays independent after reduction. All higher minors that
vanished over the Gaussian rationals still vanish. The same
holds for the conjugate with D replacing B. Therefore
\(\dim(L_jB)=\dim(L_jD)\), since the two augmented suffix
ranks agree and one subtracts the same suffix rank. The three
projection spaces \(L_j B,L_j F,L_j D\) can increase at no
more than \(2m\) distinct positions. The first and third grow
together, and each projection has final dimension m.

Now substitute out the r gates with constant scalar across
the four selected slots. In this counting step allow their
constant field coefficients in the remaining linear maps.
For a retained j the new output column is its old column plus
a combination of later original columns. Thus \(L'_j\)
contains \(L_j\). At a retained step where \(L_j\) grows,
a vector in it detecting column j still detects the new
column. Hence \(L'_j=L'_{j-1}+L_j\). A projection growth
at this step requires one of the old projection growths.
Each output flag has n increases in total, so the reduced
flag has at most r additional growth positions. Its three
projections can grow at at most \(2m+r\) positions.

For the reduced circuit let \(P'_j\) be the span of the
first j direct input rows after the cuts. This flag also
has n increases. At any simultaneous increase of \(P'_j\)
and \(L'_j\), some output projection must grow. Otherwise
take x annihilated by the preceding input rows and detected
by the new one, and take a row in \(L'_j\) detecting the
new output column. For every row in \(L'_{j-1}\) its
target applied to x is constant across slots, since it sees
only direct inputs and preceding products. Interpolation
forces all three nonconstant coefficients separately to
vanish. With no projection growth the new row then also
has zero target on x, using a possibly different old row
for each projection. The circuit value would be a fixed
constant plus a nonzero fixed multiple of the new gate's
scalar, contradicting its variation. Thus
\[
 2n-(p-r)\le2m+r,\qquad p\ge4m.
\]
This proof needs the fixed addition graph and the norm
condition. Giving the fourth root i for free permits the
three varying products \(z^s b,z^{2t} c,z^{s+2t}d\).
Use their first and third difference times i for the second
pair of outputs. The host check verified this control. With
unlimited common additions a Chinese remainder representative
of i could itself be implemented by addition.

For the inverse directions, in sum and difference coordinates
the four outputs, up to fixed signs and permutations, are
\[
 S_0+vD_1,\quad S_1+uD_0,\quad
 w(S_0-vD_1),\quad w(uD_0-S_1).
\]
For two slots, subtract the matrices. The first two rows
isolate \(D_1,D_0\), then the last two isolate \(S_0,S_1\)
when all three roots change. The determinant in original
coordinates is \(\pm4\Delta v\Delta u(\Delta w)^2\).
The first two slots satisfy this condition in all 28 inverse
schedules in every mandatory field. Each scalar gate contributes
at most one dimension to the output span of differences,
so m parallel copies require at least \(4m\) products.

### Experiments and decision

The [word checker](gfn_discovery_quartets.py) covered all
209,712 middle settings, with 13,421,568 input vectors and
78,413 forced half ties at the first rounded product. The
largest observed absolute word among the checked middle
and output words was 1,795,630,395. Orientation and omitted
fold controls were detected at every setting. The rank check
rejected the repeated-input control. Enumeration of 256
small matrices and 288 scaled independent pairs over the
four-element word ring checked the Smith and cyclic arguments.

The [second implementation](gfn_discovery_quartets.cpp)
compiled the production skipped header with Clang and undefined
behavior checks. It exercised 4,200 settings over all three
pairs, with 268,800 new vectors. The first replay caught a
test-harness ordering mistake. An inverse tag used the
reversed forward child order at depth two. Limiting that
exchange to forward tags restored agreement. The final
recovered affine matrices matched the formulas exactly.
Independent reviews reproduced the middle feature ranks and
checked the last-column, addition-height and field proofs.

Use the [offline host environment](gfn_discovery_full_trits.md#reproduction)
with one low-priority CPU thread.

~~~sh
python -B gfn_discovery_quartets.py
python -B gfn_discovery_quartets.py --host
~~~

The measured final arithmetic and host runs used 3.98 and
4.75 CPU seconds on the M4 with peak resident bytes
137,625,600 and 191,987,712. The host time includes its
build. Development and independent review are additional.
No GPU or Colab use. The 43-bit outcomes and reserved labels
7–15 stayed sealed.

Retire sharing of individual low multiplications under these
contracts. Keep the [conditional budget](gfn_discovery_prefix42.md#result-of-the-throughput-check)
of 95,750.485438 T4-years at 50.008899% modeled delivery.
A different implementation can change the quotient inputs
themselves. For example, test a combined quotient for an
output sum in place of separate corrections on two arms.
Charge all extra low and high words, recover both signs,
and require a new signed interval proof across the next
layer before evaluating native dependency costs.
