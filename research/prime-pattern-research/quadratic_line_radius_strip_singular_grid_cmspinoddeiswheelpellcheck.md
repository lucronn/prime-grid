# Testing unit identities on every clipped subarray

## Protocol · 2026-12-19

At the [six-interval read](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcreditmask.md),
compare the full physical contribution with a
single centered representative of each real
ideal and with any other selected copy. Work
with the actual signed addresses \(x=1\bmod4\).
Do the Pell maps give pair cancellations within
a requested height or transport the entire
answer to a few lower heights? Require the
integer counts, the odd marks and all clipped
nodes in a rank split to agree. Check whether
a partner lies in the same or a new row,
and whether the first 30 height bits already
distinguish the shift. Use the independent
[fixed-row](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
and [moving-line](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmovingline.md)
calculations to audit the reduction.

Use miniature wheels 1, 5 and 7, step \(16M\),
widths 3, 5 and 8, \(D=8\). Use 2809/16384
and add a lower endpoint 1/8 to exercise actual
equality. Check that the companion involution
pairs exactly the norms below \(2X/9\), paying
attention to common content, allowed parity
at three and negative signs. For each slot
compare true integer weights with an independent
divisor count on the centered coordinates.
Compare every nonempty rank interval by a
complete binary subdivision at each start.
Test omitting noncentral terms, reversing the
strict inequality, treating two copies at
different heights as cancelling inside the
requested row and neglecting orientation after
a shift. Check the small-line divisibility
criterion on both affine and non-affine
controls. Reject an equality on one mismatch.

If exact-height recurrence fails, try using
only the centered representatives and sampling
a more regular subarray before evaluation.
The computational test is an exact identity
check. No label fitting, production powers,
GPU or cloud work.

### Additional joint-height control before running

Use the agent's reflected pair of heights
\(Y=3y-2e x,\ e=\pm1\) and test the diagonal
\(w=(y+Y)/2=2y-e x\). Compare the parity on
the half-line \(y<Y\) with the three-unary
theta identity at every \(w\le128\), including
multiples of three. Count the genuine integer
coefficients with no selection at three in
this test. Check the effect of imposing
\(N=7\bmod16\) and then \(N=31\bmod64\)
before collapsing the two signs. In the latter
case try to show that the terms paired away
by the unrestricted reflection survive the
production cut. Use the full physical sample
law to bound the mass of fixed points of the
reflection. The proposed new sampler is the
[regular block](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregular.md).
For small affine runs include an exact
transport using a nonunit with square norm
where the local multiplier is one.

Also test the subsequent binary-form and
prime-times-square predictions at every odd
\(3\nmid w\le 256\), with prime class
\(5,7,11,19\bmod24\) and prime valuation
one modulo four. Include an independent
binary representation count through 4096.
Compare both sign orientations, the physical
half-line and the clipped line. One missed
case rejects an unqualified identity.

### Follow-up after the first line replay

Test the agent's one-bit refinement with
\(\delta(\beta)=(\beta^2-1)/8\bmod2\) in
the same half-line terms. Compare with
\([t^{2w}]F^5G^3\) for \(w=3\bmod4,\delta=1\)
and \([t^{2w}]F^3G^5\) for \(w=1\bmod4,\delta=0\)
where \(F=\sum_{j>0,\ j\ {\rm odd}}t^{j^2}\)
and \(G=F(t^3)\). For \(w=7\bmod8\) compare
the first to \(4u^2+3v^2\) and the original
parity, and for \(w=1\bmod8\) compare the second
to the combination \(u^2+8v^2,\ u^2+24v^2\).
Check the binary reduction through 4096 and
keep explicit counterexamples when it fails.
Also test three consecutive images of a Pell
orbit as a non-affine counterexample to the
affine divisibility implication.

### Second refinement before the polynomial replay

Test the prime-researcher's two-bit formula in
the [joint calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
against a direct characteristic-two expansion
of the individual odd and even factors to
\(Z^7\) and height degree 4096. Compare the
two products with the actual address counts
for every odd height through 512 at each of
the four paired classes of offset modulo 16.
Include the effect of suppressing the infinite
Artin–Schreier sum after its first term and
forgetting the cube action on the second
address. Test every class of the Dickson
polynomials on the first six doubled dyadic
periods. If confirmed, determine how many
independent coefficients a general projected
kernel needs before using additional arithmetic
relations between heights.

## Results and limits

The [Pell calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
gives an integer equality for every selected
slot when it is transported to its centered
representative. This works for common content
too. The second copy below \(2X/9\) generally
has a different height. At fixed source
height, the target height modulo \(2^{30}\)
determines the unit power, and at each
nonzero power the target height then fixes
the original slot. A sum at one different
height therefore supplies at most one of
these positions by this symmetry alone.
The [moving-line result](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelmovingline.md)
also excludes nontrivial orbit collisions
on short affine runs with at least three
eligible dyadic labels. The special nonunit
straightening with direction \((19,6)\) and
scale \(17^2\) preserves the integer count
for norms prime to 17. Its new height does
not decrease the necessary scale.

At fixed tilted height \(w\) the full half-line
parity instead has a [binary-form formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md).
It agrees with the prime-times-square rule
for \(3\nmid w\). The symmetric product has
an exact fourth-order zero on the diagonal.
After taking out this zero it gives a product
of three unary square series. In particular
the old height and the tilted height supply
different summation problems. At \(w=7n^2\)
with \(n>1\) coprime to \(2,3,7,31\), the
known composite \(31n^4\) already accounts
for the entire odd parity. It is rejected by
the actual wheel.

### Finite evidence

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpellcheck.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelchebcheck.py
~~~

The [integer replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelpellcheck.py)
covered 64,728 positions, 4,044 with common
content, 23,560 companion moves and 39,442
valuation comparisons. The direct and centered
counts agreed at every one of 113,260 rank
nodes. Dropping noncentral copies changed
18,985 bits, cancelling partners across heights
changed 25,102 and missing orientation changed
9,468 individual marked slots. The \(1/8\)
control supplied 68 strict lower-edge cases,
35 of them marked. The square-norm nonunit
test passed 125 times. The affine valuation
test passed on 220 short runs, and three
curved Pell triples violated the corresponding
affine conclusion while keeping the norm class.

The full half-line count agreed at 5,791
offsets in aggregate over 128 odd heights.
Among those heights the two cuts modulo 16
and 64 changed respectively 22 and 58 of
the full sums. All 1,365 odd arguments prime
to three through 4,096 satisfied the binary-form
classification. The first offset bit agreed
with the two predicted products at every raw
height, including multiples of three. The
two further binary reductions passed all 42
compatible unit cases. The two runs used
**1.38 M4 CPU seconds**, 1.42 summed wall and
34,701,312 bytes peak RSS.

The [independent polynomial replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelchebcheck.py)
uses direct Dickson polynomials on every odd
and even factor and a separate bit-polynomial
implementation of the proposed series. All
65,552 factor coefficients through degree 4,096
matched. All 252 period checks, 1,024 paired
physical residue classes through height 512
and 2,048 binary or ternary reductions through
height 2,047 passed. Replacing the normalized
derivative series by its first summand changed
993 factor coefficients. Omitting the cube
substitution in the second factor changed 680
product coefficients. The two runs used
**.25 M4 CPU seconds**, .32 summed wall and
36,552,704 bytes peak RSS.

The first **two** nonlinear low bits of
\((\beta^2-1)/8\) thus have small exact
formulas in unary factors. They do not
supply the full high-address cut or its
production cost. For the actual read see the
[bilinear block](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
and [two-carry calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldicksoncarry.md).
