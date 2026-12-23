# Exact leading order for a projective mask on a raw base interval

## Protocol before running · December 21, 2026

Use the [projective weights](gfn_theta_raw_mask.md) over
the field of 128 elements. Include both residue classes
in natural order, arbitrary cyclic starts, and a subsequent
contiguous subinterval without resetting its bit weights.
Seek the exact order at one of the mask in the
[ordinary joint coefficient](gfn_theta_interval_sum.md#one-coefficient-for-the-whole-interval).
An efficient order calculation would determine the size of
an explicit folded table before attempting the full answer.

* For \(J(D)=(D^{2^e}-1)/2^{e+2}\), predict that replacing
  J by the signed linear coordinate
  \(y=(\pm D-1)/4\), choosing the sign that makes y integral,
  preserves the order on any binary subset. Split a local
  position into \(4j+l\), retain carries, clip borrows and
  field amplitudes. Test whether retaining only the earliest
  linearly independent vectors over the binary field after
  each digit returns the least index with nonzero Hasse
  coefficient. Require the zero mask to be recognized too.
* With seed 20261221, check 96 masks on small intervals
  with 16 to 127 positions, arbitrary cyclic origin, full
  intervals and translated subintervals. Include normalized
  powers at exponents \(e=1,3,22\) on the same positions.
  Compare every order with direct weight generation and
  Pascal expansion. Seek failures for dropping projection,
  the sign choice, or resetting the position at a child.
  Compare against retaining all low vectors on small cases.
  Reject the formula on one mismatch.
* On 147,862,208 physical positions require order 48 for
  unit weights on the full raw interval and \(2^{25}-1\)
  for only lane zero in the first \(2^{27}\) positions.
  Test an empty projection and four projective draws,
  including a wrap and a cropped child. Independently verify
  each when its Hasse order is below 1,024 by folding the
  tensor weights first at a short period. Time one local
  low-priority CPU thread with no new physical labels,
  cloud or accelerator. Report the span and effect on
  discovery cost including proof and replay.

### Extremal control before a second check

After the random checks seek the **maximum** over all
nonzero masks. A collision of signed y values modulo
\(2^{28}\) requires \(D+D'=5\cdot2^{30}\). Predict
maximum order \(2^{28}+35990202=304425658\), attained
by a legal projective choice on 8,192 positions. Require
the fast reader to recover that value. Generate the
submask support explicitly. Check all physical address
pairs and their J distances by small modular powers,
the number of positions and the loss of the high order
if just one member of the support is omitted.

## Exact order in polynomial work

For each positive odd D choose \(s\in\{1,-1\}\) so
\(sD=1+4y\) with integral y. Then
\[
 (D^2-1)/8=y+2y^2,\qquad
 J(D)=(D^{2^e}-1)/2^{e+2}.
\]
The first map from y is a dyadic isometry by its odd
difference quotient. Successive squarings preserve the
isometry after division by the extra two since the
preceding squares are one modulo eight. Consequently
\[
 V=\operatorname{ord}_{z=1}\sum_i w_i z^{J(D_i)}
  =\operatorname{ord}_{z=1}\sum_i w_i z^{y_i}.
\]
For a direct argument, at any precision a dyadic isometry
maps bit t to itself plus a binary function of earlier
bits. The kth Hasse coefficient of a monomial is the
product of the exponent bits selected by k. Substitution
therefore adds only terms of lower Hasse index, preserving
the first nonzero coefficient. For signed exponents reduce
modulo \(2^B\), since \(z^{2^B}=1\bmod(1+z)^{2^B}\).
Choose B large enough that all y values are distinct in
that ring. This is possible because \(|y_i|\le(D_i+1)/4\)
and the original D are distinct and positive.

Use the raw addressing \(D_g=A+6\lfloor g/2\rfloor+1+
4(g\bmod2)\). For cyclic start h and raw length R,
split the requested half-open interval of local positions
at the wrap \(g=h+i\bmod R\), then by \(i=4j+l\),
\(0\le l<4\). This gives at most eight pieces. On each
piece the D values are \(D_*+12j\), so the signed
coordinate is \(c+aj\) with \(a=\pm3\). The valid j
form a half-open interval \([L,U)\). In the projective
mask put
\[
   w_{4j+l}=f\left(E_l\prod_t P_{t,j_t}\right)
\]
for four independent field basis elements \(E_l\), the
two weights in each projective pair \(P_t\), and a common
binary linear form f.

Process the low digits of j first. A state records the
piece, signed carry C and the two borrows from computing
\(j-L\) and \(j-U\). Start with carry and borrows zero
and amplitude \(E_l\) at each piece. For a proposed
input bit x at t compute
\[
   u=c_t+ax+C,\qquad y_t=u\bmod2,\qquad C'=\lfloor u/2\rfloor .
\]
The next lower-bound borrow, for example, is
\([x<L_t+\mathrm{borrow}]\). After the last weighted
bit use only x zero and factor one. The carry stays in
\([-3,3]\), and there are at most \(8\cdot7\cdot4\)
states at a digit. Allow enough digits to complete the
two comparisons as well as the signed addresses. At
the end accept lower borrow zero and upper borrow one.

For one Hasse digit zero, sum both x branches after
multiplying each amplitude by \(P_{t,x}\). For a Hasse
digit one, keep only the branches with \(y_t=1\).
These are two binary-linear transitions. Upon summing
the accepted final states and applying f, Lucas' theorem
gives the Hasse coefficient exactly.

The lowest successful Hasse index can be read in one
forward pass despite processing the digits in order
from least to most significant. At each digit take
all retained indices first with the new high bit zero,
then with the bit one. Within each half preserve the
previous increasing order. Keep a candidate vector
exactly when it increases the binary span of its
predecessors. Retain its original index and vector.
Any dropped vector is a sum of earlier ones. Every
future high-bit continuation sends this sum to the
corresponding sum on strictly earlier indices by
linearity. Thus a dropped index can never be first
with a nonzero output. Inducting over the bits proves
the rule, including when every output is zero.

For S states and a degree-b field, at most \(Sb\) vectors
survive each step. Even dense binary matrices and ordinary
elimination give work \(O(B(Sb)^3)\) and storage
\(O((Sb)^2)\) in bits for \(B\) digits, plus indices
and the field arithmetic. The checker uses packed binary
vectors and a multiplication table at b equal to seven.
The order calculation does not visit each physical D.

## Sharp maximum for every binary mask

For \(A=2468413344\), \(R=147862208\), the maximum
of V over **all nonempty binary supports** is
\[
                  \boxed{304425658=2^{28}+35990202}.
\]
There is a unique maximizing support. The allowed
projective masks attain it.

Indeed \(V\ge2^{28}\) requires even multiplicity at
every address y modulo \(2^{28}\). Two y values of
the same sign differ by less than \(2^{27}\).
Opposite signs differ in absolute value by
\((D+D')/4\), between 1,234,206,672 and 1,455,999,984.
The only multiple of \(2^{28}\) in this range is
\(5\cdot2^{28}\). Each occupied position must have its
unique partner with \(D+D'=5\cdot2^{30}\). Since the
sum is two modulo six, both bases must be one modulo
six. In the original unrotated order these are exactly
lanes zero and two. Their y values are
\[
      A/4+3j,\qquad -A/4-2-3k .
\]
The pair condition gives \(j+k=r=35990202\), with all
\(0\le j\le r\) available since \(r<R/4\). Thus for
a nonempty set I of selected j, up to a Laurent monomial
the mask is
\[
      (1+z^{5\cdot2^{28}})\sum_{j\in I}z^{3j}.
\]
The first factor has order \(2^{28}\). Substitution of
\(z^3\) preserves order at one, and the polynomial
\(\sum_{j\in I} z^j\) has degree at most r. Order r
requires this polynomial to be exactly \((1+z)^r\).
Thus I consists of all binary submasks of r and is
closed under \(j\mapsto r-j\). Choose the projective
pair \((1,1)\) wherever r has a set bit and \((1,0)\)
elsewhere. The projection onto the sum of coordinates
zero and two selects just the two required lanes.
There are \(2^{12}\) pairs and 8,192 positions.
The maximum applies also to supports from cropped or
rotated weights since they are subsets of the full list.

## Replay and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_tensor_order.py
~~~

The [reader](gfn_theta_tensor_order.py) matched the full
vector calculation on all 96 scaled masks and all 288
direct Pascal checks. Four masks vanished. Omitting the
sign, reindexing a child, and testing field amplitudes
before projection gave 30, 31 and 47 failures respectively.

On the physical inputs an independent calculation used
only \(j\bmod1024\) and the two arm bits. For each residue
the high tensor digits have a contiguous range. Their
weighted prefix sums follow by splitting at each one bit
of the endpoint and multiplying the free lower sums
\(\prod(P_{t,0}+P_{t,1})\). Direct modular powers provide
the J addresses. The resulting 1,024 Hasse terms matched
all seven checks, including the two complete truncation
zeros. Unit weights gave order 48. The first lane of
the \(2^{27}\)-position prefix gave \(2^{25}-1\), also
proved directly since the unsigned mask on that lane
is a geometric series of odd step and length \(2^{25}\).
The empty projection was detected. The four fixed draws
gave orders 0, 2, 1 and 4, requiring at most 44 states,
308 surviving vectors and .137 CPU seconds per order.
The last check recovered the sharp maximum with 20 states
and 16 vectors. All 4,096 direct pairs had the required
address difference modulo \(2^{29}\). Omitting the first
member lowered the order to zero.

The main and extremal runs together used .59 Apple M4
CPU seconds, .68 elapsed seconds and peak RSS 18,366,464
bytes. All controls were offline with no target labels.
Separate proof review checked that every discarded state
vector remains a sum of earlier ones under a common high
continuation and that the two possible signs give exactly
the paired lanes at the extremum. The maximum removes
at most
\[
 3\cdot2^{100663298}-40+304425658\cdot2^{201326616}
\]
positions from the [guarded cyclic span](gfn_theta_interval_sum.md#checks-and-cost)
of length \(2^{333192840}\). The early coefficient
calculation leaves the fixed ordinary scalar open.
Credit zero campaign savings, 1.0000×, against the
[conditional conventional cost](gfn_wave_prefix_law.md)
of 112,729.032848 T4-years including independent replay.
The next test is to compute higher Hasse data of the
actual powered mask before combining it with the two
square factors. The isometry argument controls the
first nonzero term only.
