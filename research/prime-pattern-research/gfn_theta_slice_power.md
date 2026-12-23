# An obstruction for actual sums of balanced subrectangles

## Protocol before counting · December 21, 2026

Use the [shift-44 integer powers](gfn_theta_rectangle_power.md),
the [independent refinement](gfn_theta_rectangle_power_audit.md)
and the [balanced second and third arms](gfn_theta_balanced.md).
The earlier witnesses are per cell. A proposed exact reader
may instead use a low binary Newton degree in the common
multiplier K for each entire arm. Try to rule out this
description on a positive fraction of the actual balanced
arm distribution, conditional on **one** physical positive.
Allow cancellations at all other entries.

* At strides \(2^a,\ 1\le a\le34\), find the shortest
  prefixes of \(2^{44}\pm j2^a\) giving two distinct
  lifts in every class for 167772161. Use actual axes to
  count out-of-width cells in the worst prefix in each
  direction. Predict some \(a\ge19\) with only one
  forbidden corner per direction. For each physical position
  choose an inward direction so a changed entry survives
  outside that corner. Require a lower bound of .12 for
  the fraction of balanced square arms with **all** products
  still in the original width at that K and whose ordinary
  sum actually changes. Try to tighten using the additional
  case where a single edge of the rectangle can be removed.
* Independently reproduce the stride-34 cover over physical
  positions using direct modular powers and a different
  traversal from the previous audit. Require a matching
  simple-strike certificate for every product. Determine
  whether a stronger **whole sum** claim holds if the
  alternative K may increase or decrease all products
  slightly outside the original width. Keep the dependence
  of the witness on the chosen physical positive explicit.
* Test the restricted parity inequality on all small
  matrices with a distinguished changed position and a
  forbidden corner through a 4 by 4 panel. Include a
  control showing that the unconditioned full-slice
  constant need not hold on a constrained slice, a
  counterexample to requiring one particular aggregate to
  change, and all 2,766 restricted-axis support weights.
  Price only established campaign savings. No physical
  labels or GPU work. Budget three M4 CPU seconds.

### Enlarging the stride after the single-corner test

Stride 19 succeeds using a single uniform full prefix.
The two axes have very unequal edge spacing. At stride
23 a negative step of up to 112 can exclude just the
first row and a positive step of up to 40 just the last
column. At boundary positions allow the other axis to
be excluded, reducing these limits. For each cell look
for a simple strike on **any** permitted offset, over
the 44 early primes. Check strides 23 and 24. Fall
back to 22 if 23 fails. Use interval endpoints computed
by integer division. Require full coverage for the
stronger probability conclusion. Count failures at
the next stride, without extrapolating any unknown
parities from the absence of a witness.

## From a single changed cell to many changed sums

Let \(K_0=2^{44}\), \(L=2^{22}\), and
\(O_{xy}(K)=\tau(1+(Kxy)^L)/2\bmod2\). The two
[physical axes](gfn_rectangle.md#census-and-proof) each
have 2,766 entries. Define the permitted interval of
base values by
\[
      K_0 D_{\min}\le Kxy\le K_0 D_{\max}
\]
using the original extreme products. The same K must
be used throughout the query. Consider all Cartesian
queries with exactly 1,383 rows and 1,383 columns, as
in the second and third [balanced arms](gfn_theta_balanced.md).
This is their distribution when generated before
receipt of any replies. It need not be the conditional
distribution after observing the first answer.

**If at least one physical entry is positive**, there
is a single \(K\ne K_0\) congruent to \(K_0\bmod2^{23}\)
such that for at least **.12490960043687** of all
these queries both of the following hold.

* Every included product stays in the permitted width
  at both multipliers.
* The xor of the ordinary bits on the query changes.

The finite witness below selects K after fixing a
positive entry, before drawing the query. All other
changes may be adversarial. The conclusion implies
binary Newton degree at least \(2^{23}\) in K, or
\(2^{22}\) in K/2, on the respective sets of valid
even multipliers for those queries. Indeed Lucas'
theorem makes every term \(\binom{K}{j}\bmod2\) with
\(j<2^{23}\) depend just on the lowest 23 bits.
This is a limit on a family of interpolation formulas.
An evaluator using only the fixed \(K_0\) need not
represent this family.

### Removing a boundary line

Write \(n=2m=2766\). For a uniform m-subset on either
\(2m\) or \(2m-1\) positions, every nonzero vector has
odd intersection probability at least
\(b=(m-1)/(2m-1)=1382/2765\). The even-length result
is the [balanced character calculation](gfn_theta_balanced.md#half-subsets-and-detection).
For the shorter population condition a uniform m-subset
of \(2m\) to exclude its last coordinate. The sign bias
on k of the other coordinates is \(C_k+C_{k+1}\),
where \(C_j\) is the unrestricted bias. This follows by
multiplying by one plus the sign of the last coordinate.
One of the two terms vanishes by parity and the other
is at most \(1/(2m-1)\) for \(k\ge1\). In particular
the all-ones vector still gives an odd intersection.
A forced **inclusion** instead can give parity zero
with certainty on the vector supported off that
coordinate.

The witness makes the chosen positive bit zero at K
while removing just one designated boundary row or
column suffices for the width condition. That line
does not contain the chosen bit. The arm avoids the
line with probability one half. Conditional on doing
so, the difference matrix on the other positions is
nonzero, and the two uniform subsets are independent.
Apply the character bound first to one nonzero row
and then to the nonzero row-parity vector. The
unconditional fraction is at least \(b^2/2\). This
proof allows cancellations on all other cells. For
example two changes in the same row and both selected
columns cancel on a particular arm.

### Edge witnesses at stride 23

For either sorted axis Z, put \(u=2^{44-a}\). At
\(K=2^a(u+j)\) one can drop its largest coordinate
for \(1\le j\le\lfloor u(Z_{\max}-Z_{\rm prev})/Z_{\rm prev}\rfloor\).
At \(K=2^a(u-j)\) drop its smallest for
\(1\le j\le\lfloor u(Z_{\rm next}-Z_{\min})/Z_{\rm next}\rfloor\).
At exponent 23 the plus and minus limits are 18 and
112 on x, 40 and 43 on y. There are 213 choices
counting the boundary line. A position may use only
choices for which it is retained.

For each early prime p, group y by \(y^L\bmod p\)
and separately by \(y^L\bmod p^2\). In each x row
select the permitted positions with residue
\(-(Kx)^{-L}\bmod p\), subtract all matches modulo
\(p^2\), and remove the remaining simple strikes from
the uncovered set. This leaves a proved zero by the
[ordinary-power Pell bound](gfn_theta_rectangle_power.md#finite-zeros-on-genuine-powers)
because K is even. Simple strikes at a single selected
K force the entire statement about the difference
matrix, even though the search for witnesses covered
all positions using different K.

After each successive prime the counts still lacking
a witness were

~~~text
191687 29882 7163 2452 896 305 171 92 53 29 15 8 4 4
2 2 2 2 2 1 1 1 1 1 1 1 1 0
~~~

At exponent 24 the **first row alone** left six
positions after all 44 primes. At \((409237,98299)\)
direct powering confirmed the lack of a qualifying
simple strike. The adverse check stopped on that row.
The absence of a witness here gives no primality or
parity label. Earlier the uniform two-lift test using
only \(p=167772161\) gave prefixes of 254 and 222
at exponent 19, excluding only the respective corners.
At 20 the positive prefix of 313 already puts two
positions in two rows out of bounds. The largest
single-corner exponent in that test was 19.

## Independent stride-34 and endpoint checks

For the [individual stride-34 audit](gfn_theta_rectangle_power_audit.md)
first group each axis by its 40 possible power
residues at 167772161. For each pair of classes use
the nearest permitted multiplier in each direction
to cover two end intervals of the product range.
There were zero double hits at the selected witnesses.
The uncovered middle intervals left 130,706 products.
For all further primes evaluate \(D^L\bmod p\) on
the remaining products directly and check every
used lift by powering \(DK\bmod p^2\) to L. The
counts 20,832, 4,887, 1,433, 421, 187, 80, 33, 13,
5, 3, 3, 1 and 0 reproduce the earlier result.
If the *other* products may go outside the original
width at the comparison K, the same nonzero-matrix
argument gives the larger fraction
\(b^2=.24981920087374\ldots\) at stride \(2^{34}\).
The original degree claim for individual entries
remains within the original width.

An independent reversed join confirmed exactly one
[endpoint hit](gfn_theta_endpoint.md#a-physical-unmatched-interior-on-both-boards)
for \(q=35184414031873>2^{45}\). The occurrence
\((423949,100099)\) passes the 32-bit prime census,
and direct powering modulo its square gives
\(N/q\equiv13618185670562\bmod q\). The minus-one
order certificate at base five and the nonsquare
cofactor modulo three also pass. This is one proved
composite outside the earlier frozen information set.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_slice_power.py
~~~

The [checker](gfn_theta_slice_power.py) verified all
weights on both physical axis lengths. It exhausted
the nonempty differences above the forbidden row for
sides two through four and every nonempty difference
in a 4 by 4 subpanel of the 6 by 6 grid. The latter
minimum is 32 out of 200 draws after conditioning.
The wrong half parity and a forced inclusion both
admit complete failures.

The run in parts, endpoint spacing inspection and extra
controls used 1.68 M4 CPU / 1.75 elapsed seconds, peak
RSS 24,756,224 bytes. No GPU or cloud work. The new
bound gives no aggregate answer at the target multiplier.
Credit 0% saved and 1.0000× against the [matched
projection](gfn_rectangle.md#matched-cost-results)
of 124,636.58 T4-years including proof and replay.

### Follow-up protocol for an actually requested second arm

Fix the orientation before the first reply. If the physical
total is odd, select the changed bit in a row of odd parity.
In the complementary half of the first axis require both
the target row-parity vector and the change in the selected
column to have odd intersection. Their common one should
preclude the exceptional all-ones xor even after one
boundary row is removed. Predict a conditional change
fraction greater than .1247 **given that the second arm
is requested**, unrestricted on the other multiplier's
parity. Verify the joint inequality on all pairs of
six-bit vectors before and after one forbidden index and
the full two-arm experiment on all odd targets and all
compatible changes inside a 2 by 3 support on a 6 by 6
board. Include a nonzero even support defeating the
same argument. Use a short run under .5 CPU seconds.

## Conditional on the actual first reply

Assume the physical matrix H has **odd** total. Work
in either orientation, and let r be its vector of row
parities. Choose a position \((i,j)\) with \(H_{ij}=1\)
and \(r_i=1\), which must exist. Let d be column j of
the difference matrix for its witness. In particular
\(d_i=r_i=1\). Write Z for the complement of the first
chosen half A. The second arm is requested exactly
when \(Z\cdot r=1\), with probability one half since
r has odd weight. Its question is on \(Z\times B\).

First require avoidance of the designated boundary line,
an event of unconditional probability one half. If a
row is forbidden restrict r and d to the remaining rows,
preserving their common one. For a forbidden column
both row vectors keep their original lengths and the
distinguished column is still allowed. Write \(C_v\)
for the corresponding full or shortened sign bias
at the support of v. Then
\[
 \Pr(Z\cdot r=Z\cdot d=1\mid\text{avoid the line})
    =\tfrac14(1-C_r-C_d+C_{r+d})
    \ \ge\ \tfrac14(1-3/2765).
\]
The xor \(r+d\) is zero at i and cannot be the all-ones
vector. Its bias is therefore at least \(-1/2765\),
including the zero-vector case. Both individual biases
are at most \(1/2765\). On the joint event the column
parity vector of the difference is nonzero at j.
The independent allowed B changes the sum with
probability at least \(1382/2765\). Divide by the
one-half probability of requesting the arm. Thus
at least **.12481921722382** of the actually requested
second questions change and stay in width under this
odd-total hypothesis. In the original coefficient
index \(t=K^L\), the two inputs share at least
\(23L=96468992\) low zero bits. The same Lucas
argument requires Newton degree at least
\(2^{96468992}\) in t on that domain. Rescaling the
index by a power of two changes this bound.

On an even target with two ones in a single column,
changing just those two entries can leave the second
response unchanged whenever it is requested. Indeed
both row indices then have equal inclusion in Z.
The extension relies on the odd total. All 4,148 small
joint-bias checks and 15,360 conditional mask cases
passed, with minimum 24 changes among 200 reached
pairs of halves in the small panel. An additional
.05 M4 CPU / .06 elapsed seconds, peak 21,233,664
bytes. The [second implementation](gfn_theta_slice_audit.md)
reproduced both the stride-23 cover and the six
first-row failures at stride 24 through 32 bits.

### Full check of the stronger stride

After the [independent implementation](gfn_theta_slice_audit.md#closing-the-169-gaps-at-stride-24)
reported a complete stride-24 cover, extend the original
edge test to the whole board. Require the same 169
uncovered entries at 32 bits and the same 403 certified
guards needed to cover them. Use grouped inverse powers
and direct Python modular checks instead of additive
quotients and split digits. Check every deep witness
against the width, eligibility, primality of the guard
and both modular orders of divisibility. This extra
audit has a three-second low-priority CPU allowance.

The extended run left **169** products at the 32-bit
cutoff, including the same six first-row failures.
For those 169, group the allowed multipliers by
\(-K^{-L}\bmod p\) and look up \(D^L\bmod p\).
Generate progression primes with an ordinary progression
sieve through \(2^{36}\), retaining the same minus-one
witness filter. Test the full base at every selected
lift by direct exponentiation modulo \(p^2\). After
403 additional guards the last prime was 54,911,827,969
and zero products remained. Thus the two independent
passes agree. The edge and conditional proofs also
apply with **stride \(2^{24}\)**, giving degrees at
least \(2^{24}\) in K, \(2^{23}\) in K/2 and
\(2^{100663296}\) in the raw coefficient index.
Only changed multipliers received these deeper tests.
The replay used 2.25 M4 CPU / 2.27 elapsed seconds,
peak 23,035,904 bytes. These guards all fall below
the [general 80-bit base cutoff](gfn_theta_unit.md#application-to-the-ordinary-bit).
