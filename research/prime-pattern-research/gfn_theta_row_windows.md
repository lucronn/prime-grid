# One progression for each full-row question

## Protocol before computation · December 21, 2026

Use the [verified 40-bit information set](gfn_theta_row.md)
with the same pooled lower mean, \(T\le1.2\), signed gates,
square and execution debits, and
\(\sum u_i^2\le.002T\) on the x-row prime means. Ask the
disjoint row groups of size h, 512, 256 through 1 and one
implicit row. Give an odd group a binary descent and give
the retained row eleven survivor questions. The budget is
22 replies, one nomination and one proof with independent
replay. A row means one of the **ordered prime ranks**,
without assuming equal gaps between prime values.

* Try any placement of disjoint cyclic interval groups,
  with each group at most its decision-tree capacity.
  Independent terminal marks occupy one live cell per row
  on 580 consecutive rows at probability .002 each.
  Mix the starting point uniformly for an upper witness.
  Predict that the no-mark term and just the two largest
  groups' exact pair losses force success below .50, even
  with flawless execution. Check the same argument for
  arbitrary short groups and compare a literal interval
  layout with exact probabilities. This addresses the
  specified disjoint descent only.
* Add a single empty row, using the prime 2,767. Try one
  common affine permutation, starting offset uniform and
  slope uniform up to sign. Check whether powers of two
  suffice for the slopes. Preserve the final implicit
  row, even if the row is empty. Use a separate bound on
  the quadratic exponential error at each union size.
  Predict a .99 floor above .500087571661 at h equal to
  921. Check 920 and 1,024. Try to reduce the allowed
  strides using the sum of squared Fourier coefficients
  of a subset and include any resulting lost efficiency.
* Enumerate exact probabilities, paired row frequencies
  and preimages on small prime circles. Include an omitted
  slope control, two nearby marks, the empty row and a
  failure at composite modulus. Use exact rational
  inequalities or guard numerical floors. No new prime
  labels, accelerator or cloud runs. Target a subsecond
  M4 check. No measured time credit without the aggregate
  evaluator.

## Refinements before exact certification

The initial binary64 calculation gives an interval
counterexample at .489021 and an affine .99 floor near
.50009670 at h = 920, also checking 919. Two has order
461, leaving three classes up to sign. Using any 41
slopes distinct up to sign appears sufficient for h = 1,024.
Use reciprocals of 1 through 41 for a union of at most 41
cyclic intervals per question. Test the first four powers of two,
restricted slopes, 40 versus 41, and the full signed cover
by the three cosets. Compare exact and direct small union
averages, including a restriction with large variance.

Now add a positive test on a single contiguous arc. Allow
a stronger concentration assumption \(u_i\le c\) at
\(c=2030\cdot1.2/5394290\) or .0005. Bound each union
mass by the two endpoint inequalities from this cap.
Try a random cyclic offset at h equal to 1,024. Check
the smallest h with a certificate for each cap and the
largest passing cap to a millionth at h = 1,024. For
an alternate concentration law charge the variance of
the prefix discrepancies around their overall mean,
including the number of endpoints in a union. Require
a passing explicit threshold and a failing control.

## Additional single-arc geometric control

For h = 1,024 try a gap of 359 ranks on either side
of the chosen half blocks, placing the second
1,024 rows exactly opposite the first 1,024. Every
individual probe remains one arc. Compare to adjacent
halves using only \(\sum u_i^2\le cT\). Sum the squared
Fourier coefficients of random unions conditional on
the first block bit, charging a smaller exponential
remainder when that bit is one. The first harmonic
of the whole selection cancels for opposite blocks.
Bound harmonic one and two directly, the rest by
shorter arc lengths and geometric sums. Test .00046,
.00048 and .0005, and the largest passing millionth.
Verify exact Walsh-union squares on a scaled circle.

A binary64 pilot gave thresholds near .0004778 and
.0004980. The dominant first harmonic nearly meets .0005.
Split that harmonic also on the second block flag using
the exact equality \(|A+B|^2=|B|^2\), where A and B
are the first 1,024 and next 512 transforms on opposite
arcs. Require the .0005 comparison to pass on this
sharper split. Keep the one-flag results visible.

## Regularizing the y descent after the first check

Median survivor counts can be obtained as intervals of
the full y list including screened zeros. Probe the physically
shorter part when splitting at the median survivor count.
Predict eleven queries and at most 2,765 visits on any
row with at most 2,030 survivors. Test every surviving
subset on ten positions and every mark subset within it.
Require an example where fixing the side by survivor count
alone exceeds the physical length bound. Check the budget
also when the final implicit row is the dummy.

## Regular masks on both axes

The [full board](gfn_theta_row_audit.md) has \(n=2766\)
x rows and the same number of y columns. Each x row has
1,862 to 2,030 survivors at the 40-bit cut, with ordinary
bit zero at all screened cells. Index x by increasing prime
rank, and y by increasing integer coprime to six. A
progression in x ranks does not imply an equally spaced
progression of prime values.

Keep the disjoint groups \(h,512,256,\ldots,2,1,1\)
from the [row policy](gfn_theta_row.md). The final singleton
is implicit. Until the first odd reply each question covers
the full y interval. Within an odd group, binary descent
selects an odd row. Stop with failure if the implicit fallback
lands on a dummy. A descent within an odd group cannot retain
a dummy all the way to the end. Every x question is a
subinterval in the specified row order, and costs at most
eleven replies in total across this stage.

On the selected row split the remaining physical y interval
at the median of the *live count*. Place the cut immediately
after live cell \(\lfloor m/2\rfloor\) for m remaining survivors.
Both parts have at most \(\lceil m/2\rceil\) survivors.
Ask for the **physically shorter** interval, including all
known zeros. If its reply is odd, retain it. Otherwise
take the other side. Stop as soon as a single survivor
remains. This needs at most eleven more replies. For
physical length w and shorter length a, the two possible
visit bounds are \(2a-1,w-1\), by induction, both at
most \(w-1\). The total charge is at most
\[
              22\text{ replies}, \qquad
              (h+1023)n+n-1\text{ visits}.
\]
This uses at most 736 more y visits than specifying
arbitrary y masks. Every y question now consists of
intervals in the two fixed classes one and five modulo six.

## Probability calculation

Take the same signed gate, independent terminal and
square-lift assumptions as in the [40-bit analysis](gfn_theta_row_mass.md).
Let \(u_i\) be the prime mean on row i and
\[
 t=5394290\cdot40\cdot1.781072417990197\rho/333192839
       \le T=\sum_i u_i\le1.2 .
\]
Use an independent-cell comparison first. The event
that every block, including the implicit row, has even
parity has indicator equal to the average sign on all
unions of the twelve blocks. Represent a uniform union by
twelve independent fair bits. Its size K is a uniform
integer in \([0,1023]\) plus a fair bit plus h times
another fair bit. Charge every all-even event as failure
for the lower bounds. For cell means below one half the
sign expectation on a union of mass Z is at most
\(e^{-2Z}\) by multiplying \(1-2\pi_{ij}\). Each positive
scheme below implies this bound on individual means.

Use the [whole-event debit](gfn_theta_reply_audit.md#cost-of-changing-the-gate-law)
with \(U=1/131070\), the square union bound, execution
and bounded sampling. Subtract in total
\[
 B=.0040042001+\frac{5394290}{2^{23}131071}
     +\frac{2(1.2)^2}{131069}
     +\frac{2767\cdot1383}{2^{128}}+10^{-34}.
\]
A single 128-bit draw selects a uniform shape and rotation
by rejecting beyond the last complete multiple, with
abort charged in B. The last term is a numerical guard
for the 60-digit calculation. No prime-rate assumption is
inferred from the number of early divisor hits.

For a uniform rotation of a k-set on a circle of size p,
the mean of Z is \(\mu=kT/p\). Taylor expansion at the
mean gives
\[
 E[e^{-2Z}]\le e^{-2kt/p}+C(kt/p)\operatorname{Var}Z,\qquad
 C(z)=\frac{1-(1+2z)e^{-2z}}{z^2},\quad C(0)=2.
\]
The remainder divided by \((Z-\mu)^2\) is
\(\int_0^1 4(1-v)e^{-2((1-v)\mu+vZ)}\,dv\).
Nonnegativity makes the displayed bound valid at every k.

## A single progression at the original concentration

Assume \(\sum_i u_i^2\le.002T\), so every row mean is
at most \(\sqrt{.002\cdot1.2}<1/2\). Add a zero row
to reach the prime \(p=2767\). Use consecutive blocks
in the order \(i\mapsto b+ai\bmod p\) with a uniform
offset b and slope a chosen uniformly from any d nonzero
residues distinct up to sign. Skip the dummy in forming
the actual masks. The physical x probe is one modular
progression with at most this one known hole.

For a fixed union of k positions, the rotation variance
is nonnegative and identical for slopes a and \(-a\).
Indeed the second moment sums all row autocorrelations
over ordered pairs of positions, and a sign change swaps
the two orders. Averaged over every nonzero slope, the
first two moments are those of a uniform k-subset by
pairwise uniformity over the prime field. Hence
\[
 \operatorname{Var} Z\le
 \frac{1383}{d}\frac{k(p-k)}{p(p-1)}
           \left(.002\cdot1.2-\frac{1.2^2}{p}\right).
\]
The factor comes from summing nonnegative contributions
over just the chosen sign classes. The parenthesis uses
the increasing function \(.002T-T^2/p\) up to 1.2.
Insert this expression in the preceding Taylor bound on
each of the 4,096 unions before averaging. The net floors
below deduct B and round down.

| Slopes | h | Nominal | .99 | Visits with y intervals |
| ---: | ---: | ---: | ---: | ---: |
| 1,383 | 920 | .503116905948 | .500096702198 | 5,377,103 |
| 461 | 927 | .503229249248 | .500206075832 | 5,396,465 |
| 41 | 1,022 | .503176603147 | .500109971187 | 5,659,235 |

The powers of two modulo p have order 461. Multiplying
them by 1, 3 and 5 gives the three cosets covering all
sign classes. Powers of two alone give the second row.
For the third row take the inverses of 1 through 41.
With \(a=c^{-1}\bmod p\) a consecutive block of this
order consists of x ranks whose products by c lie in a
prescribed cyclic interval. Moving one physical rank
advances by c, so there are at most c cyclic runs
(the number of entries into the interval is at most c).
Deleting the dummy from the underlying circle cannot
increase this count. Alternatively take slopes 1 through
41 directly, giving at most 17 unwrapped arithmetic
segments per probe by the maximum span \(1023\cdot41\).
At full h the 40-slope bound reaches only .500029504021
at .99 and the 41-slope bound .500357823598. Four
dyadic slopes alone give only .378879580223 under the
same inequality. With all classes, h = 919 gives
.499966174663 and h = 921 gives .500227122310. These
are limits of this certificate.

## An obstruction for disjoint single arcs

At \(\sum u_i^2\le.002T\) a universal single-arc claim
fails even if the twelve disjoint arcs may be placed
anywhere, in any order, or shortened within their
respective capacities. There is no dummy here. Assign
one live cell in each of m = 580 consecutive rows
independent mark probability \(v=.002\), with zero
elsewhere, giving \(T=1.16\). Hide the start by averaging
over all n rotations. Fix the policy's random seed and
its disjoint blocks on the all-even transcript, with
the fallback restricted to its implicit singleton.
If their total size is s, Jensen gives a no-mark
probability inside the selection of at least
\((1-v)^{ms/n}\).

Two marks in just one paid block and none elsewhere
in the selection also force failure. The mean number
of unordered pairs of heavy rows in an arc of length b is
\[
             A(b)=\frac1n\sum_{j=1}^{\min(b,m)-1}(b-j)(m-j).
\]
Indeed these two intervals cannot span the circle, and
each within-block distance j gives \(m-j\) possible
overlap starts. Use only the first two paid blocks.
The disjoint losses give the miss lower bound
\[
   (1-v)^{ms/n}
      +v^2(1-v)^{m-2}\left(A(b_1)+A(b_2)\right).
\]
Increasing a block length by one decreases the first
term by at least .00017768, and increases the pair term
by at most .00007634. Thus the bound is weakest at
\(s=2048,\ b_1=1024,\ b_2=512\). Success is below
**.489020615567** even before execution losses. Averaging
over seeds proves that some fixed starting point defeats
the policy. This is an independent terminal example.
It persists under one additional signed column by
rescaling the enabled terminal probabilities and
adding the small whole-event and square allowances.
This argument assumes disjoint zero-transcript groups
and the specified row descent. Overlapping questions
would require a different analysis.

Literal adjacent and antipodal layouts gave respective
average successes .421177796813 and .434509771379 on
this example, calculated by multiplying the exact even
probabilities of each group at every rotation. In this
example each heavy row has only one possible prime,
so an even fallback row cannot accidentally return a hit.

## Single-arc designs under stronger concentration

Use h = 1,024 unless otherwise stated and a uniform
offset modulo n. The **adjacent** layout uses consecutive
groups. In the **opposite** layout start the subsequent
1,024 ranks exactly 1,383 after the first group starts.
Each gap has length 359. Every individual first-stage
probe and its descendants are one cyclic arc, hence at
most two ordinary intervals. Each of the following
assumptions can be used separately.

### Pointwise cap

If \(u_i\le c\), then for any union of size k the
quantity \(kc-Z\) is between zero and \(\Delta=nc-T\)
and has mean \(k\Delta/n\). The secant bound for the
exponential gives
\[
 E e^{-2Z}\le e^{-2ck}\left(1+\frac{k}{n}(e^{2(nc-t)}-1)\right).
\]
This works in either layout. The right side decreases
with k in the tested cap range because the linear slope
inside parentheses is below \(2c\), and increases with
c by differentiation. Average over K and deduct B.

| Cap | h | Nominal | .99 | Visits with y intervals |
| --- | ---: | ---: | ---: | ---: |
| \(2030\cdot1.2/5394290\) | 931 | .503588000561 | .500178447674 | 5,407,529 |
| .0005 | 991 | .504125169892 | .500146564581 | 5,573,489 |

The first cap follows from a per-cell limit \(1.2/M\)
on M = 5,394,290 survivors. The preceding h values
give .500048471832 and .500019503967 at .99. At full
h the largest passing caps at millionth resolution
are .000532 and .000517 at the two densities.

### Prefix discrepancy

For the adjacent layout let \(U_i\) be the cumulative
sum before position i of \(u_j-T/n\), centered to have
mean zero over all n cyclic positions. Suppose its
root mean square D is at most .022. This alone implies
all \(u_i<1/2\). If a row reached one half, the 256
disjoint pairs \(U_{i+1+j},U_{i-j}\) for
\(j=0,\ldots,255\) would have differences at least
\(1/2-512\cdot1.2/n\), since the other means are
nonnegative. Their squared sum exceeds \(nD^2\).

Write the mass discrepancy of each block as the
difference of two prefix values. Averaging the square
of the union discrepancy over the fair bits gives
one quarter of the squared discrepancy of the whole
selection plus one quarter of the sum of the twelve
squared block discrepancies. Each term averages over
offsets to at most \(4D^2\). Charging \(26D^2\) for
the exponential remainder gives **.504010192399 /
.501014330606**, without a separate row-mean cap.

### A quadratic law and placement of the second half

Take just \(\sum_i u_i^2\le cT\) with \(c=.0005\).
Use the unnormalized discrete Fourier transform on the
n-cycle. For a fixed union I, averaging over the offset
gives the variance
\[
 n^{-2}\sum_{r\ne0}
     |\widehat u(r)|^2|\widehat{1_I}(r)|^2 .
\]
After weighting by \(C(kt/n)\) and averaging over
unions, the total exponential error is bounded by
\[
  (ct-t^2/n)\ \max_{r\ne0}
   \frac1n E\left[C(Kt/n)|\widehat{1_I}(r)|^2\right]
\]
by Parseval and the decreasing spread bound for
\(T\ge t\). Use frequencies \(1\le r\le n/2\)
by conjugacy. Put
\[
 D_b=\left(\frac{\sin(\pi rb/n)}{\sin(\pi r/n)}\right)^2,
 \quad H=\sum_{\text{blocks}}D_b,
 \quad C_b=C(bt/n).
\]
Let W be the squared transform of all selected rows.
It equals \(D_{2048}\) for adjacent halves, and zero
at odd r or \(4D_{1024}\) at even r for opposite halves.
Given the first block bit j the mean squared transform
of a random union is \((H+2jW)/4\). To see this,
the first half A and remaining half R have equal
transform magnitude, so \(|2A+R|^2=|A|^2+2|A+R|^2\).
The other independent bits add their variances. Thus the
spectral factor at r is at most
\[
           \frac{(2+C_{1024})H+2C_{1024}W}{8n}.
\]
At .99 its maximum bound is 182.132265 for adjacent
halves and 138.979555 for opposite halves. These
one-bit tests certify c up to .000477 and .000497
respectively at millionth resolution. The latter
comes just short at c equal to .0005.

For harmonic one with opposite halves, also condition
on the second bit. A is the first 1,024-row transform
and B' the next 512-row transform. The last 512 rows
have transform \(-A-B'\) with squared magnitude
\(D_{512}\). Thus \(|A+B'|^2=D_{512}\) and
\(|A-B'|^2=2D_{1024}+D_{512}\). With
\(Q=H-D_{1024}\) the conditional mean square is
\(Q/4\) for equal bits and \((Q+2D_{1024})/4\)
otherwise. Weighting by the smallest possible union
size in each case gives the bound
\[
 \frac{(2+C_{1536})Q+(C_{512}+C_{1024})(Q+2D_{1024})}
      {16n}.
\]
This lowers the harmonic-one ceiling to 119.325189 at
.99. Harmonic two and all higher harmonics give at most
92.576764 and 73.282533 by the first-bit test. For the
first two harmonics the [checker](gfn_theta_row_windows.py)
reduces the numerator argument by reflection, uses
\(3.14159<\pi<3.14160\), and bounds sine above through
degree 13 and below through degree three. For the tail
use \(\sin(3\pi/n)\) as denominator floor, and bound
each magnitude by both b and the reciprocal floor.

The resulting nominal / .99 success floors at \(c=.0005\)
are **.505210638837 / .501720076927**. At millionth
resolution the two-bit bound reaches .000537 and
.000511. These statements use an unverified concentration
condition on the underlying prime means. No density
assumption has been validated by the mask construction.

## Checks and resource comparison

The checker enumerated all unordered pairs and sign
classes at prime moduli 7, 13 and 17, including the
empty rank. The exact variance matched sampling without
replacement. Keeping only a single slope increased the
variance on clustered marks. At composite modulus 15
slope three repeats after five terms. Small adjacent and
opposite layouts at n equal to 14 matched every conditional
squared transform and the exact even probability of an
eight-cell example was .16660480314240.

All 59,048 choices of a nonempty survivor set and a
mark subset on ten columns satisfied the physical length
and reply bounds. Fixing the queried side by survivor
count alone exceeded the physical length bound in 3,952
cases. The block budget check includes the implicit
singleton and empty-row fallback.

At the [existing slower allowance](gfn_theta_row.md#reproduction-and-end-to-end-requirement)
including census, setup, retries, deterministic proof
and independent replay, the 920-row opening requires
\(S+22Q+5377103V\le26074727.385\) seconds. This allows
1,185,214.881 seconds per entirely fixed reply, or
4.849214 seconds per visit at purely marginal cost.
It saves 2,030 visits, .03774% or 1.00038× versus
the trimmed random-row policy at the same .99 target,
and 29.7180% or 1.42284× versus the older 23-reply
policy. Keeping arbitrary survivor masks for y would
save 736 further visits. The full opposite-arc policy
permits 4.602965 seconds per visit at 5,664,767 visits.

These are mask budgets. With no priced coefficient
reader, campaign savings are zero, 1.0000× against
the [matched shift-44 projection](gfn_rectangle.md#matched-cost-results)
of 124,636.58 T4-years. No training, new prime labels,
GPU or cloud use. A direct next test is an exact sum
on contiguous prime ranks and the two regular y classes,
including endpoint, prime-gap and wrap corrections.
An independent replay of the geometry remains pending.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row_windows.py
~~~

The final M4 replay used .26 CPU / .28 elapsed seconds
and 20,250,624 bytes peak RSS. Three checker runs plus
one fixed-size price cross-check used .81 CPU / .89
elapsed seconds, peak 20,627,456 bytes. This excludes
the preliminary short binary64 planning calculations.
