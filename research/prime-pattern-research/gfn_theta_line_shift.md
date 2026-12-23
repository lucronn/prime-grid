# Finite recurrences on the actual progression of bases

## Protocol before checking · December 21, 2026

Test the prefix parity \(P(h)\) on the [37-bit
line](gfn_theta_line.md), allowing an affine recurrence over
any field, unknown coefficients and arbitrary starting states.
Advancing one place changes D by exactly 150 and always
keeps the full power \(L=2^{22}\). Compare the 5,498,435
physical indices with 4,194,304 live ranks. Permit fitting
after seeing every label. Require the whole prefix function
to agree, then relax by omitting the implicit final singleton.

* Predict that any nonempty mark tape whose prefix has
  order r either ends its support before r or touches
  every complete r-block beginning at offsets 0, r, 2r
  and so on. Include noninvertible recurrences, arbitrary
  transient and subsequences. Prove the precise range
  this applies to. Test finite binary and ternary affine
  recurrences by enumeration, allowing constant and
  repeated outputs. Include an equality example and a
  failure if the transient alternative is dropped.
* Under the [fixed left-first concentration
  law](gfn_theta_line.md#what-the-modeled-probability-needs)
  cap the event that any mark occurs and a recurrence
  exists with order at most a third of the length. Use
  the first three disjoint blocks, an upper bound on
  first-block mass from the 23 groups, and full gate and
  square errors. Require strictly under .48 even granting
  free execution. Price the missing final prefix separately
  under a .01 singleton cap, then try to falsify this
  claim without that cap. At the nominal and .99 equal
  marginals, derive stronger length thresholds from
  the first r marked positions. Charge no false
  improvement from an order lower bound alone.
* Independently count ordinary marks at \(B=2+4i\)
  by circle representations and by half-divisors in
  the progression one modulo twice the exponent.
  Use 64 bases at exponent two and 24 at four, reserving
  seven at eight for transfer. Check equality on every
  index, including prime and composite cases. Use an
  exact finite binary linear-system check on prefixes.
  No fitted labels, target powers, GPU or cloud. Budget
  1.5 low-priority M4 CPU seconds.

### Stronger controls after the first run

The first experiment passed even for a one-state transient
in the transfer example. Extend the theorem to a periodic
affine state rule with d coordinates and p phases. Predict
that the ordinary differences have homogeneous order at
most \(p(d+1)-1\). Check exact matrices on two and three
phases, and seek a sharp example missed by dropping the
phase cost.

To obtain an unconditional restriction on the **actual**
raw span, use the first screening prime 167,772,161 alone.
Check all \(2^{18}\) consecutive inputs beginning at
index 1,024 for simple strikes. Predict every residue
class for each period up to 384 is struck, and some
missing class before period 1,024. Use binary folding
and a separate set check at the boundary. Require every
nonzero invertible autonomous generator with at most
384 states to fail, irrespective of sparsity. Include
the exact allowance for any transient. Reject on a
single unaccounted square strike or an incorrect fold.
No new prime information beyond the 37-bit screen.

## A support bound on the physical line

For \(0\le i<M\) put \(D_i=631914000005+150i\) and
\(N_i=1+(2^{40}D_i)^{2^{22}}\).
Take \(M=5498435\) and \(P(h)=\bigoplus_{0\le i<h}
O(N_i)\) through \(h=M\), with the [ordinary bit and
verified zeros](gfn_theta_line.md#one-list-of-qualifying-sizes).
Alternatively remove those zeros and take \(M=4194304\)
in live rank. Both sequences are finite and use only
the actual bases. Suppose the whole P sequence satisfies
an affine recurrence of order at most r over any field.
Use any two distinct encodings of zero and one. The
coefficients, field and initial values may depend on
the entire tape. Even a reader fitted after obtaining
every desired output is covered.

Take the ordinary first difference \(X_i=P(i+1)-P(i)\)
in that field. Its **support** is the mark tape. It
has a homogeneous recurrence on \(r\le i<M\).
Write d for the largest nonzero lag. When d is zero,
all marks precede r. Otherwise the state of d consecutive
entries starting at \(r-d\) advances by an invertible
companion matrix. Any zero state forces the entire
suffix starting at \(r-d\) to vanish, by propagation
in both directions. Thus either

* every mark is among the first r positions, or
* every interval of r consecutive positions contains
  a mark, since it contains a full d-state starting
  at or after \(r-d\).

This includes an arbitrary noninvertible transient
and remains true at any larger r. It is sharp on
the prefix sequence \(\lfloor i/r\rfloor\bmod2\),
whose entries complement after r steps. A constant
one after the initial zero gives a single first mark
and demonstrates the need for the transient case.

An autonomous deterministic generator with at most
r states obeys the same dichotomy. The preperiod m
and period p sum to at most r. If the cycle is
constant, all marks are transient. Otherwise every
r-window contains the differences of a full cycle.
A state count is different from a bit count.

For a d-coordinate affine state update and scalar
affine output in p fixed phases, augment the state
by a final constant one. Products for a full period
in all phases have a common characteristic polynomial
\(C(t)=(t-1)A(t)\), by \(\det(I-UV)=\det(I-VU)\)
under cyclic rotation. With E the one-step shift,
\(C(E^p)P=0\) at every starting position for which
all terms fit, by Cayley–Hamilton in that phase.
Factoring out \(E-1\) gives an annihilator for the
difference tape of order
\[
                        r=p(d+1)-1 .
\]
At the final usable position it still needs only
\(P(M)\). This covers a scalar order-d affine recurrence
with phase-dependent coefficients by storing a window
of d values and shifting it each step. The result
applies also to base subsequences supplied with their
own recurrences after recomputing the length, group
masses and screening information on that subsequence.

## Direct obstruction from one known screening prime

For exactly the physical shift, power and step, the
[checker](gfn_theta_line_shift.py) tested the 262,144
consecutive indices \(1024\le i<263168\) at
\(q=167772161\), the first progression prime of the
37-bit census. All **6,543** hits were simple by direct
powers modulo its square. Hence every such hit has
ordinary bit zero by the [Pell valuation test](gfn_theta_raw_tail.md#prime-core-and-pell-depth).
For each p, fold the binary vector of strikes by
bitwise OR at successive multiples of p near its half
length, until it has at most p bits. This preserves
exactly the occupied classes modulo p. Every class
is occupied for every \(1\le p\le536\). At p = 537,
raw class 238 is absent from these strikes in this
subinterval. Direct sets checked both boundary periods.

Consequently a mark generator periodic after at most
1,024 places and of period at most 536 has **no marks
after its transient** on this board. The same holds
for differences of a prefix generator with these
parameters. A reversible autonomous generator on at
most 536 states cannot encode any nonempty support.
This uses just a subset of known zeros and no density
hypothesis. The missing class concerns only this one
guard on the chosen subinterval. There is no claim
that period 537 succeeds. The guard argument uses
raw index, since the removed cells disappear in
survivor rank.

## Discovery under the original mass law

Use the [left-first prefix policy](gfn_theta_line.md#one-fixed-prefix-instead-of-arbitrary-intervals)
with its own 23 all-zero-path group masses \(z_j\).
Apply the [whole-vector gate comparison](gfn_theta_reply_audit.md#cost-of-changing-the-gate-law).
The absolute change in the chance of any event from
replacing the signed columns by independent strikes
and counting every possible square discrepancy is
bounded by
\[
 \delta=\frac{2(1.2)^2}{2^{14}-3}
        +\frac{4194304}{2^{23}(2^{14}-1)}
        <.000206332884 .
\]
This includes the conservative possibility that false
marks help. Grant perfect execution and free proof
and replay for an upper bound. The other inputs to
the comparison are the [37-bit model assumptions](gfn_theta_line.md#what-the-modeled-probability-needs),
in particular independent terminal decisions. No
claim of a measured prime frequency is made.

Let \(T=\sum z_j\le1.2\), \(\sum z_j^2\le .34T^2\).
Assume \(3r\le M\). In both indexings the first r
positions lie in the opening group. Write x for the
prime mass of these positions and \(B=T-x\). By
Cauchy on the other 22 groups,
\[
 x\le z_1\le\alpha T,\qquad
 \alpha=\frac{1+\sqrt{22(23\cdot .34-1)}}{23}
 <.576048 .
\]
In the independent comparison, exact representation
and any mark require the first r positions to be
nonempty. In addition, either every remaining
position is empty, or the second and third r-blocks
are both nonempty. These two blocks have mass
product at most \(B^2/4\). The probability of the
combined event is therefore at most
\[
             x\left(e^{-B}+B^2/4\right).
\]
At fixed T its derivative in x is at least
\(e^{-1.2}-1.2^2/8>0\). At \(x=\alpha T\) the
expression increases in T since \((1-\alpha)T<1\).
Taking \(T=1.2\) and adding \(\delta\) gives an upper
bound **.460552382168**, at either density, for
successful exact representation and discovery.
This holds through order **1,832,811** in raw base
index or **1,398,101** in live rank. It allows a
different recurrence for each outcome of the model.

### If the implicit endpoint is omitted

The binary policy only needs P at the interior
live cuts. A recurrence over consecutive live ranks
1 through \(M-1\) can be extended to include
\(P(0)=0\) by increasing its order by one. An affine
state generator can similarly prepend a transient
output, with an extra initial state in the autonomous
case. The claim for the raw indexing in this variant
requires all interior raw values including the known
constant stretches across holes.

If the final singleton has marginal at most .01,
charge its entire occurrence additionally. On the
remaining event it is absent. The same three-block
argument applies with \(3(r+1)\le M-1\), including
the absent singleton in B. This gives **.470552382168**
at order 1,832,810 raw or 1,398,100 live. The separate
cap matters. Give the first and last survivors mass
.48 each and one survivor in each other group mass
\(.24/21\). This satisfies the original two mass bounds
at \(T=1.2\). The rates are feasible using independent
terminal thinning after one fresh column, since its
strike chance is at most \(1/16384\). When both ends
are the only possible marks and at least one occurs,
the tape \(P(1),\ldots,P(M-1)\) is constant and the
descent succeeds. This event alone has probability
at least
\[
 (1-.52^2)(1-.24/21)^{21}-\delta>.572924758212 .
\]
Here the event requires every interior position to be
empty. It witnesses failure of the stronger obstruction
for the shortened tape. The full endpoint value would
reveal the last mark.

### Equal rates or a common cap

A second necessary condition applies even to arbitrary
nonlinear stationary output recurrences of order r
without hidden state. If the first r differences vanish,
the first \(r+1\) outputs are constant. The repeated
r-window forces every later output constant as well.
With common marginal cap p, the independent probability
of a mark in the first m live positions is at most
\(1-(1-p)^m\). Include \(\delta\) and solve for the
first m where this can reach half. Use
\(p=37\cdot1.781072417990197\rho/333192839\).
For the short tape count one extra available position
at the beginning and one at the end, as above.

The [integer census](gfn_theta_line.cpp) recorded the
third depth-20 quarter ending at raw index 4,123,631
inclusive. Thus at least \(4123632-3145728=977904\)
known zeros precede the mth live position at both
rates, even after subtracting two from m. This gives
the following **necessary**, possibly insufficient,
orders to reach a 50% chance with a fully exact reader
in this model. The raw bounds use this specific quarter
endpoint from the primary run.

| Density | All live prefixes | All raw prefixes | Interior live | Interior raw |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 3,502,509 | 4,480,413 | 3,502,507 | 4,480,411 |
| .99 | 3,537,888 | 4,515,792 | 3,537,886 | 4,515,790 |

In each case the preceding number of live positions
gives an upper bound below .499999967 and the chosen
number gives a ceiling above .500000052. The cap on
individual rates is stronger than the pooled law.
None of these results constrains the running time of
a high-order recurrence with a short random-access
formula, an algorithm requiring only the 22 realized
answers, arbitrary fills of unqueried holes, or a rule
with additional numerical information about each index.

## Checks, costs and next test

The [checker](gfn_theta_line_shift.py) tested 680
binary and 22,140 ternary affine recurrences through
order four on 14 outputs, including 950 nonempty
transient cases. All 4,330 autonomous binary-output
generators through four states with fixed start agreed.
Among 256 two-phase and 4,096 three-phase scalar
binary affine schedules, the respective difference
orders three and five were attained 24 and 192 times.
This falsifies ignoring the phase dependence.

For the small powers the circle counts and direct
progression half-divisors agreed in parity at every
base. Binary elimination over all finite prefix
constraints gave the least affine orders below.

| Exponent | Bases | Prime | Ordinary ones | Order |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 64 | 21 | 28 | 33 |
| 4 | 24 | 8 | 8 | 14 |
| 8 | 7 | 1 | 1 | 1 |

The transfer panel has a single mark at the start
and is a genuine small instance of the transient
exception. The exponent-two discrepancy between
prime and ordinary ones is another reason to charge
square events. No sample was used to calibrate
the physical mark law.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_shift.py
~~~

Two low-priority M4 runs used 1.11 CPU / 1.29 elapsed
seconds together, peak RSS 18,219,008 bytes. No GPU,
cloud, physical primality labels, training or inference.
Independent validation of the new bounds is pending.
The [line budget](gfn_theta_line.md#reproduction-and-remaining-cost)
still requires additional setup and 22 replies to fit
in 26,080,987.837 seconds after proof, retries and
separate verification. Credit **0% savings, 1.0000×**.
The [conditional wider-screen projection](gfn_wave_extend.md)
remains 112,688.77 / 113,807.32 T4-years. A next test
is to derive a direct coefficient formula with explicit
index dependence, or to challenge it under the weaker
promise of correctness only on a single search path.
