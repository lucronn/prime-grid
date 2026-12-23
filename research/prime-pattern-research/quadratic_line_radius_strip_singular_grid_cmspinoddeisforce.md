# Forcing common factors to remove false marks

## Protocol · 2026-12-19

Modify the [lag-24 population](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
by requiring \(\nu_p(y)=1\) at all split primes
\(p=\pm1\bmod8\) through 65,536. Use the same widths and
a translated CRT progression. Compare lags 21–24 and a
scaled center if the count needs tuning. Keep the selector
at three and the actual reflected integer count. Predict
that every mark meeting a forced prime has \(N=P b^2\)
with \(P\) equal to that prime. Rework the small and large
cofactor charges and the mean of the representation count,
including common content, finite-box losses and the larger
center stride. Preserve the proof, distance and digit tests.

Measure the exact local-factor change with directed bounds.
Require a conditional success floor above half for four
odd sums without a preliminary strike. Apply the prior
5% adverse first and second genuine-prime moment assumptions
to the new law with its own local factors. Compare three
sums and a randomized quadratic decoder receiving half
credit for an unresolved choice between two four-element
sets. Check the width of the primorials, both root counts,
lifts of forced common factors, and complete finite toy
center samples in disjoint sizes. Check marked exceptions
against explicit trial division, and test what breaks when
a center valuation is two. Include proof, independent replay,
acquisition, list-emission and setup prices. Use small
sieves and scalar calculations only.

### Refinement after the scalar tuning pilot

The factor at 65,536 is close to 2.356. Try
\(y/2^K\) just below \(11/8\) at lag 23 to place the
first moment near 1.56, with 26-bit signed tags. Use
one count bit and four quadratic field moments of orders
1, 3, 5, 9. Require a separate four-position upper bound
for the four-XOR ambiguity and a loss of one half at
weight four from choosing a completion uniformly. Test
\(7z/8-3z^2/16\) pointwise. Compare recovery by the
four ordinary odd powers, including the cubic seventh
power. Derive a conic bound for the exceptional common
marks and check that the singular local origin cannot
lift in the representation mean. Check the common-factor
claim on even centers through 256, then through 1,024.

### Narrow-state control

Reprice the [asymmetric bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisrect.md)
with just one forbidden graph at a forced prime. Check
the break in ordering at the end of the forced range
before allocating any budget. For 105 forward state bits
plus carry and 26 index bits, test whether the resulting
upper still excludes the new modeled floor. Count all
false marks as possible exceptions and allow errors.
Also reprice two separate proof attempts if both completions
are inspected at four marks.

### Integration control

Use the actual reflected integer counts at centers with
a single copy of seven. Feed their full signed multiplicities
to the 26-bit cubic and quadratic decoders together. Take
the first two sections per mark count zero through four
on each of the two center ranges, dropping zero-XOR
quartets only from the quadratic guarantee. Require the
cubic decoder to give the exact list and the quadratic
decoder to include it. Exercise repeated terms as well
as genuine primes. This tests the composition of the
identities on small inputs and uses no prediction fit.

## A single quadratic readout

The new center makes a [105-bit quadratic list](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.md)
sufficient for a **conditional .53494731 floor**. One
104-bit cubic vector gives .56222477. Both use the same
43,498,705 selected positions, with no mask inserted in
the weights for small prime divisibility. The two genuine
prime-moment assumptions and an affordable implementation
of the weighted product remain open. Even at zero local
cost, a specific one-way 105-bit implementation misses
the stated floor, as shown below.

### The CRT progression

Keep the [binary dimensions](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
\(K=166490646,\ H=2K+3,\ W=55000000,\ d=K-W,\ h=d/2\),
\(R=K-h,\ U=108648096,\ M=54999925\). Put \(B=2^{20}\)
and \(L=65536\). Let \(C\) be the odd primorial through
\(B\), and write
\[
 {\cal P}=\{p\le L:p\text{ prime},\ p=\pm1\bmod8\},\qquad
 C_* = C\prod_{p\in{\cal P}}p .
\]
There are 3,263 forced primes. The sum of the bit lengths
of all prime factors of \(C_*\), with multiplicity, is
1,596,026, below \(2B\). Take the unique \(0\le t<C_*\)
such that \(Y_0=11\cdot2^{R-3}-t\) satisfies
\[
 Y_0=p\bmod p^2\quad(p\in{\cal P}),\qquad
 Y_0=1\bmod q\quad(q\mid C,\ q\text{ prime},\ q\notin{\cal P}).
\]
With independent uniform integers \(0\le u<2^U,\ 0\le v<2^M\)
use lag 23 and set
\[
 \begin{aligned}
 Y&=Y_0-C_*u,\qquad y=2^hY,\\
 x_0&=1+2^{d-1}(27+90v),\qquad x_i=x_0+2^{K-24}i,\\
 N_i&=2y^2-x_i^2,\qquad J=\lfloor(11/8)2^{24}\sqrt2\rfloor=32624028.
 \end{aligned}
\]
We have \(11/8-2^{-75}<y/2^K\le11/8,\ 0<x_0/2^K<2^{-60}\).
The lower endpoint comparison is
\[
 2^{-23}<2(11/8-2^{-75})^2-(J/2^{24}+2^{-60})^2<2^{-22}.
\]
Also \(((J+1)/2^{24}-2^{-60})^2>2(11/8)^2\).
Thus \(|i|\le J\) are precisely the positive labels,
\(2^{H-26}<N_i<2^{H-1}\), giving 100,237,350–100,237,358
digits. At each center the \(2^{54999925}\) disjoint starts
have \(x_0\) within one stride. Each \(x_i=1\bmod4\)
fixes the sign. The power-of-two stride is one modulo
three. Keep \(i=0,1\bmod3\), giving
\(n=2J-\lfloor(J+1)/3\rfloor-\lfloor(J-1)/3\rfloor=43498705\).
The [reflected coefficient](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
vanishes at all omitted positions.

Put \(D=2^d,\ b_i=27+90v+i2^{W-23}\).
As before \(N_i+1=D(2Y^2-b_i-Db_i^2/4)\) has exact
two-part \(D\). We have \(|b_i|<2^{W+3}\) and \(3(d-1)>H\).
The [distance test](quadratic_line_radius_strip_singular_grid_cmspinoddsupply.md)
\(\|2Y^2-D/4\|_D>2^{2W+5}\) has failure probability
below \(2^{-256}\). Its two-draw proof uses only the odd
slope, widths and uniformity of the low \(h\) bits. On
a pass the [proof geometry](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md)
and [two trace-four paths](quadratic_line_radius_strip_singular_grid_cmspinoddthreeprice.md)
apply since each selected label is seven modulo 24. As
with the original draw, the distance debit is for the
whole group, with no conditioning on passing.

## Why the small square cofactors disappear

Use the actual **ideal** count \(T_i\). At selected
positions its parity is the [half ideal-divisor count](quadratic_line_radius_strip_singular_grid_cmspinoddideal.md)
of \(I=(x_i+y\sqrt2)\). For an odd mark exactly one
prime-ideal exponent is odd, congruent to one modulo four,
and all others are even. The rational norm is nonsquare,
so \(N_i=P b^2\) for a rational prime \(P\).

At a forced prime \(p\), divisibility of \(N_i\) is equivalent
to \(p\mid x_i\). The two exponents of \(I\) over this split
prime then have minimum **exactly one**, since \(p\parallel y\)
and \(x_i\pm\rho y\) differ by \(2\rho y\), with
\(\rho^2=2\) in the local ring. Consequently an odd mark
here forces \(P=p\). In particular \(p=7\bmod24\).
This is the reason for fixing one copy of each prime.
A center divisible by \(p^2\) can have both exponents
even. The ordinary rational divisor count also lacks this
test on the two exponents separately.

For any fixed \(y\), the equation \(x^2+p b^2=2y^2\)
has at most \(6\tau(2y^2)\) solutions by counting ideals
of that norm in the maximal imaginary quadratic order.
Each norm has at most \(\tau(2y^2)\) ideals and each
principal ideal at most six generators. All \((i,v)\)
give distinct \(x_i\). The other odd prime factors of
\(Y\) exceed \(B\), hence
\[
 \tau(2y^2)\le(2K+4)\,3^{3263+(R+1)/20}.
\]
Here \(2e+1\le3^e\) per odd prime exponent \(e\).
The probability of even one such common mark over the
entire group is therefore at most
\(6L\tau(2y^2)2^{-M}<2^{-43000000}\), using \(3<4\).

### Repricing the remaining false marks

Now \(b\) is coprime to the forced primes. Use the
[large-square and upper-sieve proof](quadratic_line_radius_strip_singular_grid_cmspinoddmaskprice.md)
for this restricted set of cofactors. In the large-prime
ranges the changed slope \(C_*\) is a unit above \(B\)
and the box side \(C_*2^U\) fits \(2^{R-75}\).
The [large residual estimate](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
uses every \(Y\le2^{R+1}\). A divisor between \(2^{192}\)
and \(2^{256}\) of a smooth cofactor now encounters only
the original unit or free cases. For smaller cofactors
the conditioning modulus \(C b^2\) suffices, since at
a forced prime we only test \(p\nmid x_i\).
The mixed-difference norm replaces \(C\) by \(C_*\) in
\(2C^2s^2-45^2 2^d t'^2\), preserving its size bound and
nonvanishing. All three discrepancy estimates thus apply.

At each forced prime the fraction \(1-2/p\) is replaced
by \(1-1/p\), giving a total multiplier
\[
          G=\prod_{p\in{\cal P}}\frac{p-1}{p-2},
      \qquad 2.35570087075<G<2.35570087076 .
\]
Only the tail remains for positive powers of \(b\).
With \(I_0=15981772.7206008\) and \(F\) the false count,
\[
 \begin{aligned}
 \eta&=4/(L-1)^2+1/(2(L-1))+4/B,\\
 \mathbb EF
 &\le n\left(\frac{1.154G(1+2^{-256})\eta}{I_0(1-\eta)}
       +3\cdot2^{-64}+28\cdot2^{-96}+2^{-120}\right)
             +2^{-220}\\
 &<.000084685.
 \end{aligned}
\]
The last slack includes the common marks and lattice
rounding. Every false mark is charged as a whole failure.

### Number of representations

In the [mean proof](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
use \(3C_*\) to specify the odd classes and \(2^h C_*2^U\)
for the width of the center box. The factor \(C_*\) cancels
from the relative boundary error as before. The enlarged
box remains inside both real endpoints, and the binary
slope is the same after division by an odd unit.

The new condition on the quadratic form \(Q=2y\) is a
fixed nonzero multiple of \(p\bmod p^2\). Of the
\(p^3+p^2-p\) solutions of \(Q=0\bmod p\) the origin
cannot lift. Every other solution is nonsingular and has
\(p^3\) lifts to the prescribed value. The density relative
to the progression baseline therefore changes by
\[
       \frac{p^3+p^2-p-1}{p^3-p}=1+1/p .
\]
At three and five the prescribed nonzero center residues
keep the same counts. Thus, with
\(A_*=\prod_{p\in{\cal P}}(1+1/p)<2.20161039892\),
\[
 \mathbb ET_i=\frac{3\sqrt2}{4}A_*
                 \prod_{p>B}(1-p^{-2})^{-1}+\varepsilon,
 \qquad |\varepsilon|<2^{-1900}.
\]
The expected integer count across the group is below
101,576,554. This prices the total output of a method
listing each hit once. It does not bound the work spent
finding them.

## A four-prime ambiguity bound

The [quadratic decoder](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.md)
uses \(w_i=i+2^{25}\) as a binary tag. At four marks the
decoder needs a separate charge for zero tag XOR.
We already debit every false mark in full, so it suffices
to bound a quartet of **primes** with zero XOR.

Use the [four-position Selberg square](quadratic_line_radius_strip_singular_grid_cmspinoddeislow.md)
at \(J_4=72000000\), with the original baseline
\(P_B=\prod_{p\le B,\ p=\pm1\bmod8}(1-2/p)\) over primes.
Conditioning modulo \(C^2\) still suffices. The lattice
bound above \(B\) uses the same slope and width checks,
and all six nonzero differences have magnitude below
\(B^2\). For fixed ordered positions the upper is the
complete frozen fraction times \(4!D_4/P_B^4\), with
aggregate additive error below \(2^{-200}\), where
\[
 D_4=(1+2^{-256})
   \left(\frac{1.154}{(.6232\cdot.6931/2)(J_4-80)}\right)^4
   (1-1/B)^{-48}.
\]

At each frozen active prime let \(\nu=1\) for a forced
prime and two otherwise. A slot forbids \(\nu\) translates
in the start coordinate. Conditional on \(r\) earlier
slots passing at this prime, the next survival fraction
is at most \(1-\nu/p\) plus \(1/p\) for each coincidence
of a new forbidden residue with an earlier one. Indeed the
remaining forbidden fraction can only increase on dividing
by the earlier survival probability. The bound on the
complete mean over the new slot is \(1-\nu/p+r\nu^2/p^2\)
and the sum of expansion coefficients is
\(1-\nu/p+r\nu^2/p\).

Write \(T=\sum 1/(p(p-2))<.042015\) over frozen active
primes and \(V=\exp(2.77+2T)>1/P_B\), using
\(\sum 2/p<2.77\). The mean product divided by \(P_B\)
is at most \(G\exp(4rT)\). For \(r=1,2\) the coefficient
mass is at most \(\exp((2r-1)2.77)\). Any one CRT class
of modulus \(q\) contains at most \(n/q+2\) positions
by the two selected classes modulo three. The first three
slots therefore contribute in total at most
\[
  nG\prod_{r=1}^2
   \big(nG e^{4rT}+2V e^{(2r-1)2.77}\big)
\]
after dividing by \(P_B^3\). The ordered triple determines
the last tag. Drop its frozen tests, pay the remaining
\(1/P_B\le V\) and retain its upper sieve beyond \(B\).
The 24 permutations cancel the factorial. Multiplying
the display by \(D_4 V\) and adding the finite error gives
\(\Pr(Q_4)<.000938885\) for the event of a zero-XOR prime
quartet. This argument is independent of the prime-moment
assumptions.

## Conditional models and prices

Require the following **new hypotheses** for the selected
prime count \(Z\) on this exact CRT law.
\[
 \begin{aligned}
  \mathbb EZ&\ge A=.95\frac{3.6999\,nG}{H\ln2}>1.560503555,\\
  \mathbb EZ(Z-1)&\le D_2=
   1.05\left(\frac{3.7003G}{99999999\ln10}\right)^2
          (n^2+3n/.0665848^2)(1+3\cdot10^{-12})
             <2.847288660 .
 \end{aligned}
\]
The factor \(G\) is an exact complete local survival ratio.
For a forced prime and separation \(h'\), the pair fraction
is \(1-2/p+[p\mid h']/p\) with mean \((1-1/p)^2\).
These complete-wheel calculations motivate the scaling
of the hypotheses. The first two moments for primes at
this height have yet to be established.

Charge .002 for the entire acquisition, the distance
event, every false mark, and the expected hit count
divided by a \(2^{36}\) cap, for a common debit
\(E<.003562818\). The 26-bit field and count convention
are given in the [list calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeislist.md).
On a correct reading with no false marks, the three ordinary
odd sums through five recover up to three marks and the four
through seven recover up to four. For the 105-bit variant
send count parity and the four powers 1, 3, 5, 9. Its
quadratic weights use at most 352 scalar monomials at the
one prescribed address. The four ordinary sums need at
most \(352+\binom{26}{3}=2952\).

| One answer | Bits | Lower bound after charges | Conditional floor |
|---|---:|---|---:|
| Three ordinary sums | 78 | \((3A-D_2)/4-E\) | .45499268 |
| Four ordinary sums | 104 | \((4A-D_2)/6-E\) | .56222477 |
| Quadratic, choose one list | 105 | \((11A-3D_2)/16-E-\Pr(Q_4)/2\) | .53494731 |
| Quadratic, try both lists | 105 | \((4A-D_2)/6-E-\Pr(Q_4)\) | .56128589 |

The pointwise polynomials for capacities three and four
are \(z(4-z)/4\) and \(z(5-z)/6\). At four genuine
marks outside \(Q_4\), a fair choice between two lists
gives at least half credit. For this case use
\(h(z)=(14z-3z^2)/16\), which has values
\(0,11/16,1,15/16,1/2\) through four and is negative
thereafter. Only \(h(4)\) needs the quartet debit.
If trying both lists, prove one position per list until
a prime is verified. Charge two complete proof and replay
pairs in the worst case.

One setup hour including the CRT progression, one decoding
and screening hour, 75 reserve days, and 86.06894–109.21294
T4-days for one deterministic proof and independent replay
leave **180.70372–203.84772 T4-days** per whole acquisition
including all weights, passes and retries. This requires
.35892–.40490 seconds per selected position, or about
148,693–167,738 seconds per bit separately for 105 bits.
Allowing two proof pairs reduces the acquisition cap to
**71.49078–117.77878 T4-days**. These are time allowances
under the prior hardware assumptions, with no production
timing for the evaluator.

## A one-way check on this new law

Split \(v\) as in the [interactive bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisrect.md).
Allow 105 forward bits plus the six-bit carry. The high
party sends 26 bits to name one selected index, using
a default on failure. Give both parties the center and
independent coins. For a single-list attempt the choice
of the list and its first index can be made on the high
side before any postprocessing with full access to \(v\).
The entropy budget is below 98.473702 nats. The unchanged
CRT product is valid, retaining the squares of the forced
primes even though a single residue would suffice.

To name a **prime**, the forbidden mass at a forced prime
is now \(w_p=1/p\). At the other split primes retain
\(w_p=2/(p+2)\) and the average bad-center charge above
\(B\). For a raw mark add the full false debit. The
coefficients \(w_j\prod_{k>j}(1-w_k)\) decrease within
each of the two ranges. The first 100 primes are still
the largest coefficients. Indeed \(p_{100}=1289\).
Compared with the first prime \(q>L\) of the second range,
the product from just after \(p_{100}\) through the last
forced prime is at least \(\sqrt{1289/L}\), by squaring,
using \((1-1/p)^2\ge1-2/p\), and telescoping over all odd
integers. Multiplying by \((1-w_q)/w_q=q/2\) and dividing
by 1289 gives a ratio above one.

Round the budget up further to 100. In the previous
survival product after 100 primes, multiply each remaining
forced factor by \((p-1)(p+2)/p^2\), rounding upwards.
The probability of naming any raw mark is at most
**.512469758** including all false marks. This is below
both proposed single-attempt floors. Thus the claimed
accuracy and the moment assumptions cannot hold together
for a one-way evaluator sending just the output width
across that cut. The upper alone leaves .50 possible.
A method with more internal communication needs separate
timing and reliability checks.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.py)
rounds the local products outwards on a \(10^{-20}\)
grid. It checked 365,763 four-coordinate tuples, 376
conditional frozen-slot laws and 11,888 selected integer
positions on the two disjoint ranges. Trial division
identified 3,920 primes and all had count one. All 33
common marks at centers with a single seven had form
\(7b^2\). There were 16 counterexamples with two copies
of seven. Twenty integrated sections supplied 114
representation terms, including 74 that cancelled. Both
decoders retained the correct list in all twenty. The
two trace paths matched FLINT proved primality on
325 and 334 scaled labels, including 25 and 22 primes.

The pilot, price run, one-way control, full replay and
integrated checks used **1.45 M4 CPU seconds**, 1.60
summed wall and 80,166,912 bytes peak RSS. A second
calculation reproduced the multipliers, endpoints,
moment inputs, ambiguity bound and conditional prices
to the precision of the outward rounding. It used .02
CPU seconds, .04 wall, peak RSS 18,661,376 bytes.
The checks establish small identities and model arithmetic.
There is no new ranking holdout, target exponentiation,
GPU or cloud run.
