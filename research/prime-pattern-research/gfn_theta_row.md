# Twenty-two replies after screening the entire row support

## Protocol before the extended census · December 21, 2026

The [22-reply obstruction](gfn_theta_reply_audit.md) froze
the information at 32 bits. Change the information set.
On the [original shift-44 grid](gfn_rectangle.md#census-and-proof)
extend the divisor census to **40 bits** before selecting
a mask. The old 4,096-cell pilot suggests about 1,945
survivors per row. Try to use eleven replies to identify
an odd x row, then eleven over its at most 2,048 survivors.
Take 2,048 distinct uniformly selected x rows, using all
2,766 y positions until a single row is reached. On the
all-even path try successive disjoint groups of 1,024,
512 and so on down to one, leaving one implicit. Require
all queries to be Cartesian products, one nomination,
and fewer than 5.7 million visits with multiplicity.
If some rows overflow, first charge them as failures
and record any necessary change before retesting.

* Sieve the 9,748 progression primes through 40 bits
  on both axes with all duplicate keys. Test every
  reported strike at the square of its prime using
  exact scaled lifts or another exact implementation.
  Require zero square exceptions to drop every hit
  by the [Pell theorem](gfn_theta_rectangle_square.md).
  Preserve the 32-bit controls. Record counts through
  32, 36, 38, 39 and 40 bits, minimum and maximum
  occupancy of each axis, overflows above 2,048 and
  the SHA-256 of survivors in ascending x then y order,
  one byte per cell. Require an independent census.
* Use the previous signed-column and terminal model
  conditional at 40 bits, a pooled lower mean
  \(M\cdot40\cdot1.781072417990197\rho/333192839\)
  for the measured M and densities one and .99,
  upper mean 1.2 and a .002 cap on each row mean.
  Seek a weaker sufficient cap. Require the net
  .99 success floor above .500087571661 after all
  square, signed-dependence, sampling and execution
  charges. Compare a stronger per-cell calibration,
  and test whether 21 replies could suffice using
  that calibration as an adverse example. Challenge
  the use of a pooled mean without any cap.
* Check literal small support descents, maximal
  visits, the treatment of the implicit last row,
  an overflowing row and two marks canceling. Include
  the measured census and all proof, replay and retry
  reserves in the price. Require agreement with an
  independent probability calculation. No physical
  primality labels, cloud or GPU. Target five M4 CPU
  seconds per full census. The goal is a cheaper
  requirement on the missing parity reader.

### Before repricing after the census

Both whole-grid censuses gave 5,394,290 survivors and
no overflow, with maxima 2,030 by x and 2,023 by y.
Use an independent variance calculation for a uniformly
chosen subset of rows. Given the size of a random union
of the all-even blocks, upper bound its expected exponential
by the value at its mean plus twice its variance. Apply
the full event comparison once. Require agreement on the
.99 pass with the separate sign-product method using
the .002 cap. Use the weaker squared-mass condition
\(\sum u_i^2\le.002\sum u_i\), which itself forces every
row mass below half. Test the case of a large single
row without this condition. Try cutting only the first
group from 1,024 to h rows, keeping all later groups
unchanged. Find the minimum passing h by the variance
certificate at both densities. Require at least 5% fewer
position visits than the untrimmed schedule. Charge an
additional ten seconds for the new census and independent
check beyond the earlier setup. No probability extrapolation
from the smaller panels.

### Follow-up after missing the visit target

The simple second-derivative bound passed at h equal
to 922 but failed at 921 at .99 density. The saving
of 102 rows falls just short of 5%. Keep this outcome.
Before the next run, split the expectation according
to whether the h-block enters the random union. For
the half containing it, replace the global factor two
in the variance penalty by the quadratic remainder
at zero with expansion at \(h t/n\). This is valid
for nonnegative totals by monotonicity of the second
derivative. Require an explicit 921 or smaller
certificate and an exhaustive small test of the
sharper quadratic bound. Check the next h down but
claim no optimum outside this bound.

## The 40-bit information set

Use the 2,766 primes x in [409237,444557] and the
2,766 integers y coprime to six in [96509,104803].
For \(L=2^{22}\), \(N=(2^{44}xy)^L+1\), all
7,650,756 products are distinct, and every prime
divisor is \(q=1+2^{23}k\). Sieve that progression
through \(2^{40}\). At each q join \((2^{44}x)^L\)
with \(-1/y^L\), retaining all equal keys. Use a
single prefix inversion for the entire right axis.
The [integer join](gfn_theta_row.cpp) works at radix
\(R=2^{64}\), using the scaled product of the earlier
[rectangle driver](gfn_rectangle.cpp).

Each individual match is also checked from the original
base modulo \(q^2\). Write the scaled value as
\(a+qc=(2^{44}xy)R\bmod q^2\) initially. For each
squaring let \(m=-a^2/q\bmod R\), meaning multiplication
by the modular inverse of q. Define
\[
 d=(a^2+mq)/R,\quad a'=d\bmod q,\quad
 c'=(2ac-m)R^{-1}+[d\ge q]\bmod q .
\]
Expanding the square modulo \(q^2\) gives the identity
immediately. The code adds R to the numerator of the
cross term and subtracts one after reduction. Both
scaled reductions are below \(2q\) before correction
because \(2q^2+R<qR\). Compare both digits after 22
steps with those for \(-R\) modulo \(q^2\). Four lifts
of a root at 167772161 agreed with direct ordinary
powers, with one square hit and three simple hits.

| Bits | Progression primes | Hits with repeats | Live cells | Range per x | Rows above 2,048 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 44 | 1,050,846 | 6,664,809 | 2,349–2,462 | 2,766 |
| 36 | 630 | 1,863,136 | 5,993,318 | 2,098–2,239 | 2,766 |
| 38 | 2,553 | 2,277,057 | 5,678,099 | 1,972–2,129 | 1,580 |
| 39 | 5,055 | 2,480,071 | 5,529,725 | 1,922–2,078 | 40 |
| 40 | 9,748 | 2,669,843 | 5,394,290 | 1,862–2,030 | 0 |

There were **zero square strikes**, so every one of
the 2,256,466 cells with a known divisor has ordinary
bit zero. Indeed positive parity would require a
single prime kernel q at the simple strike. The
[Pell valuation](gfn_theta_raw_tail.md#prime-core-and-pell-depth)
would then require a regulator of at least 92,274,688
bits whereas \(2^{19}(40+2/\log2)\) bounds it above.
The 40-bit census removes **1,270,519 additional cells**
relative to 32 bits. This counts the difference of
the two complete information sets, including any cells
previously observed in a pilot.

The [independent fused-arithmetic audit](gfn_theta_row_audit.md)
agrees at every checkpoint, all lifts and the final
[driver](gfn_theta_row.py) digest over 7,650,756
bytes in ascending x-major order, one for live and
zero otherwise.

~~~text
e79661e453c32062a12ce30e2a1f81df9a59efa87fafb02c3284ba8812b00226
~~~

Every y column first fit at prime number 7,246, and
every x row at 7,394. At the final cut each y column
has 1,857 to 2,023 survivors. No target prime or
ordinary mark was inferred on the survivors. All
probabilities below are calibrated at this cut,
excluding any later pilot information.

## A complete 22-reply rule

Take a uniformly permuted list of x rows, retaining
the first \(h+1024\) with \(1\le h\le1024\).
Consider the disjoint blocks of sizes
\[
                  h,512,256,\ldots,2,1,1 .
\]
Query the parity of the ordinary coefficients in a
block times **all** y, stopping on the first odd answer.
Leave the final singleton implicit. Split an odd block
by querying its smaller half times all y and descending
into the odd half. Use the last singleton if the paid
blocks all gave even replies. This takes at most eleven
replies. The cost in row visits is at most \(h+1023\).
For the first block the bound is \(2h-1\); every later
block has as many rows remaining after it as in it,
including the implicit singleton.

On the chosen x, restrict to the exact y survivor
list and apply the same smaller-half split down to
one nomination. Any odd block, including an odd final
singleton, guarantees a mark. A fallback can also
succeed by accident, which earns no probability credit.
The second stage uses at most eleven replies and 2,029
cell visits. The smaller-half rule on d positions
uses at most \(d-1\) visits by induction. Every query
is Cartesian, including the final row-specific subsets.
The total bound is
\[
             22\text{ replies},\qquad
             (h+1023)2766+2029\text{ visits}.
\]
There is one deterministic base-three proof attempt
with retries, followed by independent verification.

At this new information set 21 replies cannot give
a uniform 50% guarantee with one nomination, even
with nonlinear questions. At equal marginals
\(1.2/5394290\), the union of all possible nominations
for a fixed seed has prime probability at most
\(2^{21}1.2/5394290<.466528\). These marginals satisfy
the row constraint below. They are attainable in the
model by independent terminal marks, or adjusting the
terminals for one additional signed column. This
comparison is independent of how the decoder chooses
its questions. The earlier [32-bit lower bound](gfn_theta_reply_limit.md)
used smaller marginal rates at a different information
set.

## Independent price by sampling variance

Assume the [signed gate model](gfn_theta_rectangle_arms.md#accounting-for-the-shared-columns)
on fresh columns above 40 bits and independent terminals.
For row prime means \(u_i\), take
\[
 t=\frac{5394290\cdot40\cdot1.781072417990197\rho}
          {333192839}\le T=\sum_i u_i\le1.2,\qquad
 \sum_i u_i^2\le cT,\qquad c=.002.
\]
This condition on concentration allows a few rows
above .002. The prime calibration and square-lift law
are assumptions. First compare with fully independent
cell marks having the same marginals. The guarantee
fails only if all twelve block parities are even,
charging even the possible successes in that event
as failures. Its indicator is the average of the signs
of all unions of blocks. The size K of a uniform union
is the sum of a uniform integer from zero through 1,023,
one fair bit and h times another independent fair bit.
Conditional on K the union is a uniform K-subset.

For a fixed union let Z be its summed row means.
All cell probabilities are below one half since
\(u_i\le\sqrt{1.2c}\). Thus its sign expectation,
a product of \(1-2\pi\), is bounded by \(e^{-2Z}\).
With \(n=2766\), sampling without replacement gives
\[
 \mu=E[Z\mid K]=KT/n,\qquad
 \operatorname{Var}(Z\mid K)
 =\frac{K(n-K)}{n(n-1)}
       \left(\sum_i u_i^2-T^2/n\right).
\]
The last parenthesis is at most
\(V=1.2c-1.2^2/n\) by monotonicity over the allowed
range. The quadratic Taylor remainder of \(e^{-2Z}\)
about \(\mu\), divided by \((Z-\mu)^2\), is at most
two. For \(Z\ge0,\ \mu\ge z>0\), a closer bound is
\[
       C(z)=\frac{1-(1+2z)e^{-2z}}{z^2}.
\]
Indeed the integral remainder after division is
\(\int_0^1 4(1-v)e^{-2((1-v)\mu+vZ)}\,dv\), maximal
at \(\mu=z,Z=0\). The linear term has conditional
mean zero. Use \(C(ht/n)\) whenever the h-block
is in the union and two otherwise.

Set \(a=e^{-2t/n}\). The resulting upper bound on
the independent miss is
\[
 \frac{(1-a^{1024})(1+a)(1+a^h)}{4096(1-a)}
 +V\left(2E B(K)-
       \frac{2-C(ht/n)}2 E[B(K)\mid h\text{-block in}]\right),
 \qquad B(k)=\frac{k(n-k)}{n(n-1)} .
\]
The [price checker](gfn_theta_row_price.py) uses the
first two moments of K, 60 decimal digits and a
\(10^{-40}\) guard. The separate
[sign-product calculation](gfn_theta_row_mass.md)
uses elementary symmetric means and exact rational
rounding for the full policy.

Subtract the following debits from one minus the
miss. With \(U=1/131070\) the [whole-event comparison](gfn_theta_reply_audit.md#cost-of-changing-the-gate-law)
costs \(2(1.2)^2U/(1-U)\) for the remaining signed
columns. The [square assumption](gfn_theta_row_mass.md#signed-dependence-squaring-and-sampling)
costs \(5394290/(2^{23}\cdot131071)\). Add .0040042001
for execution and \(n(n+1)/2^{129}\) for abort in
a bounded uniform permutation using one 128-bit word
per step. Total debit below .004031079375.

| Density | Global factor two, h = 1,024 | First h passing with factor two | Sharper h, preceding floor | Sharper h, passing floor |
| ---: | ---: | ---: | ---: | ---: |
| 1 | .515889280402 | 899 | 897, .500062701754 | 898, .500195511259 |
| .99 | .512893418608 | 922 | 920, .500070032107 | 921, .500200494537 |

The factor-two test initially missed the 5% visit
target at .99 by requiring 922 rows in the first
block. At **h = 921** use 1,945 selected rows.
The sharper variance result gives **.503219849941
and .500200494537** nominal / .99. The corresponding
product bounds with the same conservative debits
are .503278623105 and .500259750443, replacing the
exponential base by \(1-2(1-c)t/n\) and omitting
the variance correction. With a stronger common
cell cap \(1.2/M\), use \(c=2030\cdot1.2/M\) for
.503744536690 and .500725246456. No such individual
cap is needed for the main result.

With the full 2,048 rows, the independently sharpened
gate and product argument gives **.516135367056 /
.513138467112** at \(c=.002\). Even \(c=.04\)
gives .504568132163 / .501578046543. Pooled mean
alone fails. For example place total 1.16 uniformly
on 2,000 positions in one row, zero elsewhere.
The chance to include the row and obtain odd parity
is below .334 at full size. Even granting automatic
success when this row is implicit adds at most
\(1/2766\). This example addresses the stated row
policy and does not constrain other query designs.

## Reproduction and end-to-end requirement

All 65,536 tiny support and sizing cases obeyed the
four-call and visit limits. There were 57,344
guaranteed and 63,488 actual successes, with 2,028
misses on a nonempty selected region. A two-mark
cancellation failed as intended and one row with
five survivors required three replies. Exact sampling
moments on every subset of six heterogeneous rows
and both forms of the parity identity agreed. The
independent check used all 6,144 four-row support
and permutation choices.

Reserve ten additional seconds beyond the earlier
[fixed proof and replay charges](gfn_theta_balanced.md#conditional-price-and-checks)
for the new census and its independent check. On the
slower schedule the remaining condition for other
setup S, fixed reply charge Q and marginal visit
charge V in seconds is
\[
        S+22Q+5379133V\le26074727.385 .
\]
The best pure per-call allowance is 1,185,214.881 s
and the best pure per-visit allowance is 4.847384 s.
At h equal to 1,024 use 5,664,031 visits instead,
or 4.603563 s per visit. The trimmed design reduces
visits by 5.0300% relative to the full new policy
and by 29.6915% relative to the 7,650,755-visit
23-reply policy. The call reduction alone is 4.348%.
These compare budgets at the 50% threshold with the
specified calibrations. No affordable evaluator of
the required parities has been established, so the
[matched conventional rectangle cost](gfn_rectangle.md#matched-cost-results)
receives zero saving. No prize claim or new prime.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_row_price.py
~~~

The two compiled censuses with transfer and checks
cost 3.84 M4 CPU / 4.16 elapsed seconds together.
Three pricing runs, including the failed 5% gate,
cost .54 CPU / .58 elapsed seconds. Combined peak
120,471,552 bytes. The independent final census
cost 1.39 CPU / 1.65 elapsed seconds and the two
independent price checks .12 CPU / .15 elapsed.
No GPU or cloud use. The next question is whether
a uniform collection of complete y rows admits an
evaluator that avoids arbitrary rectangular masks.
