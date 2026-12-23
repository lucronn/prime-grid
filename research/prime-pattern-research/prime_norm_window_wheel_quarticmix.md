# Mixed quartic lengths versus a common smooth control

## Protocol · December 20, 2026

The [TF17 study](prime_norm_window_wheel_quarticprice.md)
found that a 101-point radix may reverse the narrow
width advantage. An initial floating-point screen
of the ideal 102 endpoints suggested .634 of the
128-bit limit at 96 units with five random bits.
It used 80 in the Bernstein exponent and separate
sign and Frobenius norms. Check this with certified
fields, exact arithmetic, toy replays and a matched
price. Keep the primary lists fixed before looking
at the random table.

1. Reproduce the actual 100, 101 and 102 cutoffs
   and TF17 counts. Use the 101-unit first .50 bin
   at 84,473,609 and the independent 102-unit first
   .50 bin at 84,297,481 as two separate common
   label sets. Replay each hit once at the original
   deterministic width with base six. Keep the
   [previous prices](prime_norm_window_wheel_quarticprice.md)
   including discarded raw slots, reserve, I/O,
   divisions, corrections and handoffs. Charge one
   additional 1,000 seconds per new field layout.
   Select a width per label in advance. Compare
   100 then 101 then 102 on the same sets. Use
   elementary prefix differences and verify nesting.
2. The prime-researcher agent proposes 108 as a
   stronger deterministic arithmetic control. Compare
   to 101.25 and 100. Test a common field progression
   of order \(405\cdot2^{33}\), checking all signed
   twists at the eligible endpoints. Verify which
   widths cover each list including the carry bounds.
   Give both linear and direct radix prices, relative
   to the original 102 calibration. Prove a lower
   bound for direct prime radix addition work over
   **all** integral lengths, checking the possible
   minimizing factorizations independently. Avoid
   treating a larger word count as free.
3. Extend the [random carry bound](prime_norm_window_wheel_randomcarry.md)
   to the four-block square. Verify the sign bound,
   Frobenius variance, fixed inner sites, incoming
   corrections, top trit, parity and deterministic
   replay. Check 3, 4 and 5 threshold bits with the
   same \(h=80\). Take the smallest proven bit count
   for the entire 102 list at 96 units. Include table
   creation, reads at 320 GB/s, range risk, allowance
   for additional work per square and the effect of
   an extra read/write. Test every signed multiplier
   at both signs with positive, negative and zero
   input trits on two small fractional geometries,
   using seed 20261220358. Verify changed digits,
   direct squares and mismatched top correction or
   parity controls. Use deterministic proofs only
   to certify hits. Count randomized errors as losses.
4. No model fitting or production powers. Aim under
   eight CPU seconds on one low-priority M4 thread.
   Include the scout cost. Keep the .002002 debit
   and charge new risk separately. Compare to the
   leading estimate only after equal-odds costing.

## Result

One four-bit threshold table covers the full native
102 list at 96 units under the independent-entry
assumption. Pricing the same labels at the first .50
crossing gives 508,093 projected years under linear
pricing. Switching among the three previous deterministic
lengths uses 531,300. In a second model charging
direct radix additions the wider 108-unit transform
is the relevant deterministic control. Relative to
these two controls the modeled savings are 4.37%
and 14.94%. Actual device speed remains open.

### Arithmetic control

Use \(n\) sites per block, \(w=n/2^{14}\), with
four blocks per field. Direct prime-radix butterflies
charge \(C(n)=\sum_p\nu_p(n)(p-1)\) additions per
frequency. Ignoring all other work, the important
quantity is \(wC(n)\). The [replay](prime_norm_window_wheel_quarticmix.py)
enumerated all 1,546 nondecreasing prime products
of cost at most 26, checking each by independent
division. Higher costs give at least \(90\cdot27\).
At either lower width 90 or 96, the minimum is
\(96\cdot21=2016\). For **every** integer \(n\)
strictly above \(96\cdot2^{14}\) the minimum is
\(108\cdot22=2376\).

The prime-researcher agent supplied an independent
argument. With \(A=C(n)\),
\[
 w=2^{A-14}\prod_{p\text{ odd}}
       (p/2^{p-1})^{\nu_p(n)} .
\]
At \(A\le20\) the width is below 90. At 21 the
only widths at least 90 are 128 and 96. At 22 a
factor of five or larger caps the width at 80,
and the remaining widths \(256(3/4)^j\) jump from
108 to 81. At 23 a factor of seven or larger or
two fives leaves width below 90. The two sequences
\(512(3/4)^j,160(3/4)^j\) skip the open interval
from 96 to 108. At 24 a competitor to 108 above
96 needs width at most 99. With a seven the width
is 112 or at most 84, and with a larger prime it
is already too small. With two fives it is 100
or at most 75. Neither \(1024(3/4)^j\) nor
\(320(3/4)^j\) enters the required interval.
Costs of at least 25 are too high above 96.
The deterministic full 96 list failed the
[earlier supply test](prime_norm_window_wheel_quarticrows.md).

For \(w=96,101.25,108\) the block lengths are
\(3\cdot2^{19},405\cdot2^{12},27\cdot2^{16}\).
One progression with order \(405\cdot2^{33}\)
supplies all twists. The first 145 certified fields
gave each signed multiplier two fully split fields.
The smallest product relative to \(2^{128}\)
was .999456. All 3,936 signed endpoint twists
passed. The 101.25 optimum covers every 101 prefix
but falls short on 28 of the 41 complete 102
prefixes. At 108 even the original rows cover the
entire raw panel. The comparisons below use only
the existing TF17 labels.

### Four-block range proof

At each input position of radix \(B_i\) draw a
uniform \(k\)-bit threshold. Send a carry \(c_i\)
of the digit's sign when the threshold is below
the rounded \(2^k|d_i|/B_i\). Change the digit to
\(d_i-B_i c_i+c_{i-1}\) starting with zero and add
the final carry to the top trit. This preserves the
integer exactly. Before the incoming correction,
each normalized coordinate \(z_i=d_i/B_i-c_i\)
has magnitude at most one, mean bounded by
\(\epsilon=2^{-k-1}\) in magnitude and variance
at most \(1/4\). The entries across all four blocks
must be independent for a fixed input.

For each selected integral row \(s\) use both inner
carry matrices \(M_c=(s_{i+j+c})_{0\le i,j<4}\).
Let \(S\) be the maximum sign norm from the
[quartic rows](prime_norm_window_wheel_quarticrows.md),
\(F^2=\max_c\|M_c\|_F^2\) and
\(D=\max_{c,y\in\{\pm1\}^4}\|M_c y\|_2^2\).
Then \(D\le\min(S^2,4F^2)\). At a single output
the inner partner map is an involution. A nonfixed
unordered pair contributes \(8q_j Z_j^T M_c Z_{j'}\)
with the [previous weights](prime_norm_window_wheel_randomcarry.md).
For \(2a=dn+z\) let \(H=(n+z)2^{d-1}\).
Use \(\sum_j q_j\le H,\ \max q_j\le\rho H\),
\(\rho=2/n\), and
\(\sum_j q_j^2\le9H^2/(8n)\) over ordered sites
by the [two-weight calculation](prime_norm_window_wheel_carrywidth.md).

Before the \(8q_j\) scale, the mean is bounded by
\(\epsilon^2 S\). Subtract each vector's mean.
The centered bilinear term and the two linear terms
are pairwise uncorrelated. Independence and symmetry
of \(M_c\) give variance at most
\(F^2/16+\epsilon^2D/2\). After combining unordered
pairs, the variance is at most
\(9H^2(F^2+8\epsilon^2D)/(4n)\).
The centered pair range is \(8\rho H(1+\epsilon^2)S\).
At most two fixed sites cost \(8\rho H S\) without
any probabilistic assumption. Incoming carries change
the result by at most \(4(2\eta+\eta^2)HS\) using
bilinearity with \(\eta=2^{-52}\).

Write \(b=8h\rho(1+\epsilon^2)/3\) and
\(A=4\epsilon^2+8\rho+4(2\eta+\eta^2)+b\).
Two-sided Bernstein gives the sufficient lift bound
\[
 H\left[SA+
 \sqrt{(Sb)^2+\frac{9h}{2n}(F^2+8\epsilon^2D)}
 \right]<Q
\]
with per-coordinate risk at most \(2e^{-h}\).
The test uses exact rational comparison after checking
the sign of the gap and squaring. Each row at its own
last eligible 102 exponent bounds all earlier exponents.
At \(h=80\) the worst loads relative to actual \(Q\)
for 3, 4 and 5 bits were 1.466024, .795647 and .631788.
Three bits failed the sufficient bound in 62 signed
cases. No actual error is inferred from a failed bound.

As a separate uniform check, let \(K\) be the original
102 sign cap. The selected rows satisfy \(S\le K\)
and \(4F^2\le K^2\). The piecewise fractional-linear
ratio \(H_{96}/H_{102}\) has maximum
\(127632512/1586953<81\) at the upper endpoint.
With \(D\le4F^2\), four bits give a load below
\(.963\cdot2^{128}\) on every original label.
The agent further split \(|v|\le25\) from \(|v|\ge29\).
The first group has \(S\le58,\ F^2\le1364\).
In the second, \(S/K\le66/90,\ F^2/K^2\le1812/8100\).
The replay verified these inequalities on every row
and bounded the loads at \(h=125\) by .916 and .996
respectively relative to \(2^{128}\). This strengthens
the risk without increasing table size.

Use recoded parity for the lift, invert the integer
basis, then add the top correction with
\(|h'|\le2\). Its magnitude per coefficient is
below \(4\cdot127(2^{55}+1)+4\cdot4096<2^{65}\).
Across the layouts, digit radix is at least \(2^{46}\).
The checked carry bounds \(2^{87}\) then \(2^{48}\)
preserve the earlier .51 representative invariant.
The toy replay verified 492 recoded squares at three
scales, with 3,080 changed digits, 45 cases of a
top digit of magnitude two, 1,236 wrong parity rows
on stale digits and 122 errors using the stale trit.

Fix the queue and the primary geometry before sampling
the table. As in the [first-error argument](prime_norm_window_wheel_randomcarry.md),
at most two true balanced codes can occur per step
before an error. The same independent-entry table
can be reused for the predetermined list. Fewer than
\(2^{24}\) primaries, \(2^{29}\) squares per path
and \(2^{23}\) coordinates give risk bounded by
\(2^{78}e^{-h}\). The price retains the original
\(h=80\) debit \(5.455\cdot10^{-12}\) in addition
to .002002. At 125 the extra debit is below
\(2\cdot10^{-31}\). A randomized miss is heuristic.
Only an independent deterministic replay can certify
a hit. The toy random seed tests arithmetic only.

### Matched cost

Rebuilding all fields and the through-251, TF14 and
TF17 sieves reproduced the [previous counts](prime_norm_window_wheel_quarticprice.md).
The eligible prefixes are nested separately at each
\(v\), so subtract the smaller bin count from the next
larger one. On the 101 list, 4,449,039 primaries use
100 and 3,262,587 use 101. On the 102 list the counts
at 100, 101 and 102 are 4,159,381, 2,915,853 and
633,466. The two debited scores with recoding are
.500160730644 and .500128966687 at the original
endpoints. These still assume independent prime
flags at \(17e^\gamma/(4a+1)\) on final survivors.

Preserve all original costs and the deterministic
base-six replay at the original width. Charge another
1,000 seconds per new layout, one second to create
the 3 MiB random table, one upload and 9.8304
microseconds per primary square for the threshold
read. The linear model scales by \(w/102\) from
the old 102 price. Direct additionally scales by
\(C(n)/33\). All entries are projected years.

| Plan | 101 linear | 102 linear | 101 direct | 102 direct |
|---|---:|---:|---:|---:|
| Original | 534,069 | 538,995 | 1,844,965 | 538,995 |
| Smallest eligible original width | 531,022 | 531,300 | 1,003,297 | 949,610 |
| 101.25 | 535,391 | — | 389,376 | — |
| 100 then 101.25 | 531,582 | — | 386,605 | — |
| 108 | 571,084 | 570,701 | 380,723 | 380,467 |
| Recoded 96 | 508,434 | 508,093 | 323,842 | 323,624 |

Against the cheapest deterministic plans in the
table, linear pricing saves 4.254% and 4.368%
(1.0444× and 1.0457×). The corresponding extra
time allowances are 276.10 and 283.86 microseconds
per primary square. A further 629.15 microsecond
read/write would reverse both. Under direct pricing
the savings are 14.94% or 1.1756× with 695.30
microseconds of margin. Neither model is a measured
end-to-end speedup. Even the lower price exceeds
the [direct projection](prime_norm_window_queueprice.md)
of about 138,000 years. The next useful test is
whether a larger multiplier panel can support deeper
screening without losing the short square or the
proof and independent replay.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticprice.c -o /tmp/prime_norm_window_wheel_quarticprice
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticmix.py
~~~

The preceding build was reused. The ideal scout,
ideal capacity replay, full run and two analytic
checks totaled 6.02 CPU and 6.26 wall seconds on
one low-priority M4 thread, peak RSS 61,767,680
bytes. Independent analytic review required no
additional experiment. No GPU, cloud or target powers.
