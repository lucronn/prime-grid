# Does the next column need all seven carry words?

## Protocol before probing nonzero columns · December 24, 2026

The [zero strip](gfn_family_local512_carry.md) needs only six
32-bit words to emit the ordinary digits, even though the exact
intermediate state needs seven. For a public d = 484 plan form
$H=ab_m+h_m$ and test whether a **one-way** local message can
reproduce the deployed projection on every guarded square. The
sender uses its existing edge state, including the incoming
slope and parity information, before seeing the receiving
coefficients. Fix the draw table. Allow the receiver the entire
104-column strip of inverse words, original input digits there
and full input parity. Compare signals at equal H as well as at
different H. A message is charged across all communication rounds.

* Vary just the first receiving coefficient in a single row.
  Modify the 2,000-pair construction to leave its other local
  observations constant. Check every coefficient in the strip,
  predecessor support, parity and guard by a second polynomial
  calculation. Reject an overlapping support and wrong offset.
* For equal H look for a discontinuity in the fixed-point rounding
  at a first receiving coefficient common to both states. Seek an
  exact finite certificate covering all pairs, at both multipliers.
  Check its bounds independently with rational arithmetic. Require
  strictly more than $2^{192}$ distinct response functions to
  eliminate six words in this model. If this fails, report the
  demonstrated count and any ambiguity.
* Exercise the generated carry on the actual probes and feeds.
  Compare projected slopes, emitted residues and parity with the
  integer oracle. Deliberately merge the two incoming states at
  equal H and test the effect on the first two output positions.
  Verify that the zero probe masks the distinction for an example.
  Check signed cancellation of the difference on evaluating at C.
* Use one low-priority local CPU thread with public controls. Keep
  the parity and later prime search observations sealed. Even free
  edge operations missed the [paired timing target](gfn_family_local512_native.md).
  This test determines whether computing a single aggregate can
  replace the current rounding input. A representation change has
  to be assessed separately. It earns zero campaign credit here.

### Representation test after the exact-output separation

The nonzero probes distinguished all 526 pairs. In each case the
two digits changed by opposite multiples of C and one, leaving
their combined value intact. Allow a new rounding rule and keep
the same stored residue. Send two early and four late 32-bit
words. Use the early part of $ab$ in the next projection and
compensate the remainder plus the local h exactly afterward.

Check the 13-bit midpoint error contract, signed wrap and all
representable endpoints before applying the rule to any chain.
Test a different early scale on the same data, broken low and
high words, stale h and incorrect seam signs. Require identical
output pairs on the equal-H probes at the selected scale.
Use short rings with ordinary integer powering, both multipliers,
all public boundary plans, signed inverse aliases and guard
corners. Price a straightforward implementation against the
two [existing carry matrices](gfn_discovery_direct_gain.md#two-small-matrix-products).
Keep proof, recovery and verification charges and measure no
device savings from a word count.

### Packet layout before the changed-rounding replay

Set P to the product of four of the six fixed fields. Compare
the first four and the last four. Send an approximation to
$2ab/P$ rounded to a signed 64-bit integer and four late residues
of $ab+h$, scaled by the respective P cofactors. The next
projection uses the early quotient only. Reconstruct the exact
incoming integer from the residues and quotient at emission.
Try all fifteen choices of four fields in the bound. Require
two words early and four late for every choice. Compare with
a one-unit change of the quotient on a selected tie and test
the first and last four on the same inputs. Also test each
exact-output counterexample with the first four.

### Independent arithmetic after the initial packet run

The 40-bit estimator recovered all packets. The six fixed moduli
are close to $2^{30}$. A pilot summing absolute root residuals
bounded the reconstruction error by .485289 when the four late
fractions all use a single shift. Retest every bound with the
early weights rounded at 32 fractional bits after folding in a.
Extract the early level by comparing the same dot against the
two magnitude thresholds. Check the uncancelled signed width
before reduction. Test all fifteen banks with the second
implementation. Verify the covering proof by an independent
integer calculation over every shift, including small gaps.
Compare product counts with both the original and the 40-bit
packet, including the final eleven outputs.

## Result

**Seven words are necessary for the original output rule on
the local interface. Six suffice with different rounding.**
The six-word construction cuts communicated payload from 28
bytes to 24 per edge. In the most favorable of the new
[product comparisons](#work-and-reproduction) it adds 34 or
61 units per position. Keep the existing implementation.

### What the lower bound covers

Use the [parity grid](gfn_discovery_parity_grid.md) at d = 484.
Write $C=dS$, $T=\prod_{j=0}^5 q_j$ for the fixed fields,
$R=2^{32}$ and $X_i=r_i+Sb_i$ for the raw square. At a
non-wrapping position put $H_i=ab_i+h_i$ for $a=1,3$.
The emitted digit is

$$
e_i=ad r_i-C h_i+H_{i-1}=adX_i-C H_i+H_{i-1}.
$$

Require a one-way code at edge m with sender information
independent of the later probe. In particular the sender may
read its own strip of ordinary coefficients, the carry state,
the whole input parity map and all fixed draws. Both strips
use centered inverse representatives. The receiver has its
own strip of coefficients, original digits there, parity and
draws. Charge all bits disclosing the variable predecessor
across that cut. The output contract requires the two signed
digits, or their scaled residues. These results concern all
guarded square inputs in this model. Adaptive feedback,
other strips, input-dependent choices between signed aliases
as an extra communication channel, and restrictions to
reachable witness trajectories require separate analysis.

### One freely chosen receiving coefficient

Set $m=255\cdot4096+415$, $x=512144$, $y=m+1-x$.
Let $L=1875$, $k=241$, $D=C/2-2$. Use the following
nonzero support, allowing zeros at the variable slots.
The draw at every site is 32772 out of 65536.

| Left index | Left digit | Right index | Right digit |
| --- | ---: | --- | ---: |
| $A_j=256j+16$, omit $j=1\bmod16$ | $kS$ | $m-A_j$ | $v_j$ |
| $B_j=256j+143$, omit $j=0\bmod16$ | $kS$ | $m-1-B_j$ | $u_j$ |
| $A_{2000}$ | $S$ | $m-A_{2000}$ | $w$ |
| $x$ | 1 | $y$ | $r/2$ |

In each of the first two rows take $0\le j<2000$.
Choose even $u_j,v_j$ from $[-D,D]$, even $0\le w<2k$,
and $r$ a multiple of four with $|r|<4S$. Only fixed
slots are odd. All magnitudes are below $C/2$. There are
7,504 slots, so every square coefficient has magnitude
at most $1876C^2<.995ST$. The largest possible product
degree is $2(m-16)<2^{21}$.

Pairwise index sums modulo 256 are in
$\{30,31,32,158,159,160\}$. Only residue 160 meets
columns 416 through 519, from $x+y$ and $x+A_j$.
The latter reaches this strip exactly at the omitted
indices. No original digit is in the strip. The only
products involving the probe digit at y that could reach
columns 312 through 415 are $y+B_j$ and $y+m-A_j$,
again exactly at the omitted indices. The input at y is
in column 272. In particular the sender's data stay fixed
as r changes. At m a cross term with x or y would need
$B_{2000}$, which is absent. The five consecutive square
coefficients starting at $m-2$ are

$$
0,\quad 2SkU,\quad 2S(kV+w),\quad r,\quad 0,
\qquad U=\sum u_j,\quad V=\sum v_j .
$$

The [integer replay](gfn_family_carry_probe.py) checked
twelve complete polynomial squares. Restoring the term
$A_1$ damaged the receiving strip at both multipliers.
Moving the probe one place changed both designated positions.

Every even sum from $-LD$ through $LD$ is possible for
either U or V. Thus $b=b_m=2(kV+w)$ takes
$W=k(LD+1)$ consecutive multiples of four. As in the
[zero-strip argument](gfn_family_local512_carry.md#constructing-independent-incoming-values),
choose U nearest to $hC/(2ak)$ among even integers.
For $|h|\le a(kL-1)$ this fits because $C/(2k)>2L+1$.
The rounding tolerance $4/65536$ and the central draw
give $h_m=h$. At the first receiver $r_{m+1}=r$ by
construction below, so $b_{m+1}=0$ and $h_{m+2}=0$.
Consequently

$$
e_{m+1}+Ce_{m+2}=ad r+ab+h .
$$

A zero probe separates distinct H. For equal H order the
pair by b. Then $b'=b+4s$ and $h'=h-4as$ for
$1\le s\le225937$. A different $h_{m+1}$ separates
their output pairs. The original projection has a small
dependence on the representative of each field word that
lets us force this difference.

### Forcing opposite rounding decisions

Use $c_j=k_j T/q_j$ with $k_j=(3,1,5,1,1,3)$ and write
$V_j$ for the signed word of $(dr+b)/c_j$ modulo $q_j$,
divided by $q_j$. Let brackets round to nearest, ties up.
Writing the deployed projection with its exact lift level
eliminated, the argument of the floor, before the draw, is

$$
m_0(dr+b)/T+\sum E_jV_j,\quad
m_0=[2^{24}aT/C]/2^{24},\quad
E_j=q_j[2^{48}a c_j/C]/2^{48}-k_jm_0 .
$$

Start with $\delta_j$ the centered residue of $4s/c_j$
modulo $q_j$ divided by $q_j$. The target difference
$G=4s m_0/T+\sum E_j\delta_j$ must exceed $4\cdot10^{-8}$
in magnitude. If necessary, replace one $\delta_j$ by
$\delta_j-\operatorname{sign}(\delta_j)$ at $j\ne3$ with

$$
|\delta_j|>2(.6|\operatorname{center}(C,q_j)|/R+.001).
$$

Each available change has magnitude $|E_j|>4\cdot10^{-7}$
in G. Only five s have no available change. They are
39,789, 80,267, 120,056, 159,845 and 210,295. The smallest
original magnitude there exceeds $4.75\cdot10^{-8}$.
The [independent integer check](gfn_family_carry_probe_check.py)
uses the exact change of the lift level on all 451,874
cases. It used 7,545 and 8,570 changes respectively.

Target $V,V'$ at $z-\delta/2,z+\delta/2$. Set z to zero
at index 3 and the changed index if present. On all other
indices choose a common offset of magnitude at most $1/16$
so $\sum k_j V_j=b/T\bmod1$. This is possible since
their total weight is at least eight. The second sum
then equals $b'/T\bmod1$. Target the phase $ar/S$ at

$$
-32772/65536-m_0(b+2s)/T-\sum E_jz_j \pmod1 .
$$

The midpoint is now an integer up to controlled errors.
To realize these targets write $r=\sum u_i s_i$ with the
five variable cofactors $s_i$ and variable primes $p_i$.
Here the five u are inverse words, separate from the
polynomial digits in the construction. For each of the
eleven listed integer directions w in the replay use
$u_i=4w_i$. Form an eleven-column matrix with coordinates

$$
(u_i/p_i)_{i<5},\qquad ar/S,\qquad
((dr/c_j\bmod q_j)/q_j)_{j\ne3}.
$$

Center the last six coordinates modulo one. The directions
were found by reducing the scaled fixed coefficient matrix
with FLINT. Both exact rank checks use the stored integers.
For the first five coordinates target zero. For the last
five subtract the known contribution of b. Express the
target in these rows over the rationals and round each
coefficient to the nearest integer. The errors are at most
half the absolute column sums. Integral combinations preserve
all required congruences.

| a | Sum of first five bounds | Phase bound | Largest remaining bound |
| ---: | ---: | ---: | ---: |
| 1 | .066724 | $2.098\cdot10^{-9}$ | .0004200 |
| 3 | .024362 | $2.841\cdot10^{-9}$ | .0004098 |

This gives $|r|<4S$ and $|u_i|<p_i/5$. The
[physical inverse bounds](gfn_discovery_parity_check.py)
are below $.8p_i$ in these five fields, forcing those
representatives. In fixed field j the first matrix gives
a normalized magnitude at most
$.5+.3\max p_i/(2R)<.54$. Thus the following signed
reduction lies within $.5$ of a center of magnitude at
most $.54|\operatorname{center}(C,q_j)|/R+1/R$.
Here the incoming tagged word has magnitude at most $q_j$
because its own first matrix has zero input. Unchanged
targets have magnitude at most $.3125$. The crossing
inequality leaves over .001 for the changed target before
the .0005 approximation. Hence the correct representative
is forced on both sides.

As $k_3=1$, the omitted coordinate is fixed modulo one.
Its error is at most $13/2000+4C/T$, since the other
weights sum to 13. Its target magnitude is at most .25,
so this also selects its signed representative uniquely.
Putting $\eta=4C/T$, the total error on each side is below

$$
3\cdot10^{-9}+\eta/2^{25}
+|E_3|(13/2000+\eta)+\sum_{j\ne3}|E_j|/2000 .
$$

The two bounds are $7.281\cdot10^{-9}$ and
$8.414\cdot10^{-9}$ rounded up. Both are less than half
the separation. Thus the original slopes differ by one,
the next digits by C and the following digits by one in
the opposite direction. The changes are visible in the
scaled outputs.

There are $W(2a(kL-1)+1)$ distinct response functions.
Their base-two logarithms are **196.121975** and
**197.706937**. Six words have only 192 bits. The
[compiled carry](gfn_family_carry_probe.cpp) reproduced
1,056 five-position records with all signed outputs and
parities, including 526 equal-H pairs separated by nonzero
probes and two pairs hidden by a zero probe.

## Six words with a different rounding rule

For every field plan in the original parity range put
$T_j=T/q_j$, choose any four fixed primes with product P,
and set $D_0=T/P$. Use the signed centered words
$t_j=b/T_j\bmod q_j$, obtained by multiplying the ordinary
tagged transfers by $k_j/R$ in each field. Then

$$
 b/T=\lambda+\sum t_j/q_j,\qquad
 \lambda\bmod2=(b-\sum t_j)\bmod2.
$$

The original tag supplies the parity of b. Since
$|r|\le65S$ and $|X|\le.995ST$, $|b|\le.995T+65$.
Rounding each reciprocal to 40 fractional bits incurs
error at most $\sum \lfloor q_j/2\rfloor/2^{41}<.005-65/T$.
Thus the nearest integer of the specified parity to the
negated sum recovers the exact level.

Send the two signed-head words representing

$$
 Q=\left[2a\left(\lambda D_0+
 \sum t_j[2^{40}D_0/q_j]/2^{40}\right)\right].
$$

The two terms outside P have integral coefficients before
scaling. The new slope is the floor of

$$
\sum_{i<5}u_i[2^{48}a s_i/S]/2^{48}
 + Q_{\rm prev}[2^{80}P/(2C)]/2^{80}
 + \mathrm{draw}/65536 .
$$

Compute all heads before any slopes. Afterward send four
centered 32-bit words
$y_j=aD_0 t_j+h(P/q_j)^{-1}\bmod q_j$ for $q_j\mid P$.
At the ring seam negate both parts. The receiver obtains

$$
 \alpha=\left[Q/2-\sum y_j[2^{34}/q_j]/2^{34}\right],
 \qquad H=\alpha P+\sum y_j(P/q_j).
$$

The last identity follows from the residues and a unique
nearest integer. Let g bound $|Q-2ab/P|$ and M bound $|Q|$.
Use $g=.5+6\sum_{q_j\mid P}\lfloor q_j/2\rfloor/2^{41}$
and $M=6(.995T+65)/P+g$. Then $M<2^{63}-1$.
The slope magnitude is below $L_h=11{,}000{,}000$
by $3(65+(.995T+65)/C)+2<L_h$ at the minimum radix.
The recovery error is bounded by
$g/2+L_h/P+\sum_{q_j\mid P}\lfloor q_j/2\rfloor/2^{35}$.
The projection error including a carry allowance is bounded by

$$
\frac{5\max q_j}{2^{49}}+\frac M{2^{81}}
+\frac{gP}{2C}+\frac{L_h+2}{C-1}.
$$

All fifteen banks give recovery error below .317044 and
projection error below .000012806, within $4/65536$ of
the [midpoint contract](gfn_midpoint_guard.md). This
keeps $|e_i|\le C$. Evaluating $adX_i-CH_i+H_{i-1}$
at C with the signed wrap cancels the entire carry
polynomial modulo $C^n+1$. Hence repeated squaring retains
the original scale and exports the correct value.

This attains the minimum whole word count within this
local recurrence and midpoint error contract. Put U and
the probe r both at zero. Then $h_m=h_{m+2}=0$ even with
the permitted error, and the two emitted digits recover
$ab_m$. Already $W>2^{160}$ possibilities exclude five
words. In the new rule equal H can have different early
quotients. The [40-bit replay](gfn_family_carry_six.py)
merged all 526 tested pairs, changing one output pair per
example. It also passed 192 connected 32-position squares,
ordinary exports, 17,737 noncentered inverse words, 5,376
altered packet checks and 24 seam changes. The integer
oracle observed the effects of injected faults. The
format alone supplies no fault detection.

### Shorter constants and the extra sign bit

The [second implementation](gfn_family_carry_six_short.py)
uses $w_j=[2^{32}aD_0/q_j]$ and $Z=\sum w_jt_j$.
For $A=2^{32}aD_0$, $Z/A$ approximates the normalized
sum closely enough for the same parity decision. Its
magnitude is below four. For even parity choose zero below
$|Z|=A$ and two above. For odd parity choose one below
$|Z|=2A$ and three above. Apply the sign opposite Z.
The guard excludes ties. Send
$Q=[(Z+\lambda A)/2^{31}]$. Replace the final sum of
four fractions by $\sum y_j/2^{30}$. The corresponding
bounds use

$$
g=.5+\sum |q_j w_j-A|/2^{32},\qquad
g/2+L_h/P+\sum_{q_j\mid P}(q_j-2^{30})/2^{31}.
$$

The extreme recovery bound is .485289 rounded up. The
same .000012806 bound covers projection. An initial signed
96-bit assumption failed at multiplier three. Set every
$t_j=\lfloor q_j/2\rfloor$, $\lambda=-3$ and $X=Sb$.
This stays inside the guard but $Z\ge2^{95}$. With both
signs there were 180 such inputs. Signed 97 bits cover
both Z and the correction individually. The corrected
sum fits because the quotient fits. For the slope the
code splits the two operands at bit 32 with centered low
limbs, retaining the high word of the low-low product.
All fifteen banks at both multipliers across six plans
matched 126,720 scaled output words and 11,520 parity
bits. The two head calculations differed 644 times.

### Work and reproduction

Use the [earlier product prices](gfn_discovery_direct_gain.md#work-and-validation)
with common end scales omitted. Each reduction costs two
ordinary products. Charge one wide unit per 32-by-32
product with a full result. This ignores additions, control,
recentering, high-word bookkeeping, latency and memory.

| Carry per digit | Wide | Ordinary | Wide price 1 | Wide price 2 |
| --- | ---: | ---: | ---: | ---: |
| Original | 71 | 47 | 118 | 189 |
| 40-bit | 130 | 54 | 184 | 314 |
| 32-bit | 116 | 54 | 170 | 286 |
| 32-bit with optimistic paired outputs | 98 | 54 | 152 | 250 |

The new rows use 20 shared recovery products, six conversions,
nine slope products, eight late products and 27 reductions.
The first version pays 6 + 14 + 4 wide products for the
two level calculations and the head. The second pays 10.
The five variable outputs have seven terms apiece, the four
selected fixed fields three and the two other fields eight.
Grant three shared pairs on the four late residues and two
limbs of the recovered level for the last estimate. The
45-product paired finish has no checked implementation.
Even allowing all six conversions to use free small multipliers
leaves the estimate above the original. The saved payload
is one word in seven and the two-stage dependency remains.
Retire these implementations under the arithmetic test.

Use the [pinned environment](gfn_direct_sass.md#reproduction)
with assertions and Clang. Run each linked Python file
with no arguments. The first compiles the C++ checker.
These are final local M4 runs on one low-priority thread.

| Replay | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Constructed probes | 2.24 | 3.31 | 114,507,776 |
| Independent integer check | 1.43 | 1.54 | 76,365,824 |
| Six-word round trips | 2.12 | 2.29 | 77,971,456 |
| Short weights and emission | 1.17 | 1.45 | 76,808,192 |

No new candidate outcomes or accelerator trials. Credit
zero campaign savings. The [working estimate](gfn_family_intervals.md#recount-of-the-existing-schedule)
is 93,490.705158 conditional T4-years at .500089126765061
modeled discovery and proof, including independent replay.
