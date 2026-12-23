# Changing the arithmetic layout at a fixed fourth-power target

## Protocol before the comparison · December 23, 2026

Keep the [published 40-bit census](gfn_family_four_even_census.md),
$P=(4z^4)^{2^{21}}+1$, all odd proof components, base three,
candidate order, delivery target, 84.375-bit cost scenario,
sum of retry and primary arithmetic, checks, independent
verification, setup and screening. Do not change the set
of targets to make a coefficient divide the radix. Use
one low-priority host thread, no new labels or device.
Test whether changing layout changes the proof schedule and
whether fewer operations per square could reopen a device trial.

* Recheck the digest, seven valuations and radix equivalence on
  all 4,093,353 entries. At $s=20,21,22$ set $B^{2^s}=P-1$.
  Reproduce the first 1,048,577 proof exponent bits of the public
  balanced composite with directed bounds in each layout. Compare
  sign, odd sides, final power and counts in short rings for both
  public controls and each valuation, including a changed plain
  tail. Derive any change to the campaign cost at identical rates.
* Count the signed fields with the [current cap](gfn_discovery_parity_check.py)
  and the wider fields below $2^{31}$ for each octet transform.
  Require two independent prime inventories. For 21 fields at
  $s=20$ count how many narrow fields can be retained at each
  observed z, using the ratio-7620 comparison and a separate
  independent-midpoint test with parity, $0.995Q$ and half the
  original positions. At $s=20,22$ test a deterministic alternative
  with 22 or 6 signed fields respectively. Bound the centered
  carry and worst lift over the public endpoints before any
  cost projection. Check 20 or 5 ideal 32-bit fields against
  the all-half lower bound. Check the $s=21$ control too.
* For the wide butterfly test pre-negating the modulus, using a
  direct multiply-add and reading the two-word root with no
  narrowing. Compare the earlier [wide implementation](gfn_discovery_wide_grid.md)
  on 16-word, one- to four-level register tiles. Require identical
  residues, unsigned range, forward and inverse agreement with a
  direct polynomial test, and rejection of damaged roots under
  UBSan. Count actual sm_75 PTX sites including modulus preparation
  and root conversions, equal lane loads and stores, separately
  counting high products. Require a strict reduction in both
  directions before proposing use in a new layout.
* For the complete operation estimates use the shifted binary
  [product and operand-add prices](gfn_discovery_trits.md#work-per-packed-digit).
  Keep the same charges for all terminal and nonterminal arithmetic
  common to the two sides. Give the new schedules favorable
  bounds on carry overhead, including a comparison without any
  cost for the extra radix rotation. Also compare a fully dense
  product implementation to the paired rows, on both sides.
  Report the room for extra work and the crossover against
  the current control. A tile gain alone gives zero campaign
  credit. Require a credible full-path gain including both wide
  product prices before considering hardware. Preserve all
  primary, proof, screen and incident fees.

### Deterministic carry before the endpoint check

For 22 signed fields at $2^{20}$ and six at $2^{22}$ use
the largest allowed fields assigned alternately to T and S.
Use the [rotated recurrence](gfn_discovery_rotated_carry.py)
with centered $u_i,v_j$, a deterministic balanced-digit bound
$0.505 B$ and nearest rounding. Try to remove the second
projection row, random draw and parity by sharing one
$2^{57}$ fixed-point dot. Reconstruct the centered remainder
to 31 fractional bits and multiply by the nearest signed
15-fractional-bit representation of $aT/B$ for $a=1,3$.
Check every finite guard at the height extremes. A failed
lift retires this guard outside the certified interval.
Test at each fitting endpoint using 8- and 16-digit rings,
including zero, negative unit, half digits and random states
with seed 20261223954. Require all emitted residues and
reduced powers to agree for eight consecutive steps, and
reject an incorrect scale and a reversed wrap. Keep earlier
checkpoint, retry, reference replay and fault provisions
even if a deterministic carry might also change their cost.

### Shorter alternative after the counts

The deterministic 22 and 6 field guards fit, but a first price
check found no clear saving. The fused 21-field tile used fewer
PTX sites. Check whether 21 fields at $2^{20}$ can actually carry
the same public targets. The independent review found a possible
parity projection with 18 wide primes. Also test 19 wide primes
without tracking parity. Use the ten largest for S and complete
T with the largest eligible signed fields. In each case try the
first bank without tuning. Require conditional span risk below
$2\cdot10^{-11}$ on the earlier independent midpoint model and
prove the projection error is below $1/16384$. Test the actual
row bounds for both multiplier choices, including Montgomery
correction above the signed-word limit. Check short rings of
8 and 16 digits, two public endpoints and the matched control,
both wraps, extreme admissible coefficients, malformed lifts,
and the eight-step mixed sequence with seed 20261223983.
Use the exact signed digits to check every field. This tests
the carry independently of a long transform.

Reprice the same 84.375-bit plan at a 5% campaign reduction.
The original affine order was proved over [0.99, 1.03] only.
Outside it keep the original prefix order and replace each
class price by the running maximum. Recheck the supply loss
and both sides of the threshold with separate Decimal pricing.
Compare a dense and a paired implementation and charge the
rotated five-by-six control as well as the historical price.
Treat reductions, extra fold instructions and memory use as
open costs where the product model omits them.

### Controls after the first compiler comparison

The historical signed tiles lift negative inputs even in their
cheap stages. The current signed columns skip that lift. Compile
the generated "both" control's Base 32 inner four levels including
the actual swaps and alternating skips. Charge four such blocks
in each direction and leave the edges, scales, root decoding and
terminals at their original tariff. Compare the ordinary fused
form with a variant that delays a sign adjustment where the next
use permits it. Require the same exact output representatives at
each tile boundary. Also compare a whole-block substitution for
both sides against charging only a differential on wide fields.
Check wide rounding at prices one and two and range from free
to fully charged virtual moves. Use this to decide whether to
invest in a complete transform. These are instruction models.

Separately check connectivity on short rings, including a
terminal using centered residues, on the current two mixed banks.
Compare a direct modular recurrence against the actual unscaled
negacyclic convolution. Test a damaged twist and a missing
correction in the S terms. Check the signed accumulator budget
for all octets, and the range of the rotation denominators for
the surviving z. Include the B = 0 modulo q case.

## Results

The three layouts give exactly the same candidates, proof
exponents, squaring count and triplings. Changing the radix
alone saves zero tests. The best interior instruction model
for the mixed layout saves 3.06154% per square before several
extra costs. The gain disappears when a high product costs
the same as a wide product. Keep the existing campaign estimate
and defer device testing of this design.

### Proof and capacity

With $B_s=(2z^2)^{2^{22-s}}$, the exponent of two in
$B_s^{2^s}$ is $(2+4v_2(z))2^{21}$ for all three s. Dividing
by the same $2W$, where W is the odd proof component, gives
the same main exponent, odd side exponents and plain suffix.
The [inventory and pricing replay](gfn_family_four_repack.py)
checked the identities on all 4,093,353 live z. Nine reduced
fixtures covered the two public composites and all seven
valuations. They agreed on 57 side exponents per layout.
Directed bounds agreed on the first 1,048,577 proof bits of
the balanced control. Plain suffixes span 4,194,303 through
54,525,951 squares. The same 40-bit screening results serve
every layout.

| s | Signed / wider fields for octets | Deterministic fields tested | Minimum $Q/B^2$ | Bound on absolute d over T |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 118 / 376 | 22 signed | 25,489,245.60 | 0.011570 |
| 21 | 64 / 185 | Current 11 signed use a conditional guard | | |
| 22 | 37 / 87 | 6 signed | 2,363,736.17 | 0.453495 |

The [balanced carry](gfn_family_four_repack_carry.py) uses
$J^n=-I$ for the signed shift, $Q=ST$, and stores an image
whose decoded value is $B/S$ times that image. To restore an
ordinary vector x, start with $f=SJ^{-1}x$. Twice compute
$h=\operatorname{round}(f/B)$ and replace f by $f-Bh+Jh$.
The digit bounds after the two passes are $B/2+S$ and
$B/2+1+S/B$. The latter fits $0.505B$ throughout. One pass
missed this bound on 852 of 1,368 imports. Two passes passed
all of them. The two layouts passed 1,280 updates with
215,040 emitted residues. Four short-layout carry choices
differed from exact nearest rounding by one while preserving
the decoded result. The test includes restart after each
square, a wrong wrap and a wrong scale.

At $s=20$ the coefficient at degree $n-1$ with all digits
$B/2$ is $nB^2/4$. Even $(2^{31}-1)^{21}/B_{\min}^2$
is only 172,007.17 against 262,144. The 21-field version
needs a different guard. At ratio 7,620 the maximum signed
counts are 4, 3, 2 for 292,099, 2,821,755, 979,499 candidates.
With parity and the 3,781 cutoff they are 5, 4, 3 for
422,391, 2,899,523, 771,439 candidates. Use one bank per
variant covering the whole list.

### Mixed carry and terminal

The [21-field implementation](gfn_family_four_repack_mixed.py)
uses the ten largest fields for S. The remaining eleven form
T. For parity flag b in {0,1} take $M=65536/(1+b)$. With
$S_i=S/s_i$, and $T_j=T/q_j$, choose small factors $\kappa$
so that each normalization can be absorbed into a square of
the input scale. Let $c$ be the signed convolution. Compute

$$
k=\sum_i u_i(1+b)\kappa_i S_i,\qquad (J-B)k=Jc\bmod S,
\qquad d=(Bk+J(c-k))/S.
$$

Use centered residues $v_j=d/F_j\bmod q_j$ with
$F_j=\kappa_j((q_j-1)/M)T_j$. Then $Md+\sum_j\kappa_jv_jT_j$
vanishes modulo each $q_j$. Dividing by T gives an integer
$\alpha$. Every field is 1 modulo 65,536, so

$$
\alpha=\operatorname{center}_{65536}\left(\sum_j\kappa_jv_j+M\beta\right),
\qquad Md=\alpha T-\sum_j\kappa_jv_jT_j.
$$

Here $\beta=0$ without parity. Otherwise k and B are even,
so $d\bmod 2=Jc\bmod 2$. Only diagonal terms contribute to
the convolution parity. The bound on $\alpha$ makes the lift
unique. For multiplier a equal to 1 or 3, approximate
$aT/(MB)$ with 32 fractional bits and the remaining
coefficients with 48. Emit $ad-Bh+Jh$ with h obtained from
the common projection and 13-bit midpoint draws.

| Wider / signed | 19 / 2 | 18 / 3 with parity |
| --- | ---: | ---: |
| Minimum $Q/B^2$ | 9,393.7795 | 4,930.8524 |
| Conditional span risk bound | 1.525591e−11 | 1.999293e−11 |
| Bound on absolute d over T | 0.495005 | 0.995018 |
| Maximum absolute lift | 32,458 | 32,617 |
| Projection error bound | 0.000022559 | 0.000021693 |
| Carry height | 6,267,224 | 6,612,693 |
| Largest transfer / output bound over $2^{32}q$ | .677412 / .808947 | .831437 / .757779 |

These risk bounds use the [independent midpoint model](gfn_midpoint_guard.py)
over $2^{20}+683$ states with half the control positions. The
model assumes independent draws. No probability claim about
a particular generator follows. For each bank 384 updates
and 12 boundary panels passed 99,792 residue checks and 4,752
altered lifts. Reversing the active carry wrap changed the
answer in 341 and 345 cases. A separate parity implementation
passed 312 updates, 8 edge panels and 80,640 residues.

The [terminal replay](gfn_family_four_repack_terminal.py) found
a signed overflow at $q=2,114,977,793$. Put every input at
$(q-1)/2$ and use root 1,854,999,514. The uncorrected weighted
word 1,187,478,036 gives a coefficient of
9,908,496,626,360,516,608. Even with centered inputs, two
siblings can sum to 17,892,524,242,612,781,056. Center the
four wrapped inputs too, and reduce each sibling separately.
Then each partial sum is bounded by
$8\lfloor q/2\rfloor^2<2^{32}q<2^{63}$. Compare the high
word against the correction thresholds before subtraction to
avoid signed overflow. For S, weight input i by $B^{i\bmod 8}$,
use twist $t/B^8$ in the octet and subtract exclusive prefixes
from $t\sum c_i/(t-B^8)$ in those weights. Undo the weights
at exit. Use the ordinary square if q divides B.

Each B is an eighth power in these fields because 2 is a
square. A singular denominator requires $2^{24}\mid q-1$.
The two possible fields, 2,130,706,433 and 2,113,929,217,
passed all 4,093,353 full-length denominator checks each.
No S field divides a live B. Ten constructed aligned cases
also passed. At lengths 16, 32 and 64 both banks together
passed 144 connected squares and 112,896 residues against
independent convolution and direct modular powering. All 180
altered twists and 180 missing prefix corrections changed the
result. The replay inserts the missing long-layer normalization
explicitly. Full-length execution remains open.

### Arithmetic comparison

The [first fused tile](gfn_family_four_repack_tiles.py) uses
a pre-negated modulus, two separate root loads and an unsigned
low multiply-add. On 21 wide planes and 17 levels in each
direction it reduces the static arithmetic count from
4,285,661,184 to 3,757,178,880. The [signed differences](gfn_family_four_repack_signs.py)
variant emits $x-y$ for a subsequent unweighted input and
recovers its residue by taking the unsigned minimum with
$x-y+q$. In the inverse direction, negate one weighted child
where this makes the next weighted argument an addition.
The schedule consumes all signs inside the tile. It saves
12 forward and 8 inverse sites per four-level tile, reaching
3,647,078,400 in the same all-wide illustration. Both forms
use 748,683,264 low and 374,341,632 high products. UBSan runs
checked 86,016 forward, inverse and round-trip positions each.
Omitting the signed input rule or a child sign produced
14,272 and 9,408 mismatches.

The [matched price calculation](gfn_family_four_repack_price.py)
uses w from 1 to 2 per wide product and f per operand add. For
each allowed terminal $D=2,4,8$ the shifted field price is

$$
(s-\log_2 D)(3.5+2f)+0.5+5+3/(2D)+(D+1)w/2.
$$

A two-column group of r rows costs $2rw$ dense or
$(r+1)w+2rf$ paired. Charge a remaining column directly.
The dense and paired carries for the rotated control are
$53+106w$ and $53+71w+82f$. The mixed ones are $98+306w$
and $98+177w+282f$. Ten S rotations replace two groups
of five. Give them equal prices and waive extra input scales
and rotations in the deterministic alternatives. At $f=.5$
the 22-field and 6-field deficits are 2 to 55 and 58.84375
to 60.09375 per respective digit using the best groups.
With free adds, 22 fields gain 42 at w=1 and lose 10.0625
at w=2. Six fields still lose at least 48.6953125.

The apparent 21-field allowance at $f=.5$ is 99.6875 or
69.1875 per short digit at w=1 or 2. The early signed
comparison used an older negative-input correction. The
current generated Base 32 block with fused inverse layers
two and one uses 526 sites including 224 products, 32 of
them wide and 32 high, plus 32 virtual moves included in
the 526. The sign variant uses 622 sites with 192 products,
64 of them high. Give a move m times the add cost and a
high product price one. Replacing 16 interior levels on both
sides gives signed price $C=89.75+8(w-1)+4m$ and unsigned
price $U=101.75$ per field word. For k wider fields and
initial allowance A the new room is $A-k(U-C)+C-72$.
Edges, terminal and memory costs still use the old model.

| w | m | 18 wider fields | 19 wider fields |
| ---: | ---: | ---: | ---: |
| 1 | 0 | −98.5625 | −110.5625 |
| 1 | 1 | −22.5625 | −30.5625 |
| 2 | 0 | +22.9375 | +18.9375 |
| 2 | 1 | +98.9375 | +98.9375 |

The extremes follow by checking all row-price switches.
Break-even w for 18 / 19 wide fields is 1.811214 / 1.853764
with free moves and 1.189869 / 1.236004 with charged moves.
The best case saves 98.9375 of 3,231.625 units, or 3.06154%.
Charging high products at w removes another $8(k-1)(w-1)$,
leaving a deficit everywhere. Independent arithmetic reproduced
these crossings. The model excludes extra wide centering,
separate sibling reductions, changed rotation work, register
pressure, root traffic and launch costs. It gives no measured
GPU speedup.

### Campaign sensitivity

The fixed 84.375-bit case with the width screen and 0.9% step
premium buys 1,550,678 jobs and 3,089,169 retry grants over
356,472,542,425 windows. Primary arithmetic, retry arithmetic
and other fees cost 86,990.068247, 592.822707 and 4,914.942445
conditional T4-years. The sum is 92,497.833398. Step prices
can rise by 1.133637% for parity with the incumbent and
0.066183% for a 1% campaign saving.

For 5%, the target is 88,816.169900 T4-years. Outside the
original order certificate, cap each of the 337 prices by
charging the maximum through that row. The active affine
rows give a lower bound on this envelope at every price.
Solve for the last affordable price, update the active rows
and repeat until equality. Eight rows increased, at most
424.14815 ms each. The packing debit stayed at ten jobs.
Rational pricing left 484.237 ms of slack at step factor
0.966585338901265, with the next tested price $10^{-14}$
higher over budget. An independent Decimal census bracketed
the threshold. This requires a 4.203633% cut from the
0.9% case. The 5% comparison is a sensitivity check.
The sign trial fails the two-price test even for break-even.
Keep 93,490.705158 conditional T4-years at .500089126765061
modeled discovery and proof. The proposed layout earns zero
campaign credit.

### Replay

Use the [census outputs and environment](gfn_family_four_even_census.md#replay).
The PTX scripts use the existing Clang 22 sm_75 frontend.
Run one low-priority process at a time.

~~~sh
python -B gfn_family_four_repack.py live.bin ranks.bin check-ranks.bin
python -B gfn_family_four_repack_mixed.py live.bin
python -B gfn_family_four_repack_terminal.py live.bin
python -B gfn_family_four_repack_tiles.py
python -B gfn_family_four_repack_signs.py
python -B gfn_family_four_repack_price.py
~~~

On the M4 the six replays used about 11.67, 2.42, 2.67,
2.20, 2.10 and 2.68 CPU seconds respectively, with peak
resident memory below 229 MB. These are host verification
costs. No accelerator or candidate campaign was used.
