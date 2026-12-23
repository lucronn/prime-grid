# Folding outer weights into the two rectangular conversions

## Result · December 21, 2026

The last five fields admit a combined change. Their inverse root
products can feed the existing signed Montgomery reduction directly.
Their forward weights can scale three existing output coefficients.
This replaces ten calls to `oriented::times` per position. The
[earlier transfer](gfn_skip_both.md) moved those products to the
carry, retaining the original signed representatives. The fusion
changes representatives. The [integer check](gfn_skip_weight_scout.py)
covers guarded lifts, output residues, parity and arithmetic bounds.
Compiled costs and hardware time are open.

## Last five fields

Use the [scaled invariant and notation](gfn_skip_scale_split.md#scaled-invariant).
Let R be 2³², q a T field, m = T/q and M(z) the signed Montgomery
reduction from the existing carry. For a lower row set β = 1. For an
upper row use the existing signed fourth root β for that orientation.
Let w be the centered representative of β R⁶ / ((n/8) S m) modulo q.
This is the existing inverse root's value. Let x be the raw signed
32-bit word from the inverse and p the first conversion's projection.
Brackets below denote centered residues modulo q. X denotes the
negacyclic predecessor, including negation at index zero.

~~~text
old v = M(p [−C] + Xp + times(x,w,q))
new v = M(p [−C] + Xp + x w)
~~~

The omitted term is an integer multiple of q. The two v values
are congruent. Carry the raw word through `lift_at`, then multiply
it as a signed 64-bit product inside `correction`. This avoids
keeping five wide words live across the exchange. At bootstrap
select w from the **predecessor's logical row**, including the
511-to-0 wrap. The odd bootstrap lane must use the same fused
rule as the corresponding terminal carry. Its neighbor supplies
only the six-field projection and parity.

For multiplier a form three signed constants per T field and
orientation. The final output with its forward weight included is

~~~text
u = [β a m / R]       b = [−β C / R]       c = [β / R]
out = M(v u + h b + (Xh) c).
~~~

Here h is the corrected carry digit. Make the three wide products
directly. Both correction terms must take the same β. Keep the
logical digit parity independent of the root. The four 32-bit
constants w, u, b, c fit the same 16 shared bytes per T field as
the two eight-byte roots. All 16 rows of a carry block have the
same orientation. Precompute the lower and upper coefficient sets
for each multiplier and choose the signs when staging the block.

Across five fields the source expressions remove 30 high or low
products and add 10 wide products. This counts the paired correction
as one wide product per output plus its common cross, still used by
the first six fields. The two illustrative prices of one or two
units per wide product give 20 or 10 fewer units per carry warp.
At 65,536 ordinary warp visits that scale is 0.84% or 0.42% of
[weave's 156,153,352 direct visits](gfn_skip_weave_counts.md).
These are arithmetic sensitivities. Native scheduling, constant
loads, signed widening and occupancy determine the actual change.

## Range and lift

Let P be the old absolute p bound for each q, derived with every
S input at its three-quarter limit. Allow the full signed range
for x. The new bound is

~~~text
B(q,w) = floor((P (floor(q/2)+1) + (R/2) (|w|+q)) / R).
~~~

| T field | Lower B | Upper B |
| ---: | ---: | ---: |
| 1,085,276,161 | 727,602,216 | 792,010,654 |
| 1,083,703,297 | 827,397,051 | 781,513,123 |
| 1,074,266,113 | 879,078,219 | 917,801,188 |
| 1,056,440,321 | 675,311,304 | 788,113,931 |
| 1,053,818,881 | 926,490,233 | 700,625,813 |

The maximum in each row gives |y| ≤ 3.972804 for y = Σ v/q.
The [two-projection argument](gfn_skip_scale_split.md#short-projections-and-unique-lift)
then gives |λ| ≤ 2,154, |h| ≤ 14, first lift error below
4.609 × 10⁻⁶ and final floor error below 2.458 × 10⁻⁸. The
first projection uses the original S words. Recompute the second
projection and all v parities from the new representatives.
Changing v by q changes y by one and its parity by one. The
unique lift compensates, giving the exact same d. The bounds
apply over the existing radix strip, subject to its guard.

The checker bounds all paired additions and signed accumulators.
The sum of the five worst B values, 2,154 and 28 is 4,251,815,239,
below R. Thus any centered six-term emission with the two carry
corrections still reduces to a word of magnitude below q. In each
T row B + 28 < q, giving magnitude at most
`floor(q/2 + q floor(q/2)/R)` after the fused dot. This meets the
[original first-pair envelope](gfn_skip_layers.md#forward-and-inverse).

## First six fields

Changing just the coefficients of the first rectangle cannot
reproduce its current inverse-root outputs for all signed inputs.
For a nonzero centered root w with quotient t, the rounded product
at 1 is w. At z = floor((R/2)/|t|) + 1 the difference
`times(z,w,q) − z times(1,w,q)` is ±q. This flips parity and is
nonzero in every T field. A fixed linear coefficient and a fixed
offset fail already on 0, 1 and z. The checker reproduced this
for all 288 field, radix, degree and orientation combinations of
the two trial bases. Keep the S inverse products in this design.

All six S **forward** weights can scale the entire final row,
including λ and the two corrections. Center each of the eight
weighted constants before forming the paired rows and regenerate
both cross terms. The lower and upper members of the first forward
pair necessarily use opposite halves of the table above. The sum
of their absolute input masses is at most 8,015,948,096. Bounding
every weight by floor(q/2) therefore gives a first sum or difference
of magnitude at most 2,133,507,267. Propagating the alternating
forward recurrence from depth 1 gives peak 2,141,433,701 and
terminal input at most 1,408,639,927. The terminal half-fold cap
matches the original for each field.

This extension requires degree-dependent coefficient rows. A literal
paired table would request eight 32-bit coefficients and two 64-bit
cross terms per S field, or 288 bytes per lane across S in place of
48 bytes of forward roots plus fixed coefficients. The T-only
experiment has a smaller data requirement.

## Reproduction

Run `gfn_skip_weight_scout.py` with the [one-thread offline prefix](gfn_skip_late_weight.md).
The two timing bases and strip endpoints, each with multipliers
one and three, covered 1,024 guarded 128-position cyclic test
coordinates. The test solves the first rectangle from exact signed
coefficients, stresses both signed extremes of the raw T words,
reconstructs d by direct integer division and verifies the final
negacyclic value. The 5,120 T and 6,144 S weighted output residues
and every parity matched. Removing the back factor changed 5,080
residues. Omitting the forward weight on h or its predecessor
changed 2,540 or 2,550.

The direct inverse changed 460 signed v representatives. For fixed
new carry inputs the fused forward changed 84 T and 251 S signed
outputs relative to separate weighting. A joined replay must compare
mathematical residues and ranges at the weighted interfaces and
verify the actual output against the integer oracle. Different
last-bit floor decisions close to a midpoint remain possible.
The first scout used 1.03 user and .12 system CPU seconds. The
final run including S took 1.31 user, .14 system and 1.57 elapsed
seconds, peak RSS 75,235,328 bytes. Small range probes were additional.
