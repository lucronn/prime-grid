# T4 transfer audit and a single word for the two sibling corrections

## Protocol · December 23, 2026

Check the [priced B kernel](gfn_family_column_middle.md)
against the [quadratic preweight](gfn_family_four_sign_preweight.md)
and [host vector comparison](gfn_family_four_sign_vector.md).
Inspect the exact archived middle kernel. Separate its costs
from the additional work of filtering five signed planes.

Test replacing the two correction constants of the
[rotated joint scan](gfn_discovery_rotated_joint.py)
by one quotient, retaining the existing wrap root. Charge
the dependency and arithmetic changes, check the signed
32-bit bounds and compare the two output arms after undoing
the inverse join on physical roots and the previous grid
fixtures. Use anchored prefixes and the same signed Montgomery
finish. Check independent filter identities and incorrect
coefficients. One low-priority offline CPU thread, no new
prime outcomes or device jobs.

## Which work the T4 bill already includes

The [confirmed B price](gfn_family_column_middle.md#independent-subtraction-and-sensitivity)
of 5.269105334318 ms per eligible mixed step uses the
[aligned scalar grid](gfn_discovery_parity_grid.md). Its radix
is a multiple of the product of its five variable fields.
In each of those fields the radix reduces to zero. In the
notation of the [signed filter](gfn_family_four_sign_rotate.md#rotation-and-inverse),
$(J-\delta)K=JC$ would just give $K=C$ there.
The scalar carry uses its own parity and reconstruction.
The **9,098,240 modular and 9,175,040 wide products** removed
by the preweight comparison are relative to a different host
filter. Subtracting them from B would remove work absent
from that baseline.

The [audit](gfn_family_four_sign_device_delta.py) pins
the B confirmation's gfn_reuse_transform.cuh through the
[archive index](gfn_family_packet_stream.py). The middle
kernel both at lines 852–878 loads one field row, performs
two four-level runs and a wrapping split, runs the terminal,
then reverses the two four-level runs. Lines 188–227 use
two triangular dots, shared signed Montgomery finishes,
a sum fold and a weighted difference. There are 36 wide
terms and four wrapped inputs per octet. In contrast the
[host vector terminal](gfn_family_four_sign_vector.h)
reduces the two parts of each unsigned dot before a wrap.
The GPU kernel already uses signed high halves, low products
and reductions folded into adjoining operations. Its
rounded multiplier uses a centered root and 32 quotient
bits. The host uses four-lane NEON, a positive root and
31 quotient bits. A 29.115% M4 improvement over the prior
host approach supplies no T4 timing ratio.

### A wider range for the host arithmetic

The [host proof](gfn_family_four_sign_vector.md#an-exact-four-lane-butterfly-on-this-field-set)
uses $q\ge1050000000$. The old scalar bank spans
810,024,961 through 1,103,626,241. The same $1.5q$
invariant still holds for its 64 fields. Write $R=2^{32}$,
$K=2^{30}$, $L=R/2$ and $m=\lfloor3q/2\rfloor$.
In rounding bin j the centered result is $x-jq$.
Take the endpoints of
$$
[-m,m]\cap[jK-K/2,jK+K/2-1],\qquad -2\le j\le2
$$
to get the exact maximum magnitude H of the center.
The NEON rotation magnitude is bounded by
$T=q/2+mq/R$ from rounding its coefficient and its
product. Exact rational comparisons in each field give
$$
H/q<.662784,\qquad (H+T)/q<1.445682,\qquad 2H/q<1.325567.
$$
Thus every inverse sum or difference stays inside the
rotation's input interval, and both directions stay
inside signed 32 bits. Each $8q^2$ unsigned terminal
bound fits 64 bits. This only extends the arithmetic
argument. The current NEON constructor enforces the
narrower field range. The archived scalar path also
has its own normalization and signed output contracts.

## One quotient for two sibling corrections

Consider a **signed** implementation using the
[anchored joint terminal](gfn_discovery_rotated_joint.py)
and [its signed range proof](gfn_discovery_rotated_joint_bounds.py).
This comparison applies only to the five filtered fields.
A full port also needs the preweighted forward lanes,
quarter-dependent inverse weights, parity and quadratic
carry. The following change reuses the same lane tables.

Write $J^8=\pm t$, $w=t/\delta^8$, and take $\delta\ne0$
and $w^2\ne1$ by the [filter conditions](gfn_family_four_sign_preweight.md#a-scalar-filter-in-each-quarter).
Let X and Y be the folded totals of the sum and difference
of the two signed dots after Montgomery finish. Undoing
the join gives child totals $(X+Y)/2,(X-Y)/2$. The
two correction constants previously stored were
$$
a=\frac{w}{2(w-1)},\qquad b=\frac{w}{2(w+1)}.
$$
The low and high joined corrections are $A=a(X+Y)+b(X-Y)$
and $B=a(X+Y)-b(X-Y)$. Store just the rounded quotient
of $c=w/(w^2-1)$ in place of the pair. The existing
[batch inversion](gfn_discovery_rotated_native.py)
already forms c as its unhalved ratio. Keep w from
the earlier dot calculations and compute
$$
T=wX,\qquad A=c(T+Y),\qquad B=w(A-X).
$$
Indeed $A=(w^2X+wY)/(w^2-1)$ and
$B=(wX+w^2Y)/(w^2-1)$. Subtract the separate anchors
and use the prior relative prefixes. The final high arm
multiplies by $1/t$ since the octet preweight affects
only the wrap. Both children on a reversed split acquire
the same additional square scale, which commutes with
this linear correction.

### Signed range

For one filtered field put $h=\lfloor q/2\rfloor$,
$F=K/2+2|K-q|$. The anchored scan bounds both totals and
anchors by F, every relative prefix by $2F$. The original
signed rounded multiply with input magnitude at most x
has magnitude at most
$$
P(x)=\left\lfloor(Lq+xh)/R\right\rfloor .
$$
This uses $|\mathrm{round}(Rr/q)-Rr/q|\le h/q$ for a
centered root r in an odd field. The quotient word
recovers r exactly by rounded multiplication by $q/R$.
Bound the successive products by $P(F)$,
$P(P(F)+F)$ and $P(P(P(F)+F)+F)$. Over all five fields
the maxima are 613,382,400, 690,878,834 and 700,669,948.
The largest bound before folding the anchor subtraction
is 1,260,609,534. After folding it the final subtraction
costs at most $3F\le1,730,150,394$. Both fit signed 32 bits.
The [existing inverse bounds](gfn_skip_layers.py) then apply.

### Cost at the warp

At $2^{21}$ words there are 131,072 terminal pairs per
field. For the five fields, 20,480 warps of 32 threads
access consecutive indices because the start is the
row number times 256 plus the thread index. In a separate
aligned correction plane, one 64-bit pair load per lane
requests eight 32-byte sectors per warp. A single 32-bit
quotient load requests four. The initial size and logical
requests both fall from 5 MiB to **2.5 MiB**, saving
**81,920 sector requests** per signed square in this
layout. A packed program must change the record stride
and keep the root banks aligned to realize that count.

| Per terminal pair | Two words | One word |
| --- | ---: | ---: |
| Correction bytes | 8 | 4 |
| Rounded high halves to expand the records | 2 | 1 |
| Rounded high halves inside products | 2 | 3 |
| Low products inside products | 4 | 6 |
| Scalar adds or subtracts through anchor removal | 6 | 4 |
| Dependent modular product levels after totals | 1 | 3 |

This trades 1,310,720 additional low products for the
same number of scalar additions and one fewer word per
pair. High-half counts are equal. Instruction fusion,
keeping w live, occupancy, caching and the longer
dependency can change the outcome. A full 2.5 MiB of
uncached traffic at 320 GB/s corresponds to 8.192 µs,
about .1555% of the B price as a scale comparison.
B itself has no correction plane. Assign zero campaign
credit pending a matched implementation.

## Replay

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
and [B confirmation archive](gfn_family_packet_stream.md#replay-and-decision).

~~~sh
probe gfn_family_four_sign_device_delta.py
~~~

For each of five fields use six root positions per
quarter, both signs and all eight previous input labels.
Use all four sign choices at the coordinatewise dot
bounds and one seeded pair of dense child squares.
The [integer replay](gfn_family_four_sign_device_delta.py)
matched the two-word outputs modulo q on 9,600 pairs.
It undid the inverse join and the input scales, then
checked $(J-\delta)K=JuC$ directly at all 153,600
coefficients with $u=(S-1)^k$. A separate input
$X=1,Y=0$ detected 9,600 deliberately incorrect ratios.
One low-priority M4 thread took 1.19 CPU / 1.21 wall
seconds, peak RSS 77,594,624 bytes.
