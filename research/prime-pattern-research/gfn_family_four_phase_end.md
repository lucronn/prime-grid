# Can changing five inverse layers remove the final root products?

## Protocol · December 23, 2026

The [one-butterfly rank test](gfn_family_four_rootshift_native.md)
fixes the surrounding wires. Allow independent multiplicative
changes of scale on the five layers from the final 32-point
block to the carry. Keep the input and output values fixed.
Check all eight degrees, eleven fields and four public radices
used by the earlier test. Work on a single low-priority CPU
thread with the existing published data.

* Allow an arbitrary common scale at each sum and difference
  butterfly. Charge a field product for each nonunit edge
  modulo signs. Treat routing, reductions, changes of signs
  and access to constants as free. Count both partners of a
  warp exchange, 32 field words, before packing. The current
  generic path issues 96 products in this count, including
  the scheduled identity products.
* Extend the [five-layer count](gfn_discovery_phase_common.md)
  to the geometric scale on the final outputs. Prove a lower
  bound and try to attain it. Check any proposed witness
  independently by applying the resulting inverse transform
  to every basis vector and dense signed data. Test scale,
  sign and order errors, and compare all unweighted optima
  with the previous calculation.
* The [schedule test](gfn_family_four_rootshift_native.md#where-a-joint-change-could-help)
  requires 83 net units per inverse warp for the 1% system
  sensitivity when savings are uniform. First test proportional
  scaling by the previous 123 units per 16 final products.
  Check how much additional reduction would be needed on
  other instructions. Use actual branches and both multipliers
  on the three-pair control for schedule sensitivity where
  possible. A product count cannot measure elapsed time.
  Keep every candidate and all proof and retry charges fixed.
  Prefer a different network if diagonal rescaling alone lacks
  sufficient upside. Report useful smaller changes separately.

### Follow-up after the scalar optimum

The scalar optimizer gives 32+46 paid edges per 32 variable
words. Test whether a single logical mask on the paired
lanes can reach 39 issued products. Require the same left
and right product sites on both lanes using the original
register order. If a counting obstruction rules out equality,
seek a matching construction at 40. Test the same labels
on the first five forward layers, which apply a degree
weight common to each 32-word block. Price coupled inverse
and forward savings as well as the inverse alone. Treat
the two directions and their distinct multiplier values
separately in arithmetic checks.

## Result

The [exact calculation](gfn_family_four_phase_end.py)
found a common schedule with **40 product sites instead of
48** in each direction. A second schedule reaches **39** if
the two lanes may use opposite arms at a site for free. The
latter cuts the product count by 18.75% within five layers.
The estimated peak saving falls to .08046% over a complete
interval once the model charges even optimistic corrections.
These are algebraic schedules with free table access. I
would retire changes to this diagonal scaling alone.

### Boundary conditions

The first five binary layers connect 32 positions all
having the same degree $i\bmod 8$. The exchange between
layers zero and one preserves these low bits. Use the
[base and step](gfn_discovery_rotated_wings.py) $B,C$
per field. The forward factor $w=B C^i$ on both inputs
of every layer-one butterfly commutes with the initial
linear transformation. On inverse output the common factor
is $u=(B^2 C^i)^{-1}$. Thus test two natural length-32
transforms with one boundary scale $A$, respectively
$w^{-1}$ and $u$. In each of the 320 variable cases
(4 radices × 5 fields × 8 degrees × 2 directions),
$A^{64}\ne1$. In all 384 fixed cases $A=1$.

Use a primitive 64th root $r$. Work in the multiplicative
group modulo signs. Label zero means unity, angles 0 through
31 stand for powers of $r$, and 32 through 63 for the same
powers times $A$. For a split at layer $l=0,\ldots,4$ with
stride $s=16/2^l$, group $g$ and shared new label $z$,
use the factors

$$
z/x,\quad z r^{s(1+2\operatorname{rev}_l(g))}/y
$$

on inputs with labels $x,y$. Initial labels are $A$, final
labels one. In reverse, take the two reciprocal factors
after the sum and difference. Intermediate labels cancel,
so the forward output is the ordinary evaluation divided by
$A$ and the inverse is the unnormalized inverse multiplied
by $A$. Count a product when a factor differs from both signs
of unity. Quotienting by signs prices the circuit. The
arithmetic checks retain the signs of the actual powers.

### Exact scalar minimum

A free edge fixes the ratio of neighboring labels. Connected
components of free edges touching neither boundary can be
translated to one of the anchored cosets without losing a
free edge. The final layer has fixed labels, so the costs
separate by the parity $p$ of the input position. All
internal shifts are even. The anchors for each parity are
in the cosets of $A$ and $r^p$ modulo even powers and sign.
Thus at most two cosets of 16 labels suffice. On fixed
fields the earlier [unweighted proof](gfn_discovery_phase_common.md)
applies, with optimum 31+46. On variable fields the
minimum is **32+46**.

Use additive notation for exponents inside the cosets.
Let $D$ be four minus the largest multiplicity in a list of
four labels. Use bits $a,b,c,d$ and the same indexing as
the unweighted calculation. Write $X_{ac}[b]$ at layer
one, group $a$, offset $4b+2c+p$. Write $Y_{ac}[d]$ at
layer two, group $2a+d$, offset $2c+p$. For each $b,c$
the two layer-zero stars cost

$$
\sum_{t=0}^1 D(A,A+16,X_{0c}[b]+8t,X_{1c}[b]+24t).
$$

Here $A$ denotes the external label. For each $a,d$ put
$j=1+2a+4d$. The two layer-three stars cost

$$
\sum_{k=j,j+8}D(Y_{a0}[d],Y_{a1}[d]-2k,pk,p(k+16)).
$$

In cell $(a,c)$ an internal edge is free precisely for
$X_{ac}[b]=Y_{ac}[d]+4bj$.

* For even parity the two fixed labels in each last star
  coincide. Choosing zero there can always attain the minimum
  since $D(x,y,0,0)=2-[x=0]-[y=0]$. The two c values now
  separate. Given four X labels each Y is just a mode of
  $(X_{ac}[0], X_{ac}[1]-4j,2cj,2c(j+8))$. The checker
  enumerates $32^4$ X choices per c and obtains 13 and 19.
* For odd parity project out the exponent bit 16 in each
  coset. The two star sums are invariant under this change
  on either argument. Indeed $D(a,a+16,x,y)$ equals three
  minus one if either projected label matches the anchor,
  minus another one for $x=y$. In the two stars the relative
  shift changes by 16, so their equality bonuses together
  depend only on the projections. The checker verifies every
  table entry. Each middle cell can realize all projected
  equalities up to three. Fewer than four form a forest on
  two X and two Y labels, so choose the lost bits along its
  edges. Four form a cycle with defect 16. Any three work.
  Cells have independent lifts. Eliminating Y pairs with
  min-plus multiplication and then the two intermediate X
  pairs gives 46. Reconstruction checks the lifts and all
  160 original edge costs together.

### Why a common logical mask needs 40

A 39-site schedule would have to attain all 78 scalar
products with every site paired. In the even $c=1$ case
there are 128 optimal X quadruples. Choosing zero at layer
three preserves all decisions through layer two. All
minimizing layer-zero and layer-two labels are tied modes of
the lists above, so no tie can be ignored. The layer-one
left and right decisions on the two lanes must agree. The
upper forward lane permutes $b$ by XOR 1. Inverse lanes
match directly. There remain 32 possible X quadruples for
forward and 64 for inverse. Requiring even the counts to
agree at each paired layer-two site leaves zero in both
directions. This obstruction assumes the same logical arms.

The explicit 40-site labels give these common masks, in
forward order. Digits 1 and 2 mark each logical arm and 3
marks both. The [register replay](gfn_discovery_phase_common.py)
checks both directions through the exchange.

~~~text
22222222  33233323  00202222  22212022  02202222
~~~

Permitting lane-dependent arm swaps gives an exact 39-site
schedule with 10, 8, 8, 8 and 5 products. This time only
the counts have to match. The driver includes both witnesses
and checks the scalar optimum separately. Each case uses
the 32 basis inputs and two dense signed inputs. Against
direct integer matrix evaluation all **1,148,928 words per
direction** matched. All 320 omitted external scales and
1,408 sign or order errors were detected. Unit factors on
a scheduled product site can still use that site.

## What signed arithmetic costs

Take $q=1,085,276,161$ in the variable group, $h=\lfloor
q/2\rfloor$, $4h\ge2^{31}$. Grant every treated arm the
ideal bound $h$. A treatment is a product or a unit correction.
Use additive radius bounds on signed sums and differences,
including centered biased pairs. An untreated arm of radius
at least $2h$ needs a treated partner. Its sum radius is at
least $3h$, forcing both descendants to receive treatment
before their next addition. These are bounds in the stated
model. More detailed joint input constraints can change them.

* Forward, first use entry radius $q$. Of 16 gates at
  level $j$ let $s_j$ receive one skipped input. Then
  $s_{j+1}\le2(16-s_j)$. Maximizing their sum permits 57
  skips. With the tighter carry entry allow the first level
  16 skips independently and optimize the remaining four,
  giving 62. The initial common factor ensures at least one
  product per first gate and every first output still has
  radius at least $2h$ under the idealized lower envelope.
* Inverse, the original [inherited radius](gfn_skip_layers.py)
  of 2,073,021,350 at the first join plus $h$ exceeds the
  signed limit. Its outputs must be treated, as must the
  last outputs for carry. On the three intervening levels
  $a,b,c\le16$, $b\le32-2a$, $c\le32-2b$, permitting 36
  skips. Dropping the entry or exit contracts requires
  another calculation.
* For a specific mask the checker tracks all 16-bit sets
  of gates receiving one skipped input. From each set form
  the next eligible set using the actual unweighted edges
  and predecessor indices. Any subset of it is allowed in
  the relaxation. A maximum over supersets gives the best
  preceding score. This grants separate decisions on each
  wire and uses the original forward entry. The 40-site
  witness needs at least 109 forward and 139 inverse
  treatments per pair of lanes. With free swaps the counts
  are 111 and 136.

At three units per product and two per unit correction
the price is products plus twice treatments. The existing
forward block charges 48 products and 8 corrections per
lane, the inverse 48 and 16, hence 160 and 176 units.
The following scenarios deduct the indicated units from
the two active warp roles and recompute the 142 epoch
maxima on both compiled multipliers. In the spacing columns
one unit is valued at $123/48$ from the
[previous measured instruction fields](gfn_family_four_rootshift_native.md).
Use the largest interval denominator in each column.
This linear tariff holds unrelated scheduling and memory
costs fixed. Compiled issue spacing can change elsewhere.

| Scenario | Inverse units saved | Forward units saved | Aggregate visits saved | Peak visits saved | Aggregate spacing saved | Peak spacing saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 39 inverse, ignore corrections | 27 | 0 | .84917% | 1.60371% | 1.00424% | 1.52532% |
| 39 both, ignore corrections | 27 | 27 | 1.69834% | 1.62662% | 2.00848% | 1.92801% |
| 40, count corrections | −3 | 11 | .25161% | −.16886% | .29755% | −.20014% |
| 39, count corrections | 1 | 10 | .34596% | .06788% | .40914% | .08046% |
| Independent best bounds | 13 | 18 | .97497% | .78743% | 1.15302% | .93333% |
| Also grant compact entry | 13 | 23 | 1.13223% | .79167% | 1.33899% | .93836% |

The last two rows allow the product and treatment minima
to occur together and use a common tariff across fields.
Even the relaxed entry misses the 1.2031% sensitivity on
peak spacing. The 39-site circuit would also pay for
some arm exchanges. An advance here would need to change
the range contract, the cost of products or the network
itself. No timing or discovery gain is assigned.

## Reproduction

Use the [host prefix](gfn_family_four_flags.md#reproduction).
The first command includes the direct field tests and
treatment limits. For the second supply the compiled
[three-pair control](gfn_family_four_rootshift_native.md#reproduction).
It verifies the seven kernel signatures and both physical
dispatch slots before applying the discounts.

~~~sh
probe gfn_family_four_phase_end.py
probe gfn_family_four_phase_end.py --control pilot/balanced_control
~~~

The complete run used 2.11 CPU / 2.12 wall seconds on
one low-priority M4 thread, peak RSS 114,163,712 bytes.
Exploratory checks extra. No GPU, cloud or new labels.
