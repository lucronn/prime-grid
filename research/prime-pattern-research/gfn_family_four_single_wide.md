# Can one wide transform field replace the parity plane?

## Protocol before checking the carry · December 23, 2026

Keep $C=4z^4$, $n=2^{21}$ and eleven fields. An exploratory
product check gave a minimum last modulus of 2,107,605,214
at $Q/C^2\ge10{,}900$ when retaining the ten largest
[native fields](gfn_skip_layers.md#signed-range-certificate).
Check the two [wide fields](gfn_family_four_repack.md#mixed-carry-and-terminal)
2,113,929,217 and 2,130,706,433 against the more conservative
[13-bit midpoint](gfn_midpoint_guard.md) threshold of 10,953
before choosing a bank. Keep independent draws and the
$0.495Q$ radius on the unmultiplied coefficient.

* Put the wide field in the six ordinary columns. Use the five
  smallest retained native primes for the rotated columns.
  Check the projection and signed transfer bounds with centered
  words, including a stress case for passing uncentered transfers
  unchanged. Test both scalar choices at the public endpoints
  and verify the exact lift without a parity bit. Keep the
  existing proof, checkpoint, recovery and screening budget.
* Compare the published interior block counts with the parity
  operations removed from the [rotated carry](gfn_discovery_rotated_emit.py).
  Try both move prices and both high-product prices in the
  [matched tile calculation](gfn_family_four_repack.md#arithmetic-comparison).
  Credit both byte loads and the byte store separately. Require
  savings at both high-product prices before pursuing integration.
  Give the wide path free extra centering, boundary and terminal
  work for this diagnostic. Avoid any device-time inference.

Use [the offline replay](gfn_family_four_single_wide.py) on one
low-priority CPU thread. Use only published constants and
synthetic carry inputs.

## Capacity and signed words

**One substitution covers the centered range.** With a
high product priced like a wide product, the estimated extra
interior cost exceeds the parity credit by 1–5 units per digit.
The direct substitution also overflows an existing transfer
on a valid box of input words. Defer integration at these prices.

Take $S$ from ranks 6–10 of the descending native primes and
$T$ from the first five plus the wide prime, $Q=ST$. Trial
division reproduces those fields. Both wide primes have
$2^{22}\mid q-1$ and both passed the [earlier denominator
checks](gfn_family_four_repack.md#mixed-carry-and-terminal).
The minimum wide modulus for the conservative test at the
[largest public z](gfn_family_four_even_census.md#what-the-two-cpu-searches-found)
is 2,117,853,202. Both endpoints of the ratio follow from
monotonicity on $589415146570\le z\le640079089663$.

| Replacement for 1,053,818,881 | Minimum $Q/C^2$ | Maximum $Q/C^2$ |
| ---: | ---: | ---: |
| 2,113,929,217 | 10,932.7061 | 21,145.9138 |
| 2,130,706,433 | 11,019.4737 | 21,313.7385 |

Use the second. The upper endpoint exceeds the earlier 21,216
range, so the replay rechecks $3Q+C<64000C(C-1)$ at the
smallest C. The [midpoint tail](gfn_midpoint_guard.py) decreases
with increasing $Q/C^2$ for the same error allowance. This is
the conditional range test with fresh independent draws, subject
to valid input and output conversions.

For the [mixed carry](gfn_family_four_repack_mixed.py) at the
original length, set $M=65536$ and $R=2^{32}$. Use centered
input words $u_i$ on S. Write $A_i=\kappa_i S/s_i$ and
$k=\sum u_i A_i$. The small positive multipliers permit the
input scales to be squares as in the mixed carry. With c the
unmultiplied convolution and J the signed shift, the rotated
columns supply $(J-C)k=Jc\bmod S$. Hence

$$
 d=\frac{Ck+J(c-k)}S,\qquad
 |d|/T\le .495+(C+1)\frac{\sum_i\lfloor s_i/2\rfloor A_i}{Q}.
$$

For the six T primes set $b_j=\kappa_j T/q_j$ using multipliers
$(3,1,1,3,1,1)$ and $F_j=(q_j-1)b_j/M$. The centered words
$v_j=d/F_j\bmod q_j$ satisfy

$$
 Md=\alpha T-\sum_j b_jv_j,\qquad
 \alpha=\operatorname{center}_M\left(\sum_j\kappa_j v_j\right).
$$

The lift is integral by reduction modulo each $q_j$ and its
residue follows from $q_j\equiv1\bmod M$. The radius above
implies $|\alpha|\le32446<32768$. Rounding $aT/(MC)$ to
32 fractional bits and $-ab_j/(MC)$ to 48 for $a=1,3$
gives absolute error at most
$32446/(2R)+\sum_j\lfloor q_j/2\rfloor/(2MR)<0.00001055$.
Even adding the maximum previous carry 10,492,595 divided
by C stays below $4/65536$. The replay checked 1,052 exact
lifts and projections at the endpoint radices and both scalars.

The [current transfer](gfn_discovery_direct_carry.cuh) forms
the signed difference of a raw word and a Montgomery reduction.
For the wide field use the five centered S words
$(-310544991,-28363562,424824195,-487887766,94197471)$.
The transfer row has weights $R^2 A_i/(S F_j)\bmod q_j$.
The reduced result 1,101,746,641 subtracted from −1,065,353,216
gives **−2,167,099,857**. Wrapping at 32 bits changes the
residue. Centering the transfer first keeps the difference
within $q_j-1$. This tests the input box. Whether a particular
witness reaches these words is open.

## Headroom in the interior

The [four-level tiles](gfn_family_four_repack_price.py) have
526 signed sites with 224 products, 32 wide, 32 high and 32
virtual moves. The wide-field tile has 622 sites with 192
products including 64 high. Charge a regular product one, a
nonproduct half, a wide product $w$, a high product $h$ and
a move $m/2$. Four repeats per 16 words give the extra price
$12-8(w-1)+8(h-1)-4m$ per digit on the one changed field.

For a regular carry input, count five operations for the
[two parity addresses and bit](gfn_discovery_even_pair.py)
with a common half index, one [lift shift](gfn_discovery_even_one.py)
and two [output bit operations](gfn_discovery_parity_kernel.py).
Give each removed byte load and the store one unit. This
credits $8/2+3=7$ per digit. Exclude startup and exit work.

| Wide price | High price | Room with free moves | Room with charged moves |
| ---: | ---: | ---: | ---: |
| 1 | 1 | −5 | −1 |
| 2 | 1 | +3 | +7 |
| 2 | 2 | −5 | −1 |

The stress case would need more than $4/3$ to $8/3$ units
per removed byte access to win before paying for centering.
These are source and tile sensitivities. Cache behavior,
compiler fusion, the two remaining transform levels, terminal
products, new checkpoint checks and a connected replay could
change the comparison. No campaign saving is credited.

The final check used 0.014 CPU and 0.014 wall seconds on one
M4 thread. Run from the project directory.

~~~sh
rtk proxy nice -n 19 python3 -B gfn_family_four_single_wide.py
~~~
