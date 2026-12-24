# Faster conversion between eleven fields and the signed digits

## Protocol · December 23, 2026

The first [connected walk](gfn_family_four_sign_chain.md)
passed both target-size steps, with a peak recovered
magnitude of .2190446520 Q. At 32,768 words deferring
the scale saved .566% of connected CPU time and still
cost 2.70% over plain. At 4,096 words it lost .247% to
immediate scaling. Keep the original decision rule.

Try a second change to the conversion common to all arms.
Project each digit by six 27-bit slices shared across
all eleven fields. Absorb a cofactor inverse into the
existing normalization in the inverse transform. Combine
unsigned CRT columns using five 64-bit product limbs.
Use the top of their sum and the low parity to select a
small multiple of Q. Verify by exact comparison to the
ordinary GMP path on boundary and random cases.

* Retain all labels, steps, signs, midpoint draws and
  output checks from the first comparison. For each of
  the six arm orders, interleave both conversion paths
  on the same data, alternating which one runs first.
  Require bit-identical outputs. Include conversion,
  arithmetic and carry in timing. Charge setup separately.
* At the actual length compare the deferred arm under both
  conversions on the same selected k = 2 sign. Run each
  twice in ABBA order. Time both connected steps, with
  certificate calculations outside the timer. Check both
  states exactly and compare every final digit across
  runs. Report time and peak memory for the full process.
* Require lower pooled CPU and wall time for both reduced
  lengths and the full size, on two runs, before crediting
  a host implementation saving. Compare each version of
  the weighted step to its matching plain control at
  reduced sizes. Use one low-priority CPU thread and no
  external device. Do not extrapolate the host gain to a
  GPU or to the specialized five-by-six campaign carry.

## Confirmation protocol

The first ABBA comparison gave a CPU ratio of .6837633
and a wall ratio of .6839696 for the two connected steps.
Reverse the target order to BAAB on the publication run.
Then test a separate 38-bit survivor with k = 1 and
the opposite sign of W, using the first eligible row in
the same list. Run BAAB again for this candidate, omitting
the repeated reduced timings. Keep the fixed midpoint
seed and the same fraction. Check both certificates and
each final digit. Require a win on both clocks on each
candidate before carrying the result forward.

## How the conversions work

The [conversion code](gfn_family_four_sign_packed.h)
adapts the [earlier parity lift](gfn_dither.md#recovering-the-signed-lift-and-carry)
to unsigned columns on the quadratic grid. It uses a
64-bit GMP build and unsigned 128-bit intermediate products.

The digit cap is at most $2\cdot1087000^8+2<2^{162}$.
Read the absolute value once and split it into six
27-bit parts. For each field q take a dot product
with $1,2^{27},\ldots,2^{135}$ reduced modulo q.
The nonnegative sum is below
$2^{27}(1+5\cdot1104000000)<2^{60}$.
The high word of the product with $\lfloor 2^{64}/q\rfloor$
gives the exact quotient or one less. A single subtraction
therefore suffices after reduction. Restore the sign at
nonzero residues.

Let Q be the product of all eleven primes and $M_i=Q/q_i$.
Combine $M_i^{-1}\bmod q_i$ with the precomputed inverse
normalization. The unsigned outputs $v_i$ satisfy
$v_i M_i\equiv c\bmod q_i$ for raw coefficient c. Thus

$$
X=\sum_i v_i M_i,\qquad 0\le X<11Q,\qquad c=X-hQ .
$$

Each cofactor uses at most five 64-bit words. The sum of
eleven products in one column plus the preceding carry
fits below $2^{98}$. Carry once per column and write
six words for X. To recover h take
$T=\lfloor Q/2^{288}\rfloor$ and
$L=\lfloor X/2^{288}\rfloor$. Then

$$
\left|L/T-X/Q\right|<12/T<.005 .
$$

Here $10000<T<2^{55}$, verified at setup. Under the .995 Q
guard, $h-1<L/T<h+1$. The floor is h or $h-1$.
The independent diagonal bit of c and the low bit of X
give the parity of h because Q is odd. Advance by one
if necessary and subtract the precomputed multiple of Q.
The result is exact under the guard. Both comparison
paths require the same magnitude bound after recovery.

## Boundary controls

Each build matches the original GMP projection on 4,131
digits in all fields, including zero, both magnitude
endpoints, each slice boundary with adjacent values,
and 4,096 random signed integers. The lift matches
4,103 signed coefficients including both guard endpoints.

The original negative-control expectation that changing
parity would always trip the magnitude guard was incorrect.
With the changed bit all 4,103 values differed by exactly
Q, and **4,083 passed the magnitude check**. For example
a positive value near $.995Q$ can become a negative
one near $-.005Q$. The revised check verifies the exact
difference and shows both outcomes. A full implementation
needs the correct parity channel and independent verification.

## Matched M4 timings

Ratios below divide the connected time with the new
conversions by the same calculation with the ordinary
GMP conversions. All use the same signed inputs, weights,
draws, multipliers, transform lengths and carries. Each
row has 48 matched comparisons. All 288 pairs favored
the new conversion on both clocks in this run.

| n | Scale | CPU | Wall |
| ---: | --- | ---: | ---: |
| 4,096 | Plain | .681488 | .682136 |
| 4,096 | Immediate | .698702 | .698147 |
| 4,096 | Deferred | .697530 | .697442 |
| 32,768 | Plain | .700239 | .702497 |
| 32,768 | Immediate | .702619 | .702682 |
| 32,768 | Deferred | .711803 | .714692 |

For 2,097,152 words take $(x,y)=(922270,92227)$, $S=W$,
k = 2 and a dense initial fraction. Each visit times two
connected steps. Between steps check the [exact identity](gfn_family_four_sign_chain.md)
and the corrupted-word control outside the timer. All
2,097,152 final digits matched across visits. Shared
kernel setup took .014995 CPU / .015034 wall seconds.
The first regular visit starts with the new plan.

| Order | Conversion | CPU seconds | Wall seconds |
| ---: | --- | ---: | ---: |
| 1 | GMP | 2.553067 | 2.559152 |
| 2 | Packed | 1.771501 | 1.778240 |
| 3 | Packed | 1.748974 | 1.752797 |
| 4 | GMP | 2.595608 | 2.603413 |

The two visits per path took 5.148675 and 3.520475
CPU seconds. This is a **31.624% CPU saving** or
**1.46249×**. Elapsed times were 5.162565 and 3.531037
seconds, a **31.603% saving** or **1.46205×**.
The matched denominator is this project's general
GMP coefficient path on the M4. The [specialized carry](gfn_family_four_sign_rotate.md)
and previous GPU campaign price require separate comparisons.

## Opposite sign confirmation

At $(916592,57287)$, $S=-W$ and k = 1, the [driver](gfn_family_four_sign_chain.py)
verified passage through 38 bits and used the reverse
order. Both certificates passed on each visit. The final
digits matched across conversions and the largest
recovered coefficient magnitude was .2147718544 Q.
Shared setup took .014789 CPU / .015691 wall seconds.

| Order | Conversion | CPU seconds | Wall seconds |
| ---: | --- | ---: | ---: |
| 1 | Packed | 1.764359 | 1.768532 |
| 2 | GMP | 2.613730 | 2.640846 |
| 3 | GMP | 2.508264 | 2.514523 |
| 4 | Packed | 1.852384 | 1.886421 |

The totals give 29.388% less CPU time and 29.104% less
elapsed time, 1.41619× and 1.41052× respectively. With
builds and checks the second geometry used 23.31 CPU /
24.14 wall seconds with 509,886,464 bytes peak RSS.

Use the [one-thread host environment](gfn_family_four_sign_host.md#reproduction).

~~~sh
probe gfn_family_four_sign_chain.py
probe gfn_family_four_sign_chain.py --reverse
probe gfn_family_four_sign_chain.py --reverse --second
~~~

## Publication replay

The reverse-order primary run used 38.33 CPU / 39.01
wall seconds including builds and checks. The M4 packed
path won 287 out of 288 matched reduced comparisons on
each clock. At 4,096 words the three CPU ratios were
.682447, .678958 and .688415 for plain, immediate and
deferred. At 32,768 they were .688356, .705642 and
.687513. The wall ratios were .679064, .673546, .673849
and .688157, .706208, .685943 respectively.

At target size the packed visits took 1.869268 and
1.796903 CPU seconds around the two GMP visits of
2.710755 and 2.667308. This gives **31.831% less CPU**
and **31.779% less elapsed time**. All resulting digits
agreed again. Reversing order preserved the host gain.
The hardware, code and known fractions are shared across
replays. Generalization to sustained device work and
to the cost of producing a prime is open.

The [size bounds](gfn_family_four_dual_norm.md#which-100-million-digit-inputs-fit)
give the following lengths. For $m=2^{22}$ take the
floor of $2m\log_{10}H$ plus one. Its fractional parts
are .438543 and .944058, far from the possible rounding
change under the proven relative error $2^{-100}$.

| $(x,y)$ | Candidate sign $\sigma$ | H | Decimal digits |
| --- | ---: | ---: | ---: |
| (922270,92227) | −1 | 833570313842 | 100,000,112 |
| (916592,57287) | +1 | 833577293726 | 100,000,142 |

Both signs here passed the 38-bit screen. Two transitions
on the known fraction leave their primality unresolved.
