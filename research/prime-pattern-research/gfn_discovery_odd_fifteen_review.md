# Independent audit of the fifteen-coordinate square

## Protocol before the bridge · December 24, 2026

Use the [terminal](gfn_discovery_odd_fifteen.md) as a black box.
Check its forward matrix columns by a second-order trace recurrence
for each linear or quadratic orbit, invert the entire matrix and
recover its normalizing constant. Test each point product by
polarization on an independent nontrivial pair per orbit.

For binary lengths 2, 4 and 8, attach the actual terminal to direct
polynomial evaluation and the inverse power sums. Compare the first
CRT word with exact integer coefficients under the [recorded
carry](gfn_discovery_odd_fifteen_carry.md) conventions. The predicted
normalization is \(3840h\,2^{-160}\) in each field. Test failure
with the isolated carry fixture's \(15h\,2^{-160}\) and a missing
input phase. Require exact agreement at every coordinate and both
controls to be detected in every field. Do not repeat the census
or the subsequent carry chain.

Rebuild the arithmetic tariff. Test whether its most favorable
uniform relative reduction beats the current conditional 50% price
after charging the new screening pressure, even granting the
earlier arithmetic rate transfer. Compare to an improved eleven-field
carry as well. Require a positive net difference at both product
prices to justify progressing to a device trial. Use one low-priority
M4 thread and less than two CPU seconds of experiments. No GPU,
candidate labels, training, holdout queries or device credit.

## Scale and first CRT word

The [audit](gfn_discovery_odd_fifteen_review.py) extracted all
fifteen columns of the implemented forward map in each of the
twelve fields. The independently selected roots agreed with the
terminal roots. Divide the output by eight. In any component let
\(a+b\theta\) be the image of the indeterminate, with
\(\theta^2=-3\). Both components of the normalized columns obey

\[
 x_{i+2}=2a x_{i+1}-(a^2+3b^2)x_i .
\]

The initial column is one and column fifteen is two. The
recurrence through column sixteen gave 3,120 scalar identities.
The implemented inverse recovered every original column times
480. Polarizing the point operation on columns one and seven
gave all 208 expected scalar components of twice their product.

In the reduced connected test, substitute each binary root y of
\(y^h=-1\) directly into the polynomial. Digit i contributes
\(d_i y^i t^{e_i} B^{-2}\) at terminal coordinate
\(e_i=-8i\bmod15,\ t^{15}=2,\ B=2^{32}\). The odd forward
multiplies by eight and the inverse by four in addition to the
ordinary length factor. A single Montgomery reduction of each
point output contributes another \(B^{-1}\). The unnormalized
binary inverse gives h. The recovery multiplier therefore uses

\[
 \rho=8^2\cdot4\cdot15hB^{-5}=3840hB^{-5}.
\]

The [isolated carry convention](gfn_discovery_odd_fifteen_carry.md#weighted-rows)
sets \(\rho=15hB^{-5}\) and constructs its own input with that
same scale. Either use the connected scale in the prepared
recovery constants or absorb \(256^{-1}\) before that interface.
The terminal here uses an unnormalized inverse. Direct integer
pair weights and the first CRT recovery agreed on **2,520 of
2,520 words** at \(h=2,4,8\). Applying the isolated scale
directly to these outputs changed every word, as did removing
the input twist. This checks the arithmetic boundary up to the
first CRT word. Physical binary kernels and device timing are open.

## Cost against a stronger existing arithmetic control

At wide price w the original full paired control uses
\(113w+45\) units of carry and \((1032+83+72w)/16\)
per field word in 11 fields. The [direct rotation](gfn_discovery_direct_gain.md#work-and-validation)
uses \(71w+80\) and \((1008+83+72w)/16\) respectively,
including explicit recovery. Both use \(2^{21}\) positions.
In the 15-term design the carry charges seven shared products,
six early products, fourteen rows of seven terms, one scalar
projection and 24 emission products, giving \(136w+49\).
Per field word charge \(61+2+w\) plus \(24\cdot3/15\) for
the maps. This assumes free data movement and corrections.

| Wide price | Full paired | Direct rotation | Fifteen | Saving vs direct | Product speedup |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 2,042,757,120 | 1,993,474,048 | 1,986,920,448 | .328753% | 1.003298× |
| 2 | 2,383,544,320 | 2,246,180,864 | 2,277,900,288 | −1.412149% | .986075× |

The arithmetic crossover against the direct rotation is exactly
\(w=171/146\). Even at w = 1 the entire margin is only
\(5/18\) ordinary products per field word. The direct rotation
requires five factors of the candidate radix to be transform
fields. It is an arithmetic comparator for the competing
candidate family. Its cost does not apply automatically to the
odd candidates.

## Conditional comparison at the December 24 prices

Use the [fourth-power transfer](gfn_family_fourth.md#what-the-price-assumes)
at \(b_0=80+\log_2 13\) as a starting point. It prices
87,598.066 T4-years of arithmetic, 2,322.592628 of late screening
including both reserves and 3,399.637372 of other costs. For
the product ratio x and fee fraction g, minimize

\[
 \frac{b_0}{b}(87598.066x+3399.637372)
 +2322.592628\cdot16g\,2^{b-b_0}.
\]

This grants the stepped kernel's speed, proportional savings on
every arithmetic phase and inverse-depth work with no additional
supply, setup, proof or recovery penalties. It scales all other
charges with job count. The positive second derivative permits a
single minimum. Newton iteration on the log of the derivative
balance verified each optimum in the allowed interval. The
[compatible-key fraction](gfn_discovery_odd_fifteen_supply.md#price-of-the-progression)
is a heuristic. The second fee multiplies that fraction by the
calculated key-work ratio \(23856/15364\).

| Direct control price | Fee g | Depth | T4-years | Saved vs 93,490.705158 | Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .5333333 | 80.16105 | 96,419.499 | −3.13271% | .969624× |
| 2 | .5333333 | 80.18427 | 98,011.598 | −4.83566% | .953874× |
| 1 | .8281177 | 79.54839 | 97,175.327 | −3.94116% | .962083× |
| 2 | .8281177 | 79.57160 | 98,779.686 | −5.65723% | .946457× |

Against the old full paired arithmetic at the second fee, w = 1
gives 94,958.505 years and w = 2 gives 93,391.816 years. The
98.889-year benefit in that last case disappears with the
stronger control. Retire a trial based on these product counts.
Reopen with a priced reduction in late joins or a faster full
map including recentering and carry. Prime density, deep survival,
proof-side misses and throughput transfer for this family are
unverified. Keep the [current 50% budget](gfn_family_intervals.md#recount-of-the-existing-schedule)
of 93,490.705158 T4-years including screening, setup, retries,
recovery, proof, independent verification and audit. Credit 0%
campaign savings and 1× elapsed speed.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_odd_fifteen_review.py
~~~

The final replay took .11 CPU / .12 elapsed seconds with peak
21,250,048 bytes. Including the first run before adding the
price crossover and root equality checks, both runs used .26
CPU / .44 elapsed seconds, peak 21,348,352 bytes. One
low-priority M4 thread. No cloud or device work.
