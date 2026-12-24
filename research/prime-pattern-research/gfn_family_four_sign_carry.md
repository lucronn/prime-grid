# Four adjacent carry columns on the signed prime grid

## Protocol before timing · December 24, 2026

The [four-octet square](gfn_family_four_sign_lanes.md)
took .211 CPU seconds per update on two full-width
prefixes, while its separately timed eleven transforms
took about .072 seconds on dense inputs. These runs
used different data. They suggest testing the rest of
the square, which includes the scalar carry. A factor
of two on the remainder alone would save roughly a
third of the primary work under that approximation.

Replace only the carry in the four-octet primary path.
Use four adjacent positions per vector in all four
quarters. Keep the exact rounded coefficients, all
eleven residue planes, low bits and draw tables. Use
signed high words for the two field transfers and
the eleven outputs, and defer one common right shift
until the local and rotated sums have been combined.
Include coefficient setup in every square.

* Prove the signed accumulator and predecessor bounds,
  exact centering where a value crosses fields, level
  reconstruction, projection with negative floors and
  the exceptional signed wrap. Exercise both signs, all
  weights, scalar controls, both bit multipliers and
  extreme midpoint draws against integer convolution
  and the original carry. Look for differences in
  intermediate and final values. Use optimized and
  undefined-behavior sanitizer builds. Test one long
  64-word stream with 1,048,576 steps and both original
  check equations against a separate GMP power.
* First compare on reduced rings at 32,768 words on
  each signed weight. Use six pairs per case after two
  warmup pairs, alternating the lead arm. Check every
  residue and parity after each pair. Require lower
  pooled CPU and elapsed time and at least 10% lower
  square CPU on each weight before full-length timing.
* Compare on 175 actual leading bits of the weight-one
  input from the [connected test](gfn_family_four_sign_connected.py).
  Use 30 common warmup steps, then twelve alternating
  pairs of twelve steps. Each arm advances its own state.
  Require exact agreement after every block. Use a
  30-step first interval and 48-step spacing, with
  three interiors, two independent verification rows
  in the older arithmetic and a protected restore at
  step 78. Charge common work in full to each arm.
  Require at least nine wins on each clock, positive
  gains in both orders, at least 5% less CPU on squares
  and lower charged visits. If successful, run the same
  comparison on the weight-two input reversing each
  order. Require the same criteria separately.
* Use one low-priority M4 thread. No search launches,
  accelerator, cloud or new primality labels. Keep
  host timings separate from the conditional T4 price.

### Fairness refinement before judging full-width results

Static review during the first weight-one pilot found
that the reference asserts the level and output range
of every live coefficient. The initial vector version
only bounded these in the derivation. For both decisive
runs, include explicit vector checks on the same ranges.
Also compare all four intermediate trace arrays directly
on the small cases with extreme draws. Retain the pilot
as a separate diagnostic. Use the original thresholds
on a fresh pair of runs.

## Arithmetic and signed bounds

Let $R=2^{32}$, $M=2^{18}$ and $B=552000000$.
Use the [original resident equations and range guard](gfn_family_four_sign_resident.md)
and the eleven primes $1.05\cdot10^9\le q<2B$.
The [new carry](gfn_family_four_sign_carry.h) processes four
successive columns in each of the four quarters together.
For a vector of quarter values the ring action is
$W(x)=(x_1-x_3,x_0+x_2,x_1+x_3,x_2-x_0)$.
Each component here is itself a vector of four columns.

### Three types of dot product

Replace each modular coefficient c by the centered
representative of $Rc\bmod q$, of magnitude below $q/2$.
Accumulate signed 32-by-32 products in a signed 64-bit D.
The [shared high-word operation](gfn_family_four_sign_lanes.h)
uses $r=D(2-q)\bmod R$ centered in $[-R/2,R/2)$ and
returns $u=(D-rq)/R$. Since $q(2-q)=1\bmod R$, the
division is exact and u has the desired residue. In
particular $|u|/q\le.5+|D|/(Rq)$.

* The five incoming positions of the implicit K must be
  centered exactly in their own fields. Each of the six
  destination bridge sums satisfies $|D|\le5Bq/2$,
  so $|u|<.822q$. Use this signed u directly. Until
  the next reduction it participates only in arithmetic
  modulo the same q.
* The shifted contribution uses $|Wu|<1.644q$ and the
  delayed difference between a canonical input and u has
  magnitude below $1.822q$. Both fit signed words, including
  after negation. The scaled coefficient of this delayed
  term is $R-4q$, with magnitude below $.116q$. Thus
  $|D|/q^2<3(.822)/2+.116(1.822)<1.445$ on transfer.
  This gives $|u|<.872q$. Canonicalize it and then
  center exactly for the six output digits. These cross
  fields and enter the real-valued projection.
* For the eleven emissions the six digits, level,
  current h, Wh and previous h give
  $|D|/q<(6B+M+4\cdot2^{27})/2$.
  Hence $|u|<.949q$ and adding q once on a negative
  result gives the canonical output. The six fixed
  fields use only one digit each.

Across these stages the bounds apply to every partial
sum too. They give $|D|<2.13\cdot10^{18}$ and
$|D-rq|<4.51\cdot10^{18}<2^{63}$. For example the bridge
allows less than $1.524\cdot10^{18}$ before correction.
This avoids scalar division or a separate wide reciprocal
multiplication at each field transfer and output.

### Exact signed projection

Use the weighted diagonal parity $\beta$ from the
original square, with adjacent-quarter XOR at weight one.
The level is the low 19 bits of $M\beta+\sum v_i$
sign-extended to a word. Addition modulo $2^{32}$
retains these bits. Here v denotes the vector of six
centered digits at this position. Write the original
52-fractional-bit level coefficients as
$A=a+Rb$ and $C=c+Rd$ with signed 32-bit a and c,
and the corresponding residue weight vectors as E and F.
Compute

$$
T=a\ell+E\cdot v+W(c\ell+F\cdot v),\qquad
H=b\ell+dW(\ell).
$$

The exact quantized value before drawing is $RH+T$.
For a 16-bit draw D the original integer offset is
$(2D+1)2^{35}$. Therefore

$$
h=\left\lfloor\frac{H+\lfloor T/R\rfloor+16D+8}{2^{20}}\right\rfloor.
$$

In particular the low accumulators from all three
contributions must be combined **before** extracting
their signed high words. Discarding 32 bits at this
point preserves the floor even when T is negative.
This identity uses the existing coefficients throughout.

The setup computes the following strict bounds directly
on the plan in wide integer arithmetic.

$$
M(|a|+2|c|)+\sum_i\lfloor q_i/2\rfloor
 (|E_i|+2|F_i|)+2^{52}<2^{63},
\qquad M(|b|+2|d|)+2^{31}<2^{51}.
$$

The first implies that adding the midpoint to the signed
high word of T fits 32 bits. The second ensures both
high products and the shifted output fit before narrowing.
The stronger trajectory bounds $|\ell|<M$ and
$|h|<2^{27}$ are checked by accumulating the maximum
of $2^9|\ell|$ and $|h|$ over the update. This also
retains the previous level and carry failure conditions.
The straight scalar-radix control has no W contribution.

### Wrap and restart

For each quarter retain the vectors of six raw differences
and h from the preceding packet. A one-position shift of
a current vector starts with the previous packet's final
lane. Precompute the final packet once without writing.
Its fourth lane depends on the third for the transfer,
so every needed predecessor is available despite a dummy
first input. Only that dummy lane is excluded from the
range assertion. Rotate the four retained quarters to
$(-x_3,x_0,x_1,x_2)$ across the wrap. No word overwritten
in the forward pass is read later except from these saved
vectors. Parity is $\beta$ XOR the low bit of the preceding
h. All eleven output images and parity return to their
original representation before saving or restarting.

## Reduced comparison

The [compiled comparison](gfn_family_four_sign_connected.cpp)
uses the [same four-octet field transform](gfn_family_four_sign_radix4.h)
on both sides. The 64-, 128- and 256-word arithmetic
checks include the extreme midpoint values 0 and 65,535.
Compare K, d, the exact integer projection before the
midpoint, h, every output image and the parity vector
with a separate scalar carry from the identical input.
The direct convolution checks the defining identities
again. All 108 square cases passed in optimized and
UBSan builds, as did 960 field calculations including
300 zero projections. The three short 175-bit endpoints
agreed with independent GMP powers in each build.

Each row below gives six timed steps at 32,768 words
after two warmup pairs. The prior method uses the
scalar carry and the new method uses the four-column
carry. Times include the transform, parity preparation
and coefficient setup. Each pair matched in every
residue plane and in parity, including warmup pairs.

| Weight | Prior CPU / elapsed ms | New CPU / elapsed ms | CPU saving | Elapsed saving |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 17.585 / 17.621 | 8.221 / 8.305 | 53.250% | 52.869% |
| 1 | 17.422 / 17.422 | 7.994 / 7.990 | 54.115% | 54.139% |
| 2 | 17.731 / 17.882 | 8.256 / 8.306 | 53.437% | 53.552% |

The pilot before adding the explicit vector range
assertions passed the same output and parity checks,
using 54.77–57.22% less CPU time at 32,768 words.
The first full-width pilot gave 47.182% lower CPU
time on squares and 19.707% including shared work.
Those pilot figures are excluded from the totals below.

## Full-width results

**Both inputs passed every criterion.** All 24 blocks
used less CPU and elapsed time on the new carry. The 288
measured squares took 60.668779 versus 32.381345 CPU
seconds, a **46.626% saving** (1.8736×). Elapsed time
fell from 61.312912 to 32.619338 seconds, a **46.799%
saving** (1.8796×). The charged visits took 144.402321
versus 116.111645 CPU seconds and 145.492365 versus
116.795454 elapsed seconds. Those savings were **19.592%**
and **19.724%** (1.2437× and 1.2457×).

The [prefix driver](gfn_family_four_sign_connected.py)
extracts leading bits with two Arb precisions and the
separate leading-power calculation. Both first planes
had every one of 2,097,152 slots active at the start of
the timed steps. The arms agreed after each twelve steps
in all eleven fields and every parity bit. Both retained
their own states. Both verified their checkpoint checksums
against one- and two-word damage before restoring at
step 78. Both direct equations accepted the resulting
endpoints using the shared samples. Their arithmetic uses
the original separate carry implementation.

| Weight | x | y | Sign | Exponent bits | Timed ones | Check squares | Check products |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 916592 | 57287 | −1 | 332,193,281 | 71 | 96 | 25 |
| 2 | 922270 | 92227 | +1 | 332,193,179 | 70 | 96 | 27 |

The first 175 bits as integers, in that order, are

~~~text
24223866112611286148879495430872903019511943811708218
38352015119566333724401433576709432788813808503955895
~~~

Each visit pays for common setup, plan, 30 primary
warmup steps, draws, both live verifiers, decode and
verdict, plus the arm's own 144 timed steps and
checkpoint with restore. Comparisons between arms and
synthetic damage probes are experiment costs. The
warmup uses the original Base square for both arms.

| Weight | Clock | Prior 144 (s) | New 144 (s) | Prior visit (s) | New visit (s) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | CPU | 30.456425 | 16.376212 | 72.089248 | 58.009556 |
| 1 | wall | 30.990499 | 16.545691 | 72.874870 | 58.430575 |
| 2 | CPU | 30.212354 | 16.005133 | 72.313073 | 58.102089 |
| 2 | wall | 30.322413 | 16.073647 | 72.617495 | 58.364879 |

The order columns give the saving for the six blocks
with the indicated method first. The last column assigns
the scalar arm's restart time to both methods.

| Weight | Clock | Wins / 12 | Squares | Prior first | New first | Visit | Equal restart |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | CPU | 12 | 46.231% | 44.981% | 47.459% | 19.531% | 19.532% |
| 1 | wall | 12 | 46.610% | 44.363% | 48.762% | 19.821% | 19.821% |
| 2 | CPU | 12 | 47.025% | 46.938% | 47.111% | 19.652% | 19.647% |
| 2 | wall | 12 | 46.991% | 46.876% | 47.106% | 19.627% | 19.622% |

<details>
<summary>Other visit costs in seconds and individual blocks</summary>

| Weight | Clock | Setup | Fold plan | Warmup | Draws | Check steps | Decode | Verdict | Prior restore | New restore |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | CPU | 0.128037 | 0.002553 | 7.618552 | 0.011695 | 32.330294 | 0.174959 | 1.327419 | 0.039314 | 0.039835 |
| 1 | wall | 0.128660 | 0.002557 | 7.663665 | 0.011702 | 32.530764 | 0.175969 | 1.331682 | 0.039372 | 0.039885 |
| 2 | CPU | 0.128687 | 0.002686 | 7.720738 | 0.011986 | 32.691924 | 0.176884 | 1.325912 | 0.041902 | 0.038139 |
| 2 | wall | 0.129300 | 0.002686 | 7.784419 | 0.012089 | 32.815337 | 0.177810 | 1.331385 | 0.042056 | 0.038206 |

Each line gives weight, block index, two arm indices
in order (0 prior, 1 new), then CPU microseconds and
elapsed nanoseconds for the prior and new arithmetic
in that fixed order.

~~~text
1 0 0 1 2510115 2518791625 1323031 1327168833
1 1 1 0 2512748 2521219541 1323396 1327721125
1 2 0 1 2564059 2579342500 1327329 1332543708
1 3 1 0 2505232 2513643416 1422323 1440228625
1 4 0 1 2504855 2513283042 1378515 1391096292
1 5 1 0 2601728 2627664833 1325507 1329809584
1 6 0 1 2505378 2514993917 1620313 1714965291
1 7 1 0 2655117 3057018167 1338804 1344041458
1 8 0 1 2511688 2520980167 1331114 1336045000
1 9 1 0 2510857 2520162667 1328721 1333626541
1 10 0 1 2500776 2509441792 1325820 1330950750
1 11 1 0 2573872 2593957792 1331339 1337494000
2 0 1 0 2516991 2527261250 1327975 1332656250
2 1 0 1 2510978 2518763834 1326128 1330754458
2 2 1 0 2516195 2524930708 1328954 1333380083
2 3 0 1 2514788 2522846333 1324766 1329280750
2 4 1 0 2516068 2525354542 1336987 1341986208
2 5 0 1 2516096 2524670833 1323967 1328775292
2 6 1 0 2520889 2530441792 1327543 1332483083
2 7 0 1 2531589 2543717000 1388450 1401915792
2 8 1 0 2512716 2521823208 1328326 1333940709
2 9 0 1 2522394 2531772666 1325538 1330501958
2 10 1 0 2518759 2527476459 1337274 1342869375
2 11 0 1 2514891 2523354334 1329225 1335103083
~~~

</details>

The two tested inputs and their adjacent blocks share
machine conditions. These timings cover the first 174
updates of the Euler exponents, with unusually frequent
checks. The intended full-length intervals use a
different verification fraction. Both primality questions
remain open. The current T4 price uses another family,
different arithmetic and a different dispatch. These host
ratios therefore have no direct role in its estimate.

## Long reduced stream and reproduction

At 64 words the guarded carry agreed with an independent
GMP power after 1,048,576 successive updates. The live
checks used 3,850 squares and 1,382 products together.
The interval used 2.069310 CPU and 2.070817 elapsed seconds
including restore and both verifiers. All three short
4,144-step controls matched GMP. All 18 zero or damaged
inputs failed verification. This synthetic stream checks
dependence over many steps at the ordinary spacing of
1,552 then 661 times 1,584. The timings above use real
prefixes and a different spacing.

Run the [connected driver](gfn_family_four_sign_connected.py)
and [compiled comparison](gfn_family_four_sign_connected.cpp),
then the [interval driver](gfn_family_four_sign_interval.py)
and [interval checks](gfn_family_four_sign_interval.cpp) on
Apple silicon in the [one-thread environment](gfn_family_four_flags.md#reproduction).
The check-only command exercises all three reduced weights.

~~~sh
probe gfn_family_four_sign_connected.py --carry --check-only
probe gfn_family_four_sign_interval.py --carry
probe gfn_family_four_sign_connected.py --carry
probe gfn_family_four_sign_connected.py --carry --reverse
~~~

| M4 process, with builds | CPU s | Elapsed s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Reduced pilot | 6.14 | 6.67 | 299,450,368 |
| Weight-one pilot | 95.57 | 96.41 | 1,508,425,728 |
| Guarded reduced | 6.24 | 6.99 | 302,956,544 |
| Guarded weight one | 94.77 | 95.83 | 1,551,499,264 |
| Guarded weight two, reversed | 94.63 | 95.15 | 1,457,143,808 |
| Guarded long stream and GMP | 16.88 | 17.61 | 256,606,208 |

One low-priority CPU thread per run. Development and
additional replays are extra. No accelerator or cloud cost.
The [conditional T4 pricing](gfn_family_intervals.md)
requires a comparison on its own family and dispatch.
