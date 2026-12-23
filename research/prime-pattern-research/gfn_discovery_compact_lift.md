# Can the six-word carry use one wide projection product?

## Protocol · December 23, 2026

The [previous scale](gfn_discovery_even_one.py) recovers a short
representative modulo \(2^{16}\) and pays for a second weighted
sum of all six fixed words to reconstruct the quotient. Its
[direct first matrix](gfn_discovery_pivot_native.md) costs 352
visits per ordinary carry at d = 484 on the older dispatch.
The residual dot alone is eleven visits. There are 103,860,200
projections per 1,584-step interval. Removing those eleven
visits for free would save about 0.496% of the accelerated B
visit total. Changing the basis can also remove B's earlier
lift, fixed-field parity correction and both of its wide dots.
Test both differences.

1. Use \(L=2^{27}\), \(b_j=(q_j-1)/2^{19}\). Pick a signed
   integer \(t_j=-k_j b_j/q_j\bmod 2L\), where the division is
   modular. Take fixed cofactors
   \(((t_j q_j+k_j b_j)/L)(T/q_j)\), keeping the variable
   cofactors even. Try a single 32-bit wrapped dot and a
   correction using groups of up to three words with the same
   k, shifted down by three. Test two projections, one using
   one wide product and two narrow terms, the other using two
   multiply-high instructions. Use the paired and direct
   outputs to test the cost of shared cross products once the
   projection no longer needs them. Include a 15-bit control
   with ordinary low dot and direct output.
2. Require a unique centered lift at every coordinate, original
   input and output ranges and strict error below 4/65536 for
   the full 64-field contract. Check in exact integers on both
   public d = 484,538 schedules and the five earlier boundary
   cases. Exercise centered aliases, both signs of the wrap,
   guard extrema, multipliers 1 and 3, signed shift edges and
   both extreme draws. Use seed 20261223071. Inject wrong bit,
   residual, coefficient and scale controls. Compare generated
   headers to independent ordinary powers and parity checks,
   including near thresholds and a second step after differences.
   Test import and export with the bridge for all 61 selected
   multipliers. Disallow any change of candidate or proof policy.
3. If the arithmetic passes, compile a small matched panel of
   B resident and exit paths using NVCC 13.0.88 for sm_75 in
   a single-core guest. Preserve both dispatch slots, transform,
   shared storage, schedule and polling assumptions. Check
   zero stack, local traffic and spills, the 64-register pipeline
   budget, two disassemblers and instruction bytes. Reprice
   1,584 steps, both interior multiplier extremes, both exits
   and the actual word when useful. Compare B, the direct-first
   15-bit control and the cheaper 15-bit expression with the
   new arithmetic. Charge incoming and outgoing scale conversion
   explicitly when required. Report visits, encoded spacing
   and nonempty wait sites. Require better visits and spacing
   than B and the matched short alternatives for timing priority.
   Check exposure to wait costs and peak block duration.
4. Use one low-priority host thread, local compiler and public
   prime-search inputs. No GPU, Colab or new candidate labels.
   A compilation win may motivate a separate device test. Only
   paired timing with full conversion, checkpoint, retry and
   verification costs can change the conditional 93,490.705158
   T4-year estimate at probability 0.500089126765061.

## Arithmetic check · December 23

The [integer check](gfn_discovery_compact_lift.py) and
[generated-header test](gfn_discovery_compact_match.py) pass.
The native panel and timed device comparison are pending.

Write \(T_j=T/q_j\). The new cofactor
\(f_j=(t_jq_j+k_j b_j)T_j/L\) is even since the numerator
vanishes modulo \(2L\). Its ratio to the previous cofactor
modulo q is \(-1/(2^{19}L)\). Multiplying the fixed scales
by a square root of \(-2^{46}\) restores the inverse square
normalization. Such roots exist since all q are 1 modulo
four. Transport the even variable representative r as before.
For the integer to project D and incoming bit \(\beta\),
\(D=\sum f_jv_j+\lambda T\) with \(\lambda\bmod2=\beta\).
Multiplying by L yields
\[
 LD = BT + \sum k_j b_j T_j v_j,\qquad
 B=\sum t_jv_j+L\lambda.
\]
The guard on \(|D/T|\) is 0.995042293 rounded upward.
Including the residual gives \(|B|\le133,578,432<L\).
Thus the signed word of the wrapped sum
\(16\sum t_jv_j+2^{31}\beta\) is exactly \(16B\).
Divide the displayed equality by L in each variable field
to obtain the exact output rows. Fixed fields use their
individual cofactor. Total emission mass is bounded by
4,262,661,090 below \(2^{32}\).

Put \(F=\sum k(\sum_{\rm group}v_j\gg3)\) for groups of at
most three fixed words with identical k. The magnitude is at
most 1,711,558,903. Replacing \(LD/T\) by \(Y=B+F/65536\)
costs at most \((7\sum k_j+\sum k_j|v_j|/q_j)/2^{19}\).
With \(\mu=aT/C\) and \(M=\operatorname{round}(32768\mu)\)
the quantized target is \(MY/2^{42}\).

* Packed uses \(m=\operatorname{round}(64\mu),g=M-512m\),
  \(X=16B+\lfloor F/4096\rfloor\) and
  \(W=\lfloor X/512\rfloor g+(F\bmod4096)\operatorname{round}(m/4096)\).
  Then \((Xm+W)/2^{37}\) incurs at most \(2304/2^{37}\)
  additional error. The terms in the numerator bound are
  256 for the shift, 4095/2 for rounding and 1/2 for the
  omitted fine product. The maxima for absolute X and W
  are 2,137,672,774 and 1,763,377,273.
* High uses \(m=\operatorname{round}(128\mu),g=M-256m\),
  \(z=\lfloor Fm/2^{32}\rfloor+\lfloor256Bg/2^{32}\rfloor\).
  The price in error for \((Bm+65536z)/2^{34}\) is bounded
  by \(2/2^{18}+|F|/2^{51}\) for the two floors and the
  omitted product. Including the draw, \(|z+4d|\le553,953,173\).

Including quantization and incoming carry, the error bounds
are 0.000038721 and 0.000047093 rounded up, both below
4/65536. These are coefficient bounds, independent of the
short-ring tests.

**Host tests.** For each method, 3,136 positions in the seven
fixtures checked 34,496 outputs, with 84 connected squares.
Peak observed errors in parts per billion rounded down were
21,625 and 27,782. Each saw 1,603 negative and 1,533 positive
lifts. Omitting the residual changed 3,124 quotients. Omitting
the incoming bit affected 827 lifts, and perturbing the first
weight changed all 3,136. Another 3,388 synthetic cases tested
signed boundaries and both outer draws. The first attempt used
descending indices for CELLS. Switching those five fixtures
to ascending order as specified by their source fixed the
radix assertion.

The C++ host harness used Clang with undefined-behavior
sanitization and GMP, length 16 and physical normalization.
It compared the generated formulas to the original implementation
on both schedules with 1,612 mixed and 1,565 plain steps each.
The paired and linear realizations agreed word for word for
both short and packed. One mixed step at 484 with multiply-high
changed the parity map while representing the same integer.

| Different valid parity maps per 128 threshold cases | 0 × 1 | 0 × 3 | 8 × 1 | 8 × 3 |
| --- | ---: | ---: | ---: | ---: |
| Short 484 | 66 | 60 | 68 | 69 |
| Packed or high 484 | 63 | 70 | 60 | 59 |
| Short 538 | 63 | 73 | 67 | 69 |
| Packed or high 538 | 52 | 73 | 63 | 67 |

Each difference was followed for two more steps. The harness
rejected 164 injected faults including eight stale conversions.
Checkpoint tests covered all 61 multipliers, 2,196 imports and
3,904 redraws. In the pinned offline environment run
`python -B gfn_discovery_compact_lift.py` and
`python -B gfn_discovery_compact_match.py`. Their final
single-threaded Apple M4 runs respectively used 1.28 / 1.29
and 4.93 / 6.19 CPU / wall seconds, 78,020,608 and 198,393,856
resident bytes. Earlier iterations, including a first pass
of the header checker, were additional. The [price checker](gfn_discovery_compact_price.py)
reproduced the 484 baseline from the archive. The proposed
variants still require the matched build before any decision
about device time.

## Extra comparison before reading native counts

On the summed counts also test every fixed nonnegative
combination of visits, encoded spacing and wait sites. Compare
a trial with the cheapest of base, short and straight at the
same prices. Give two results. First, for the first mixed word
after warmup, evaluate the best attainable relative saving
using the price cones of the controls. Second, certify a
uniform ceiling over all 1,584-step words, independent choices
of exit multiplier and both cases of zero or one round trip
through the conversion. To bound the cheapest control from
above, use any convex average of the controls. Optimize the
average over the componentwise ratios to the challenger. A
mixture in the proof is a comparison inequality, with no
switching of implementations inside the search.

Compare peak block work separately for each metric, keeping
non-job costs common where their instructions agree. Use the
original one-poll protocol. The extra comparisons measure
sensitivity of a static model and do not earn GPU-time credit.

## Native result · December 23, 2026

**Retire these three wrapped implementations.** On both schedules,
at every fixed nonnegative price of the three summed metrics with
at least one positive price, some control is cheaper. The matched
controls are B, the paired 15-bit version (short) and the direct
15-bit version (straight). Compare each price against the cheapest
of those three. The entries below are percent savings. Each of
the last-column bounds covers every 1,584-step word, both final
multipliers and either zero or one scale round trip.

| d | Trial | First word, zero trips | First word, one trip | Uniform ceiling |
| ---: | --- | ---: | ---: | ---: |
| 484 | Packed | −0.406761 | −0.414106 | −0.406761 |
| 484 | High | −0.655431 | −0.656733 | −0.655431 |
| 484 | Linear | −0.330403 | −0.330292 | −0.330292 |
| 538 | Packed | −0.637226 | −0.638658 | −0.637226 |
| 538 | High | −0.875681 | −0.875359 | −0.803273 |
| 538 | Linear | −0.498651 | −0.498484 | −0.498460 |

The first words after 28 warmups have 800 and 799 interior
triplings respectively and exit multiplier one. The B totals
are 230,414,886,974 visits, 489,359,784,594 spacing and
13,218,040,491 wait sites. For every non-B method one conversion
round trip adds 45,416,448 visits, 177,340,416 spacing and
7,208,960 wait sites. The standalone directions cost 31 and 32
visits per warp. One table starts at offset zero. The initial
audit expected the two equal 32-visit paths of the linked pilot
and missed a separate alarm path for partial warps. The corrected
audit checks both success paths and both alarm branches.

For control vectors \(C_i\), trial \(T\) and prices \(w\),
the relative saving is \(1-(w\cdot T)/\min_i(w\cdot C_i)\).
With a fixed cheapest control, the ratio is extremal on a ray of
its price cone. Independently choose nonnegative \(a_i\) summing
to one and bound every component of \(\sum_i a_i C_i\) by the
same component of \(\lambda T\). This proves a saving at most
\(1-1/\lambda\). At fixed exit and conversion count both sides
are affine in the interior count, so only its two ends need
checking. The [exact bound](gfn_discovery_compact_bound.py)
includes a dual witness that no common control mixture gives
a smaller maximum ratio. For one word both methods agreed.
The uniform bound can be conservative because its dual can mix
exits. Each separate peak metric also favors a control across
all corners, straight for visits, short for spacing, B for waits.

**Why the new projection lost.** For the ordinary carry at
multiplier one, packed takes 381 versus 351 visits at 484 and
380 versus 350 at 538. Of those 30 extra instructions, 29 are
after the indexed shuffle. Linear takes 304 versus 286 visits,
and 303 versus 285. Twelve of its 18 extra instructions come
after the shuffle. In both comparisons six signed wide products
become six unsigned wide products. Carrying the high sign word
through the fixed-field outputs costs six extra multiplies and
six adds in linear. Paired also expands the cross terms, sign
extraction and carry additions. This happens without extra global
memory traffic. A regular step has 65,024 such warps.

**Controls after charging conversion.** First-word percentage
savings relative to B, and the strict upper bound on the price
of one wait site in spacing units for a win over B across every
word under the spacing-plus-waits model, follow.

| d | Control | Visits | Spacing | Wait sites | Wait price below |
| ---: | --- | ---: | ---: | ---: | ---: |
| 484 | Short | 2.594591 | 1.487849 | −3.732584 | 14.757426 |
| 484 | Straight | 5.519598 | 0.752880 | −2.163358 | 12.884226 |
| 538 | Short | 2.639637 | 1.572709 | −2.947721 | 19.752552 |
| 538 | Straight | 5.564673 | 0.816371 | −2.163358 | 13.970549 |

The [source and launch replay](gfn_discovery_compact_link.py)
checked the archived 484 B source byte for byte. MPFR rounding
in both directions agreed on the two 1,048,576-bit multiplier
scripts, including the independently known prefixes. The shared
launcher gave 662 calls and 2,098,476 launches per replay.
All twelve linked executables passed the [native audit](gfn_discovery_compact_price.py)
with seven kernels each, both resident multipliers at 64 registers,
no spills or stack and pinned noncarry code. Both disassemblers
agreed with the bytes. All four [conversion builds](gfn_discovery_compact_scale.py)
used 14 registers per direction and zero spills.

To reproduce, use the pinned host environment with assertions.
Stage into a fresh ROOT with the reference source directory OLD.
For the build, copy ROOT and the link, scale and gfn_fourth_link.py
scripts to an aarch64 Debian 13 guest with GCC 13.3, NVCC
13.0.88, cuobjdump and nvdisasm 13.0.85 under /var/tmp/gfn-cuda.
The build selects C++17, -O3 and sm_75. Return the whole built
tree to the host for the last three commands.

~~~sh
python -B gfn_discovery_compact_link.py stage ROOT --baseline OLD
python -B gfn_discovery_compact_link.py record ROOT --baseline OLD
python -B gfn_discovery_compact_link.py build ROOT
python -B gfn_discovery_compact_link.py verify ROOT --baseline OLD
python -B gfn_discovery_compact_price.py ROOT
python -B gfn_discovery_compact_bound.py ROOT
~~~

| Run | CPU seconds | Wall seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Stage | 1.33 | 1.60 | 92,602,368 |
| Record | 3.25 | 4.35 | 109,199,360 |
| Compiler children in the single-core guest | 65.00 | 66.30 | 344,113,152 |
| Verify | 1.45 | 1.68 | 92,585,984 |
| Uncharged prices | 1.98 | 2.47 | 98,975,744 |
| Separate scale check | 0.93 | 1.17 | 78,413,824 |
| Combined bounds | 1.79 | 1.85 | 96,174,080 |

Setup, preliminary runs, retries and opcode diagnosis are
additional. The temporary guest was stopped and removed.
No GPU or Colab timing. Retain the conditional estimate in the
protocol. The next practical question is whether the short or
straight 15-bit implementation beats B on the current transform
when paying actual waits, checkpoint conversion, recovery and
verification. Static visits alone cannot settle that comparison.
