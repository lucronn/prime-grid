# Two-halo exit for the scaled five-factor carry

## Protocol · December 21, 2026

The [timed slice](gfn_ring_segment.cuh) pays for a standalone
inverse column and ordinary carry at its end. Compare both
against the [tile-major endpoints](gfn_aligned_octet_tiles.md#address-identity-and-ordinary-endpoints).
Keep all eleven planes in tile order at the input to the
carry and emit the separate natural plane-major image.
Use 256 threads per block with two preceding coefficients,
both signed wrap decisions and both multipliers. Compile
the direct raw and shift-scaled raw plans at both survivor
endpoints. Predict a cheaper combined inverse and exit
than the packed ordinary five-factor carry on identical
addresses. Reject any change in ownership, missing halo,
failed word congruence, virtual spill, call or lost barrier.

Test every physical address and final partial block.
Use the [reduced host fixtures](gfn_discovery_direct_host.py)
for arithmetic with extreme coefficients and draws. Damage
the two signed inputs and the first halo separately. Check
the unpermuted outputs with the same integer oracle. Charge
all started lanes at the existing virtual tariff. Compare
to the paid endpoint adjustment and to the original
cooperative control. No candidate labels, GPU, cloud,
target powers or elapsed credit. Run one low-priority
local thread.

## Physical order and two halos

For block b and lane l let \(p=254b+l-2\) and
\(i=p\bmod 2^{21}\). The [exit kernel](gfn_discovery_direct_exit.cuh)
reads the inverse in tile order, with \(i=4096r+32t+c\).
Field j reads \((11t+j)16384+32r+c\). Its destination
is \(2^{21}j+i\) in a separate buffer. Disjoint images
preserve the two earlier inputs across block boundaries.
The store retains the digit scale of the selected plan.
Conversion to the protected twelve-field image is an
additional [checkpoint operation](gfn_discovery_direct_short.md#boundary-and-tests).

All 256 lanes load a coefficient and publish six signed
words in groups of four and two. Following the first
block barrier, lanes 1 through 255 use the previous
six words, negating them at \(i=0\), and publish h.
After the second barrier, lanes from 2 with \(p<2^{21}\)
emit using the previous h, negating it at \(i=0\).
Lane 1 of the first block computes h at the final
ordinary position from the unsigned pair of indices
\(2^{21}-2,2^{21}-1\). Both its inputs retain their
ordinary signs. Neither halo emits. All threads reach
both barriers, including the 126 padded lanes at the
end of the last block.

The [driver](gfn_discovery_direct_exit.py) checked all
23,251,712 input addresses in 8,257 blocks. A stale
field stride changed 21,137,920. Exactly 2,097,152
positions were emitted once, including 128 in the
final block. Per block the shared payload is 7,168
bytes. The generated PTX uses one four-word, one
two-word and one scalar access in each direction
and two block barriers. The virtual kernel has no
local storage accesses or calls.

The host used the same staged functions with a smaller
pitch and 4,096 positions, checking the emitted natural
output through the [integer replay](gfn_discovery_direct_host.py).
The direct version uses the original inverse weights.
The shift version uses the [field-specific scales](gfn_discovery_direct_short.md#two-ways-to-remove-the-recoveries)
and a shifted final sum. Both use raw intermediate
representatives. For both arms, both surviving endpoints
and multipliers 1 and 3, all **32,768 positions and
360,448 output words** passed the range, congruence
and signed carry identity checks under UBSan. Reversing
either wrap decision or zeroing the first halo changed
all eleven words at digit zero in all eight fixtures,
264 changed words. The fixtures and integer oracle
are shared with the cooperative experiment. Physical
parallel execution remains untested.

## Standalone price

The [per-slice tariff](gfn_aligned_octet_tile_price.py)
already charges \(9P+8L\) extra instructions for moving
the ordinary five-factor endpoints into tile order, with
\(P=11\cdot2^{17}, L=8257\cdot256\). It gives no credit
for shortening the ordinary carry relative to the
[770-instruction control](gfn_aligned_octet_transform.md#compiler-comparison).
Compile both standalone columns as well as the exit.
Counts below are Clang 22 virtual sm_75 instructions
per launched lane, charging every site for every lane
including the halos and padding.

| Layout and carry | Forward | Inverse | Carry A = 1 | Carry A = 3 |
| --- | ---: | ---: | ---: | ---: |
| Ordinary natural | 1,039 | 1,022 | 641 | 643 |
| Ordinary tiled | 1,045 | 1,025 | 649 | 651 |
| Tiled direct, low / high S | 1,045 | 1,025 | 535 / 536 | 535 / 536 |
| Tiled shift, low / high S | 1,045 | 1,041 | 495 / 496 | 495 / 496 |

The first matched run rejected equal counts across
endpoints. Charge the larger count independently per
role. The middle is identical in all tiled arms before
the separate [common regrouping](gfn_aligned_octet_tiles.md#regrouping-result-and-matched-control).
The direct and shift endpoint estimates below use
\(4999.562/8033501696\) microseconds per virtual
instruction. Against the ordinary tiled exit the
combined inverse and carry save 148.650975 / 151.281966
µs for direct and 186.914253 / 189.545244 µs for shift,
in multiplier 1 / 3 order. These estimates include
the **16 additional inverse instructions** for shift.
That cost applies to the standalone inverse once per
slice even when the inner cooperative loop already
includes its own inverse changes.

The previous charge is +18.599514 µs per slice.
If allowing zero benefit from carry reductions, add
14.356536 µs for the shift inverse, taking its charge
to **+32.956050 µs**. Direct stays at +18.599514.
At full virtual transfer relative to the 770 control,
replace the previous charge by −299.750361 µs for
direct or −338.013640 µs for shift. This second
sensitivity also credits the older five-factor
carry reduction. Do not add the matched and full
estimates together.

With [matched quotas](gfn_discovery_scale_bridge.md#prices-at-matched-discovery-odds)
of J primary jobs and K retry starts, one extra
microsecond per slice is
\[
 \frac{313882283J/33+(18874367J+1.05\cdot2^{20}K)/32}
 {10^6\cdot31557600}
\]
T4-years on the existing fractional-slice model.
This gives .515626770 / .520835796 years nominally
and at .99 density. The shift inverse alone adds
7.402614 / 7.477398 years. Full endpoint transfer
saves 164.149718 / 165.808011 years for direct or
183.879289 / 185.736896 for shift relative to the
previous per-slice charge. These are corrections
to the [retimed sensitivity](gfn_discovery_direct_price.md#retimed-paths).
The underlying supply, screening, retry, verification,
proof and audit assumptions apply. Neither approach
requires feature generation, training or inference.
The upper-endpoint count is a two-case sensitivity,
with no measured timing interval. Retain **0% elapsed
savings, 1×** pending native register, spill, sustained
slice and checkpoint conversion tests.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_direct_exit.py
~~~

The final replay used 7.14 M4 CPU / 7.66 elapsed
seconds. Including the failed template instantiation
and rejected endpoint equality gives 17.36 CPU /
19.07 elapsed seconds, peak 149,176,320 bytes.
No GPU or cloud use.
