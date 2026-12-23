# A 32-bit predecessor and one fewer barrier per carry tile

## Scope and gates · December 21, 2026

The [compact carry](gfn_scale_projection_ring.md) communicates
one 64-bit slope and eleven quotient residues per position. The
[generator](gfn_ring_arithmetic.py) gives the slope a separate
32-bit representation for warp exchange. Check both multipliers,
both physical radices, the original two probability budgets and
the full signed word bounds. Keep the original carry at each
slice exit. Use the [host replay](gfn_projection_chain.md) for
arithmetic, position tags for data ownership and Clang sm_75
for generated virtual instructions. Native resources and execution
time remain open.

## Rounding and signed range

Let \(B=2^{60}-12203\cdot2^{32}=1152869093120933888\).
An exploratory sweep included shifts up to 190,000 in magnitude.
The exact rational search over \(|u|\le16384\) with
\(B=2^{60}+u2^{32}\) minimizes the original
[projection error](gfn_scale_projection.md#choosing-the-common-denominator)
at \(u=-12203\), giving \(E=4.535545313513\cdot10^{-10}\)
rounded upward. Only feasibility matters. Keep
\(T=\sum_j t_j\operatorname{round}(B/q_j)\),
\(h=\lfloor(T+2^{59})/2^{60}\rfloor\),
\(V=T-hB\). Pass
\[
 S=\lfloor(V+2^{28})/2^{29}\rfloor,\quad
 K=\operatorname{round}(2^{76}aQ/(BC^2)),\quad
 P=\lfloor(\pm S)K/2^{17}\rfloor .
\]
The sign is negative at the wrap. The quotient uses \(P/2^{30}\)
for the predecessor. This leaves one 32-by-32 product, with
both operands converted to signed 64-bit integers before
multiplication. Store K as an unsigned 32-bit value.

The absolute top bound 8,050,662,754,185,810,944 leaves room
for the lift bias \(2^{59}\). The change from B to \(2^{60}\)
in the rounding rule costs at most
\(|T||B-2^{60}|/(B2^{60})\). Adding E keeps the error below
.005, recovering the right h for \(|c|<.495Q\).
For every allowed lazy input \(|h|\le7\),
\(7(B/2^{32})<2^{31}\) and
\[
 |V|\le2^{59}+7|B-2^{60}|,\quad
 |S|\le1074425192,\quad K\le4171412736,\quad
 |SK|\le4481870929788045312 .
\]
The signed bounds also cover inputs outside the guard.
The fractional correction bound is 4,046,584,698. All
eleven signed output and Montgomery numerator inequalities
pass with the new correction. The paired internal sum keeps
the existing unsigned wrap.

Write \(\rho=Q/C^2\). The extra rounding in S changes
\(V/B\) by at most \(2^{28}/B\) and
\(|2^{29}S|<.501B\). Including quantization of K, final
floor, the fractional row and inverse tail, the absolute
error is bounded by
\[
 3\rho(E+2^{28}/B)+.501B/2^{77}+2^{-30}
       +8093105671/2^{55}+10^{-10}.
\]

| Upper ratio | Earlier B with 32-bit rounding | New B with 32-bit rounding | Allowed |
| ---: | ---: | ---: | ---: |
| 11,200 | .000035327 | .000027111 | 2/65536 |
| 21,216 | .000063298 | .000047736 | 4/65536 |

Both earlier sufficient bounds fail after 32-bit rounding.
Both new bounds meet the [existing conditional budgets](gfn_scale_projection.md#a-one-sided-rounding-bound)
for independent uniform 16-bit draws at the frozen input.
The physical radices and the two endpoints gave 6,384 exact
checks of the predecessor projection. Sign reversal and a
damaged shift each failed on all 6,336 nonzero cases.

## Warp transfer

Each carry warp retains the preceding tile's final S in lane
31. During initialization the first warp publishes 32 signed
inputs, then its odd lanes publish 16 edge slopes into disjoint
locations 32 through 47. The block barrier precedes the other
warps' reads. On every tile, lanes 0 through 30 send their own
S, and lane 31 sends its retained S. Every lane receives from
its predecessor modulo 32 by the same full-mask shuffle. Lane
31 saves the new final S for the next iteration.

The quotient barrier still follows every input read and
precedes every in-place emission. Quotient slots and the grid
synchronization between epochs retain their original ordering.
All 2,097,152 position tags matched. Replacing the edge by
the current last slope damaged 65,536 seams. Reversing the
wrap convention damaged position zero.

At both shifts Clang emitted 4,236 and 4,237 virtual
instructions for multipliers 1 and 3, against the earlier
4,241. Each body includes one indexed shuffle. Static block
barriers fell from seven to six, including the grid stub.
Each of the 32 carry blocks avoids 128 regular block barriers
and 128 rounds of 64-bit shared slope loads and stores. The
grid still uses 129 synchronizations. The carry storage
shrinks from 28,288 to 24,128 bytes. The column storage
still determines the 32 KiB allocation. The new loop-carried
register can affect native occupancy.

## Connected replay

Use the earlier [fixtures](gfn_projection_chain.py) with
Random(20261221650). Measure unequal digits under the new
rounding rule without imposing the older quantizer's specific
tie outcomes. Keep the decoded modular checks after every
square, signed ranges, ternary carry relation, export,
redraw, damage and restart checks. The generated arithmetic
uses the production normalization with direct convolution
on host at lengths 32 and 256 under UBSan.

| Shift | Inputs | Steps | Modified steps | Exports | Redraws | Unequal steps | Unequal exits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 41 | 974 | 371 | 464 | 164 | 31 | 7 |
| 1 | 43 | 994 | 377 | 480 | 172 | 34 | 9 |

All modular checks passed. The 16 unequal exits represent
the same integers. The host exercises the lane arithmetic
directly. The scheduler check uses tags independently of
the host arithmetic.

## Separate two-tile screen

A second hypothesis would pair two tiles in each epoch.
The 44 column blocks would each forward one old 16-column
piece before writing the matching new inverse into the
same addresses. The 32 carry blocks would process both
tiles sequentially. Four scratch tiles suffice at tile
index modulo four. Two pairs overlap. Grid barriers would
fall from 129 to 65, saving 90.59 µs at the
[empty-grid rate](gfn_ring_probe.md#native-results).
That amount corresponds to 27.65 MiB at 320 GB/s.

A temporary extension of the [sector model](gfn_warp_ring.cpp)
replayed 66 epochs e, using its phase and striped orders
separately in each pass. First visit forward tiles
\(2e-4,2e-3\) and carry \(2e-2\). Then visit inverse
tiles \(2e,2e+1\) and carry \(2e-1\). Skip out-of-range
tiles and invert 127 in place during the first pass of
epoch zero, replacing the scheduled late inverse. Read its
halo before the first carry. The fully associative 4 MiB
LRU model gave 573.266 and 573.345 MiB, up from 360.141
and 445.391 MiB. The low-bit 16-way model gave 371.325
and 372.906 MiB, illustrating cache-policy sensitivity.
Defer this layout. The model gives no device timing.

## Reproduction and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_ring_arithmetic.py
~~~

The final M4 run took 9.19 CPU / 10.25 wall seconds,
peak RSS 197,787,648 bytes. Including the earlier run,
four exploratory Python checks and the two-tile simulation,
the total was 24.78 CPU / 28.53 wall seconds, peak RSS
197,836,800 bytes. No GPU or cloud allocation. Retain the
[matched costs](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
pending native occupancy, spill checks, connected device
arithmetic and measured sustained rates.
