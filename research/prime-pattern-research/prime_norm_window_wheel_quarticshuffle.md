# Pairing the last FFT8 across adjacent threads

The [CPU simulator](prime_norm_window_wheel_quarticshuffle.py) matched 6,144 of 6,144 Gaussian output pairs against dense finite-field DFTs. This tests the proposed inner transform. Its effect on GPU time and discovery cost remains unmeasured.

## Register exchange

Use the first two FFT8 stages and writes from [fft512](prime_norm_window_wheel_quarticdevicefft.cuh) in the two-row block of [inner_two_kernel](prime_norm_window_wheel_quarticinner.cuh). At the second transpose, assign linear thread \(t=t_x+64t_y\) the indices

\[
s=\lfloor t/2\rfloor,\qquad r=t\bmod 2,\qquad
\ell=\begin{cases}s&r=0\\63-s&r=1.\end{cases}
\]

Gather slot \(x\) from scratch row \(r\), address \((\ell\mathbin{\mathrm{xor}} x)+64x\). Multiply by \(w^{\ell x}\) and apply FFT8. Its register \(j\) holds frequency \(\ell+64j\). The neighbor \(t\mathbin{\mathrm{xor}}1\) holds the complement to 511 in register \(7-j\).

For \(u\ne0\), negating \(u+512x\) modulo \(512^2\) gives \((512-u)+512(511-x)\). For \(u=0\), the partner is \(-x\bmod512\). In this case multiply right input sample \(n\) by \(w^n\) so physical frequency \(x\) holds logical frequency \(x+1\bmod512\), and undo with \(w^{-n}\) on the output. The two self-paired rows at \(h=0,\ u\in\{0,256\}\) keep separate copies and commit only the left row.

Write \(P[x]=(1+\Omega^{u+512x}\zeta^h)/4\). For each \(j=0,\ldots,3\), prepack phase entry \((\text{group},j,t)\) as

\[
C=\begin{cases}
P[s+64j]&r=0,\\
\overline{P[s+64(7-j)]}&r=1.
\end{cases}
\]

Exchange the neighbor's slot \(7-j\) into \(R\), keeping local \(L\) from slot \(j\). Compute

\[
\Delta=C(L-\overline R)^2,\qquad L'=L^2-\Delta,\qquad R'=R^2-\overline\Delta.
\]

Keep \(L'\) and exchange \(R'\) back to the neighbor's slot \(7-j\). Swapping the inputs conjugates the squared difference, which explains the odd thread's conjugated phase. All 128 threads execute both exchanges within their own warp.

Apply the unscaled inverse FFT8 directly to the registers, multiply by \(w^{-\ell x}\), then undo the second transpose, middle FFT8, middle rotation, first transpose and initial FFT8 in that order. Synchronize before reusing scratch.

## Projected cost per square

For two fields, four roots and 769 groups there are 6,152 blocks. Removing two shared writes and two shared reads per value saves \(6152\cdot4\cdot1024\cdot16=403{,}177{,}472\) logical shared bytes (384.5 MiB), one third of the inner transform's twelve shared traversals. Block barriers fall from ten to seven, with three in each direction and one between them. The exchange costs \(6152\cdot128\cdot8\cdot4=25{,}198{,}592\) lane-level 32-bit shuffles. The two zero-offset groups per root and field add at most \(8\cdot3\cdot512=12{,}288\) pair rotations when skipping the duplicate output.

Benchmark the compiled kernel against the same two-row implementation. Register spills, occupancy, actual shared transactions, phase-table preparation and the relative cost of shuffles determine the net change.

## Why the terminal rotations cannot simply cancel

In the single-channel model, the terminal FFT8, square and inverse with rotations implement a cyclic convolution with wrap factor \(a=w^{8\ell}\). Suppose an ordinary FFT8 has invertible input and output diagonals \(D,E\) around its square and normalized inverse. Polarizing on basis vectors \(i,j\) in odd characteristic requires

\[
E_{(i+j)\bmod8}D_iD_j=a^{\lfloor(i+j)/8\rfloor}.
\]

Comparing \((0,j)\) with \((1,j-1)\) for \(1\le j\le7\) forces \(D_j=D_0q^j\) for \(q=D_1/D_0\). Comparing \((7,1)\) with \((0,0)\) gives \(q^8=a\), and \(E_j=D_0^{-2}q^{-j}\). A post-square frequency multiplier must also be constant, since the product at \((0,0)\) has support only at zero after inversion. Only \(\ell=0\) among the 64 lanes has \(a=1\). This obstruction applies to ordinary single-channel FFT8s with diagonal scaling. More general paired circuits remain open.

## Reproduction

The reference uses dense 512-point transforms over \(\mathbb F_{786431}[i]\), \(i^2=-1\), with \(G=(277563,462606)\), \(\Omega=G^3,\ \zeta=G^{512^2},\ w=\Omega^{512},\ w^{128}=i\). It unpacks even and odd components and expands their square independently. Dense integer sums fit in signed 64 bits since \(2\cdot512\cdot786431^2<2^{63}\). The candidate uses radix-two butterflies and explicit permutations.

Seed 20261220692 covers \((u,h)=(256,0),(1,1),(511,1),(19,0),(0,0),(0,1)\), including both copies of self-paired rows. The simulator checks all \(769\cdot512\) partner indices, four scratch permutations, distinct bank groups for aligned eight-thread transactions, and \(64\cdot8^2=4096\) basis products. Each deliberate fault produced discrepancies.

| Deliberate fault | Incorrect output pairs |
| --- | ---: |
| Omit right phase conjugation | 6,144 / 6,144 |
| Omit zero-offset modulation | 2,048 / 2,048 |
| Use the forward sign on the last twist during inversion | 5,376 / 6,144 |

One low-priority M4 run consumed 0.18 CPU seconds, 0.20 seconds elapsed and 48,857,088 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_quarticshuffle.py
~~~

## Device comparison fixed before timing

Change the [two-row center](prime_norm_window_wheel_quarticshuffle.cuh) only.
Use the same fused carry and three-product rotations on both
arms. Pack the selected 769 phase rows at setup with contiguous
lane addresses at each of four visits. Retain a full phase
array for the control. Time complete chains including the
first recoding, final carry and all intervening kernels.
In the short [rotation test](prime_norm_window_wheel_quarticturn.md) the
center cost 3.421 ms of 11.675 ms. A 5% saving there would
correspond to about 1.47% of the full time with other costs
held fixed. Additional shuffles, longer live ranges and spills
could consume this.

Use the same supervised T4, 150-second cutoff, watchdog and
release protocol. Start with the 16-step fixture at a=83052291.
Require each complete endpoint, the six GMP hashes at 1, 2,
16, both diagnostics, the forced replay, all eight recovery
timings and equal natural recovery counts. Keep all 16 pairs
in the four repeated ABBA lead groups. Require improvement
on pooled time, paired median, both halves and both lead
subsets before advancing to the 96-step fixture at a=83048220.
Apply the same gates there and report sampled clocks and
stage diagnostics. A two-input gain must survive repricing
the full queue at the slower per-arm rates including build,
setup, handoff, corrections, reserve, 40 field exceptions
and independent replay. Hold the same three opening score
floors and independently reoptimize the whole-bit and
quarter-bit tails. Give no timing credit to static counts.

## Compiled implementation and exact CPU replay

The [CUDA kernel](prime_norm_window_wheel_quarticshuffle.cuh) keeps the original
positive offset modulation on the right of the two zero-offset
groups. The first transpose still works within each row.
At the second, adjacent lanes take opposite rows. A block
barrier between reading and overwriting that transpose
protects all four warps. Each neighbor exchange stays within
one warp. The original first row and its negative use separate
shared buffers even when the input rows coincide.

For an independent test the [C++20 verifier](prime_norm_window_wheel_quarticshufflecheck.cpp)
includes the actual kernel a second time. It replaces each
barrier and neighbor exchange by a coroutine suspension,
alternating the order of 128 lanes and double buffering the
values sent to peers. All lanes must reach the same site
on each step. Each simulated block reached all seven barriers
and eight exchanges. The reference uses ordinary residues,
independent radix-two FFTs, explicit even and odd components,
and the original phase derived directly from the generator.

Both field pairs passed. Groups 0, 1, 7, 19, 127, 255,
256, 257, 258, 513, 700, 768 at all four root positions
gave 192 blocks and 180,224 distinct committed pair outputs.
All matched. Reversing the conjugation in one odd lane
of group 1 at root 0 corrupted all 4,096 control outputs.
The two builds and runs cost 2.35 M4 CPU and 2.87 wall
seconds with peak 176,209,920 bytes. A separate dense
simulation reproduced all 6,144 earlier pairs.

Offline Clang 22 compilation of the two configurations
emitted the same static counts on all four fields. Each
modified kernel contains 32 shared loads, 32 shared stores,
seven block barriers and 32 32-bit shuffle instructions.
The matched turn kernel has 48 loads, 48 stores, ten barriers
and zero such shuffles. The CUDA syntax and PTX runs together
used 7.94 CPU and 9.25 wall seconds, peak 222,314,496 bytes.
PTX precedes device register allocation. Device timing
and actual spills remain open. The new validator rejected
20 malformed synthetic logs and retained the earlier archives.

### Lower bound for this division of lane work

At a generic row with all eight diagonal phase factors nonzero,
hold one lane's local input fixed. Independently varying
the partner's Gaussian input R for each slot gives
(p²+1)/2 different possible values of
\(L^2-C(L-\overline R)^2\) in that slot. This follows
from the two-to-one map on nonzero squares in the quadratic
field. The eight partner values are independent because
the input transforms are invertible and the rows distinct.
In a model with fixed input and output ownership and only
fixed-source 32-bit messages, the lane needs at least
\(\lceil 8\log_2((p^2+1)/2)/32\rceil=32\) messages
for any of these four near-64-bit fields. This covers
the generic local problem with arbitrary input rows and
no previously shared partner information. The [interleaved
FFT16](prime_norm_window_wheel_quarticsixteen.md) instead changes the algebra
computed across the two lanes.

### Reproducing the kernel check

Generate `prime_norm_window_wheel_quarticdeviceparams.hpp` with
`prime_norm_window_wheel_quarticemit.params(chain=chain)` in a temporary
include folder. Compile `prime_norm_window_wheel_quarticshufflecheck.cpp`
with Clang, C++20, `-O1 -Wall -Wextra -Werror -Wno-pass-failed`,
`-DQUARTIC_INNER -DQUARTIC_OUTER -DQUARTIC_LIMB=2` and
`-DQUARTIC_SHUFFLE -DQUARTIC_TURN -DQUARTIC_HOST_TEST`.
Add `-DQUARTIC_CONFIRM -DQUARTIC_CHAIN` to the build
with chain true. The [trial controller](prime_norm_window_wheel_quartict4.py)
packages both variants offline with `--shuffle` and
`--shuffle-chain`. The earlier `--turn-chain` measurement
has priority when the provider is available.

## Short T4 result

The [rotation confirmation](prime_norm_window_wheel_quarticturn.md) succeeded.
The subsequent paired center trial **lost all 16 pairs**.
The original two-row kernel with quarter turns took
11.486599 ms per square and the shuffle path 11.574320.
The increase was .087721 ms, .763677%. The paired median
increase was .76664%. Both halves increased (.69410%
and .83314%), as did both lead groups (.78136% and
.74600%). Stop this variant at the short trial.

All six GMP hashes at 1, 2 and 16 passed. Both full
diagnostic and all 32 timed states with top trits agreed.
The forced replay and all eight individual replay checks
passed. The mean additional replay time was 40.676257 ms.
Both arms had zero natural recoveries on the 15 distinct
transitions. Each arm used 256 timed squares.

The center alone rose from 3.312932 to 3.432526 ms in
the separate diagnostic. The control used 112 registers
and the new kernel 128. Each used 16,384 bytes of shared
storage with zero reported spills. These counts do not
isolate the cause of the regression. The new path had the
higher sampled SM clock on average, 1282.97 vs 1261.88 MHz.
Weighting by sampled clock gave a 2.44663% increase.
The six pairs with lower sampled clock on the new path
had a .83343% increase. Memory clock was 5000 MHz.

The control here ran faster than on the earlier allocation.
Use the within-assignment pairs for this comparison.
Keep the earlier **269,031.04 conditional years** on
the [confirmed rotation kernel](prime_norm_window_wheel_quarticturn.md).
The [FFT16 model](prime_norm_window_wheel_quarticsixteen.md) still needs eight
exchanges per thread. At 3.432526 ms for the center, a
hypothetical 4.054% proportional reduction there would
save about .139 ms. The measured .088 ms whole-square
penalty and .120 ms diagnostic center penalty consume
most of that hypothetical gain before extra work.

Receipt `3c0067c2faca4ff7bef7b2c8e3b6b0ce`, report SHA-256
`b2deff500ed45f648cb465a8e8dde612a0f523e230ead62b957615a898f5e7b4`.
Build 19.483 s, setup 1.112457 s, trial 10.918 s and
40.988 s through release with nine meter checks. Estimated
.015029 CU, zero metered. The post-release meter showed
zero assignments and zero rate. Recheck locally with

~~~sh
python -B prime_norm_window_wheel_quartict4.py --shuffle --verify 3c0067c2faca4ff7bef7b2c8e3b6b0ce
~~~
