# Carrying branch signs through a generalized Fermat square

## Protocol before building · December 22, 2026

The [current timed method](gfn_discovery_preheat.md#cost-decision)
uses the skipped transform with one call per full interval. Each
four-layer forward run still spends seven operations per corrected
pair on the original signed floor calculation. The [previous
biased version](gfn_skip_bias_scout.md#compiled-comparison) fused
the final shift and addition on reversed pairs only. Test whether
returning the negative sum on *every* corrected pair can make the
same fusion work for ordinary pairs. A uniform sign on the inputs
to each terminal octet disappears in the square.

There are eight corrected layers before the wrapping split, each
with \(11\cdot2^{20}\) pairs per square. The gross target is
92,274,688 fewer scalar instructions, or 2,883,584 fewer warp
visits before setup. Try both an arithmetic shift with an addend
and a signed product by four with the same high addend. Start
with the pinned skipped layout and the original physical fields.
Compare both tested configurations d = 484 and d = 538, including
the two cooperative multipliers. Preserve the existing root bank,
inverse, carry, draw, restart and cost policies.

* Check each orientation against an independent signed floor
  expression over all 64 eligible fields, including shift edges,
  exact divisions and half ties. Check the induced sign at every
  four-layer output, all production starts and the mapping to the
  terminal. Reject loss of the low unit or a single misplaced sign.
  Require the full d = 484 host replay under undefined-behavior
  checks, both multipliers, parity and damaged restarts.
* Compile the whole comparison offline on one low-priority core
  with the [same sm_75 tools](gfn_direct_sass.md#reproduction).
  Compare the two disassemblies, resource limits, signed high and
  wide products, memory, visits, encoded spacing and waits. Use
  both summed and peak costs at 32 and 33 steps. Require gains
  in visits and spacing on both bases to justify pursuing this
  version on hardware. No GPU allocation or new candidate labels
  in this experiment. Keep the 42-bit outcome sample sealed.
* A secondary approach chooses the cheaper biased fold only
  where the next operation on both outputs is a weighted product.
  Check the range argument before implementing a variation. Seek
  independent derivations of both routes and retain failures.
  The nominal cost stays at 97,720.966577 T4-years pending new
  independent elapsed evidence including overhead and proof.

## Inverse extension before compiling it

On 33 steps the shift version removed 1.853787% of visits
and .435924% of summed encoded spacing. Try combining it with
the complementary offset \(1-c\) on the inverse. Compute the
positive sum and weighted-minus-plain in each corrected pair
whose products go straight into the next join. Where that
difference has the opposite sign, compensate in the next
rounded multiplication. Use both the exact half correction
and, separately, the standard half with permission to differ
by q. Compare all four-layer inverse registers to the original
signed calculation, including ties, and require the same full
replay and cost checks before further testing. Keep the shift
version as the baseline for incremental improvement.

## Follow-up before final offline builds

The exact inverse reduced summed spacing by .802300% in
combination with the signed branch, at the expense of
3.547151% more wait sites. Inspection also found a scalar
reread from a four-word table entry. Compare the following
full builds against the exact version and the current timed
layout, keeping the exact inverse.

* Use the \(1-c\) offset for both directions. This reverses
  both signed outputs of each corrected split. A four-layer
  run contains two such splits along each path. Check the
  corresponding output signs modulo q.
* For each choice of offset, pass the second quotient at
  local depth one through a 32-bit register before reuse.
  Check actual loads and compiler cost. Require improvement
  on both spacing figures over the exact version and no
  additional loaded bytes over the timed control before
  preferring a replacement. Use the same two configurations,
  launch limits and signed host tests.

## Load check after register caching

Register caching retained the extra scalar load. The linked code
read the fourth word of the same 16-byte entry. Replace the
depth-one load with one explicit four-word load from that aligned
entry. Compare the exact version with this change and a hybrid
using the exact inverse only in the middle kernel. The latter
targets the nine extra inverse wait sites in the cooperative
columns. Compare actual reads and require the three summed
and three peak counts to beat the timed control at both lengths
for a version to improve all six metrics. Inspect the exact
version without the explicit load in the middle-only hybrid too.
End the offline comparison after this test.

## Corrected forward pair

Use \(R=2^{32}, K=R/4, L=R/2, c=(q-1)/2\). In the
[skipped transform](gfn_discovery_centered_pair.md#paired-arithmetic),
after any swap let a be the plain input and b the weighted
input, with centered root w and nearest quotient \(t=[Rw/q]\).
The corrected output in ordinary order is \((s,d)\), in
reversed order \((d,-s)\), where
\[
 x=a-q\lfloor a/K\rfloor,\quad y=bw-q\lfloor bt/R\rfloor,
 \quad s=x+y-q,\qquad d=x-y.
\]
The [new generator](gfn_discovery_signed_branch.py) returns
\((-s,d)\) on ordinary pairs and keeps the reversed pair.
Every field has \(2^{19}\mid q-1\), so
\(cq-c=(q-1)^2/2\equiv0\bmod R\). Form
\[
 j=\lfloor a/K\rfloor+c,\quad h=\lfloor bt/R\rfloor+c,\quad
 T=qj-a,\quad D=qh-(bw+T).
\]
Modulo R, \(T=c-x,\ D=d,\ 2T+1+D=q-x-y\). The last
expression uses the high bit of the word for \(-q\) as
the incoming low bit in a left funnel shift. The high
multiply-add forming h uses the constant \(cR\). Its
magnitude is below \(2^{62}+2^{30}R=2^{63}\). All final
signed outputs are in the original symmetric
[forward envelope](gfn_skip_layers.md#signed-range-certificate).
The low arithmetic uses unsigned words including the
intermediate partial sum. Moving the plain shift into
a signed product by four adds high products in machine
code. Keep the explicit shift.

### Why the signs disappear

Within a four-layer run the corrected local depth zero
negates registers 0–7 relative to the ordinary split.
Corrected depth two adds a sign on registers 0,1,4,5.
Groups 2 and 3 at depth two already used the reversed
split. The intervening and following skipped pairs always
consume two values with the same sign. Thus the resulting
factor \(\eta(r)\) is −1 for \(r=2,3,6,7\), +1 otherwise.
This induction holds in each field because the folds,
floors and rounded products all preserve the required
field values. Odd symmetry of signed rounding would fail
at ties.

On entering another run, each prior group supplies all
16 coefficients of its subproblem. The pre-exchange mask
only permutes positions within that group. The four
successive run indices for a deep selector i are its four
low hexadecimal digits. Its remaining high bit comes
from the first uncorrected split. Thus its 16 terminal
inputs have the common field multiplier
\(\prod_{j=0}^3\eta((i\mathbin{\gg}4j)\bmod16)\).
Of 131,072 selectors, \(2(16^4-8^4)/2=61,440\) have
negative sign. An independent replay of the column and
middle address permutations agreed on all 2,097,152 input
positions. The linear wrapping pair preserves the common
factor and squaring removes it. The shared-offset variant
negates both corrected outputs relative to this version.
There are two corrected steps per path in every complete
run, so the same final sign test applies.

## Exact inverse

The [inverse implementation](gfn_discovery_signed_inverse.py)
uses \(k=1-c\), so \(kq\equiv c+1\bmod R\). Replacing c by
k in both high offsets and using \(X=a-jq=x-c-1\) gives
\[
 \delta=bw-X-hq=y-x,\qquad 2X+1+\delta=s\pmod R.
\]
Every pair now returns the positive sum. The consuming
weighted product takes either \(\delta\) or \(-\delta\).
The two child groups feed opposite sides of a join.
The even group uses \(+\delta,-\delta\) on its two positions
and the odd group uses \(-\delta,+\delta\). At the final
join the first four positions use the negative sign and
the second four the positive sign.

For a subtracted product, use
\[
 -\lfloor(-bt+L)/R\rfloor=\lfloor(bt+L-1)/R\rfloor .
\]
This implements the original tie rule exactly, including
the increment in the low limb of the high multiply-add.
Using L in both places is also correct modulo q. The
following two checks show why a test on the signed words
alone would be misleading.

* At \(q=1,085,276,161\), selector 11,264, negating the
  [test octet](gfn_discovery_signed_branch.cpp) changes
  the first signed terminal result from 1,081,931,154
  to −3,345,007. The difference is q.
* At the same q, inverse base 512, start 522, put
  569,983,528, 536,870,912, 14 and 268,435,456 at
  positions 0, 4, 8 and 12 with the other words zero.
  Two ties give outputs 1,073,925,339 and −1,096,626,983
  at position zero for the exact and relaxed rules. The
  difference is \(2q\).

## Alternative using the next weighted input

The [weighted subset](gfn_discovery_weighted_subset.py)
changes four of the eight corrected pairs at each eligible
depth. Both results immediately enter weighted positions.
First apply the plain fold and use the cheaper skipped pair
instead of the corrected pair. This permits an asymmetric
range on just those inputs. Put \(p=\max(q-K,2(K-q))\),
\(h=\lfloor q/2\rfloor\), \(C=R/16\), and M equal to the
incoming bound. The next skip sees plain magnitude at most
\(P=q+p+\lceil Mh/R\rceil\) and weighted range
\([q-W,W]\) up to sign, where
\(W=q+p+\lfloor(Mh+qL)/R\rfloor\).

Use \(L+\sigma C\) as the high addend in that skip, with
\(\sigma\) the product of the interval orientation and
the sign of \(Rw-qt\). The next bound is
\[
 P+\lfloor(qL+\max(Wh-qC,(W-q)h+qC,qC))/R\rfloor.
\]
It follows by taking the endpoints of the interval and
both extremes of the absolute root error in \([0,h]\).
Swap the descendants of any flipped root and flip its
mirror too. This preserves the squared-root relation
and the negative-reciprocal mirror. At local depth one
the resulting addend is smaller on odd groups and at
depth three on groups 5 and 7. This needs two constants
and no per-word sign test.

All 64 fields passed with a peak of 2,143,678,931 and
2,798,080 root flips. Omitting the descendant exchanges
failed at every flip. Omitting or reversing the extra
bias gave generic envelopes of 2,224,352,013 and
2,305,025,096, both above the signed limit.

There is a separate limit on eliminating the plain fold
itself. Consider full independent residue supports and
outputs \(s=x+z+c_1,d=x-z+c_2\) in signed words, after any
fixed sign changes. For each x the possible weighted z
values cover all residues, even if the representative
depends on x. Write \(\Delta\) for width and \(Q=q-1\).
At maximum x the sum of the separate output maxima is
at least \(2\max x+c_1+c_2+Q\). At minimum x the minima
sum to at most \(2\min x+c_1+c_2-Q\). Thus
\(\Delta s+\Delta d\ge2\Delta x+2Q\), so a plain input
must have width at most \(R-1-Q\). After an uncorrected
split with input width at least \(2Q\), some child has
width at least \(3Q\). At the largest field this exceeds
the next plain input limit by 119,537,665. This excludes
feeding both children straight into uncorrected plain
inputs under that support and fixed-sum condition. Routing
them to weighted inputs avoids this obstruction.

## Arithmetic evidence

The [signed harness](gfn_discovery_signed_branch.cpp) and
[full-width replay](gfn_discovery_parity_chain.py) ran
under Clang undefined-behavior instrumentation.

* At all 8,738 four-layer starts in each of 64 fields the
  local tests compared 14,540,032 individual split probes,
  including 559,232 forced half ties before checking both
  orders. All 26,843,136 forward words passed the modular
  sign comparison. All 559,232 misplaced-sign controls
  and every omitted-unit control were detected.
* Of 26,843,136 inverse words the exact version matched
  every signed output. The relaxed version differed on 90
  signed words, with all field values correct. Separate
  probes forced 280,326 opposite half ties. The exact
  choice had the same compiler metrics as the relaxed one.
* The d = 484 host tests covered the shift, weighted,
  exact, rounded, shared cached and middle vector variants.
  Each passed the same 142 epochs with 46,137,344 inverse
  and carried words, the multiplication by three, two
  25,165,824-word restarts, the seam draw change, five bad
  transfers and three parity faults per restart. Register
  caching and explicit device loads are CUDA-only. The
  host tests share the arithmetic with the corresponding
  ordinary loads.
* For the middle version, a separate full-length
  [geometric-series oracle](gfn_discovery_parity_transform.py)
  used both d = 484 and 538 plans with their actual
  scaling coefficients, signed extremes and three
  perturbations. It verified 46,137,344 field outputs.
  Corrupting the scale changed all 46,137,344 values and
  changing the root changed 40,370,176. The minimum margin
  to a field's carry cap was 67,985,581.

## Compiler results

Only `middle` improved all six arithmetic counts at all four
lengths on both inputs. It uses the signed forward split in
both kernels and the exact inverse joins only at bases 512 and
8192. Keep `exact` as a second timing candidate. It saves more
instructions and has more dependency wait sites. The additional
spacing and load criteria for replacing it were never both met.

The [audit](gfn_discovery_signed_branch.py) checked both
disassemblies, the instruction bytes in the 24 pinned sm_75
images, eight kernels per image, both carry multipliers,
occupancy requirements and zero spills. After the two filename
and namespace substitutions, the 11 kernel and dispatch headers
of each skipped control matched the archived timing source.
The isolated eight-kernel executables and the timed 25-kernel
executable use different compilation units. A new timing trial
must check the actual combined build.

For L steps the [schedule accounting](gfn_discovery_parity_work.py)
charges one forward column launch, L middle launches, L−1
cooperative pipelines, one inverse column launch and one
carry exit. The sums count warp instruction visits, encoded
issue distances and sites with a nonempty dependency mask.
The peaks use the separately retimed maximum for each measure.
The [cooperative paths](gfn_discovery_direct_paths.py) omit
grid synchronization. The counts estimate static work.
Dynamic stalls, cache hits, overlap and elapsed time require
device measurements.

Percent reductions from `skipped` at 33 steps follow. Negative
entries indicate additional work. The two inputs agreed on
all 88 rows across 11 variants, four lengths and two aggregations.

| Mode | Sum visits | Sum spacing | Sum waits | Peak visits | Peak spacing | Peak waits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `shift` | 1.8538 | 0.4359 | -2.4229 | 0.8963 | 0.2231 | -1.3610 |
| `product` | 1.6701 | -1.1599 | -1.8216 | 0.8330 | -0.9524 | -0.7782 |
| `weighted` | 0.2474 | -0.3794 | -1.1824 | 0.1234 | -0.3611 | -2.0927 |
| `exact` | 2.8697 | 0.8023 | -3.5472 | 2.3845 | 0.7887 | -5.4626 |
| `rounded` | 2.8697 | 0.8023 | -3.5472 | 2.3845 | 0.7887 | -5.4626 |
| `shared` | 2.8697 | 0.6605 | -6.0864 | 2.4120 | 0.3278 | -6.1590 |
| `cached` | 2.8697 | 0.6086 | -2.3066 | 2.3845 | 0.4203 | -3.1131 |
| `shared_cached` | 2.8697 | 0.6051 | -4.8458 | 2.4120 | 0.2226 | -3.8095 |
| `vector` | 2.0028 | 0.6060 | -2.8881 | 1.5656 | 0.4227 | -2.5190 |
| `middle` | 2.4105 | 0.4645 | 0.7753 | 1.4212 | 0.2504 | 1.6849 |
| `middle_vector` | 1.4836 | -0.4204 | 1.4731 | 0.6007 | -1.1817 | -0.5202 |

The one-call schedule gives these percent reductions.

| Mode | Steps | Sum visits | Sum spacing | Sum waits | Peak visits | Peak spacing | Peak waits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `middle` | 1,584 | 2.410672 | .442259 | .641873 | 1.393571 | .223239 | 1.583621 |
| `middle` | 1,537 | 2.410672 | .442274 | .641959 | 1.393589 | .223256 | 1.583687 |
| `exact` | 1,584 | 2.874173 | .795618 | -3.828239 | 2.375067 | .781975 | -5.783851 |
| `exact` | 1,537 | 2.874170 | .795623 | -3.828056 | 2.375073 | .781979 | -5.783643 |

An independent reconstruction from the dispatch and disassembly
for 1,584 steps gave 230,917,687,284 visits for the control
and 225,351,018,484 for `middle`. The corresponding spacing
sums were 500,775,884,372 and 498,561,156,692. Two independent
inspections found the desired shift/add fusion in the forward
path. The `shift` build uses 32 signed high address calculations
with shift two and 32 high address calculations with shift one
for the split pairs in each of the forward and middle roles.

### Sensitivity to synchronization and reads

**Synchronization.** Price one successful polling pass per
block at each of 141 barriers in each cooperative pipeline.
On these pinned `skipped`, `middle` and `exact` images the
converged path uses instruction indices 10–18, 22–25, 68, 69
and 73 on all 32 warps, plus 26–61 once per block. Indices
are zero-based 16-byte instruction positions. Both multipliers
on both inputs gave the same [decoded controls](gfn_skip_root_stalls.py).
The extra charge per pipeline over 40 blocks is 3,090,720
visits, 12,470,040 spacing units and 400,440 wait sites.
Adding equal charges to both sums gives **2.360656%, .425487%
and .607397%** savings for 1,584 steps with `middle`.

A further polling iteration follows positions 62–66 and 55–61,
adding 12 visits, 50 spacing units and one wait site for that
block. The spacing difference of 2,214,727,680 divided by
\(1,583\times141\times40\times50\) is **4.961241**.
Five extra iterations per block per barrier on average would
erase the summed spacing advantage. This is a sensitivity to
an unknown difference in polling. No iteration frequencies
were measured.

**Reads.** For `middle` and `exact`, the forward pipeline,
standalone forward column and middle kernel request 332, 328
and 588 bytes per lane, up from 328, 324 and 584. The inverse
column still requests 328 in the pipeline and 324 standalone.
The extra scalar accesses duplicate the fourth word in a
16-byte `RootTwin` load. In `middle` see pipeline instructions
1,725 and 1,735, forward column 330 and 331, and middle 854 and
855. The scalar load comes first in the middle kernel.

At 45,056 warps per role there are 90,112 extra warp loads or
11,534,336 extra lane-requested bytes per step. The forward
base-32 plane starts at byte 0x44580 and the inverse base-8192
plane at 0x73380 in a bank. Each warp accesses two successive
16-byte entries, starting at an even entry. Enumerating the
16 and 4,096 warp positions respectively gives one aligned
32-byte sector per scalar instruction, or **2,883,584 sector
bytes** per step before cache reuse. Actual DRAM traffic is
unknown. For a separate sensitivity, a penalty of 15.5161
extra issue-distance units per duplicate warp load would use
up the same 1,584-step spacing gain. Explicit vector loads
eliminated the duplicate at a cost in other metrics.

## Cost decision

Retain the [measured-method projection](gfn_discovery_preheat.md#cost-decision)
of **97,720.966577 T4-years** at conditional 50.008871% delivery.
Replaying the three archived reports reproduced the decision,
including the first failed d = 484 timing result. The longest
connected check reached 4,780 of 332,504,890 exponent steps
on the prior method. This signed variant has host arithmetic
checks and offline compiler counts only.

Use 31,557,600,000 milliseconds per T4-year. Multiplying
312,013,152 mixed and 1,048,234 plain steps per primary by
5.386190571241010 and 5.350468649519840 ms respectively and
funding 1,619,814 primaries gives **86,549.139793 T4-years**
of eligible arithmetic. A real 1% elapsed reduction across
these steps would save **865.491398 T4-years** or 4.6838
hours per funded position. The hypothetical total would be
96,855.475179 years, .885676% lower with screening, setup,
retries, checkpoints, proof, 164 independent replays and
audit held fixed.

| Relative density | Primaries | Current T4-years | Years saved if eligible time falls 1% | Hypothetical T4-years |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,619,814 | 97,720.966577 | 865.491398 | 96,855.475179 |
| .99 | 1,636,177 | 98,689.637240 | 874.234399 | 97,815.402841 |
| .95 | 1,705,849 | 102,814.138635 | 911.461214 | 101,902.677421 |

The assumptions matter more than this illustrative gain.
With 1% lower density and a larger quota to restore the
target odds, a 1% eligible-time reduction would leave the
budget 94.44 T4-years above the current nominal model. The
[fixed-quota calculation](gfn_discovery_skipped.md#sanity-check-of-the-reference-odds)
gives 49.6601% delivery at .99 density. The experiment used
zero new candidate outcomes. Deep survival and prime density
remain uncertain.

A decisive comparison would time `skipped`, `middle` and
`exact` in matched, thermally stable, connected one-call
intervals starting from independently verified later
checkpoints. Charge setup, redraws and restores. Verify
normalized digits against GMP and independently check field
ranges, carries, parity, witness and restart validity.
A match modulo the field alone misses the parity-transfer
faults in the [trajectory tests](gfn_discovery_parity_chain.cpp).

## Resources and reproduction

Use the [pinned Python and Linux toolkit setup](gfn_direct_sass.md#reproduction).
The offline compiler ran on a disposable, low-priority,
one-core, 1 GiB Debian 13 ARM64 guest using g++-13 13.3.0
and CUDA 13.0.88 targeting sm_75. All seven archives matched
the NVIDIA manifest. The initial link could not find the
device runtime and static runtime. Setting the toolkit's
`lib64` symlink to `lib` resolved it. The successful build
batches used 117.425924 guest CPU seconds with a peak of
353,548 KiB. Guest setup and the first failed link are
additional. The guest was stopped and removed.

Final low-priority host checks on the M4 used the following
resources. CPU seconds are the sums of user and system time.
For multiple runs the memory column lists the maximum.

| Check | CPU seconds | Peak resident bytes |
| --- | ---: | ---: |
| Weighted range | 1.07 | 68,812,800 |
| Signed local probes | 4.90 | 226,443,264 |
| Six trajectories combined | 114.15 | 351,879,168 |
| Geometric oracle | 7.21 | 178,110,464 |
| Pinned compiler audit | 2.57 | 93,782,016 |
| Oracle repeat | 7.24 | 177,799,168 |
| All-build audit repeat | 2.84 | 96,600,064 |
| Historical receipt repeat | 3.62 | 131,547,136 |

Development probes, separate source and address checks and
independent inspections are additional. This experiment used
zero GPU time and zero Colab units. The 42-bit sample stayed
sealed.

Run the host commands with the project environment. Use an
empty `TRIALS` directory for staging. Transfer it and the four
scripts `gfn_discovery_signed_branch.py`,
`gfn_discovery_terminal_native.py`,
`gfn_discovery_parity_native.py` and `gfn_direct_sass.py` to
the guest for the build. Return the built directory for audit.
The historical verification uses the local archived receipts.

~~~sh
python -B gfn_discovery_weighted_subset.py
python -B gfn_discovery_signed_branch.py local
python -B gfn_discovery_signed_branch.py chain --modes shift weighted exact rounded shared_cached middle_vector
python -B gfn_discovery_signed_branch.py physical --modes middle
python -B gfn_discovery_signed_branch.py stage TRIALS --modes skipped shift product weighted exact rounded shared cached shared_cached vector middle middle_vector
python -B gfn_discovery_signed_branch.py build TRIALS --toolkit /var/tmp/gfn-cuda --modes skipped shift product weighted exact rounded shared cached shared_cached vector middle middle_vector
python -B gfn_discovery_signed_branch.py audit TRIALS --modes skipped shift product weighted exact rounded shared cached shared_cached vector middle middle_vector
python -B gfn_discovery_preheat_t4.py --verify 335d60e406e24de2b0915026aa6afd1e
~~~
