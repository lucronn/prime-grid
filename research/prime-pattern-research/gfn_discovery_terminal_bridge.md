# A local wrapping split and a joined reduction for the parity square

## Protocol before computing · December 21, 2026

Keep the [measured parity](gfn_discovery_cadence.md) layout,
the 18 external layers, 64 eligible fields, signed carry and
41-bit candidate evidence. The [fully wrapping graph](gfn_discovery_torus_native.md)
lost issue spacing on repeated high products. Apply wrapping
only at the deepest forward split. Encode the two signed
inputs near \(2^{32}a/q,2^{32}wb/q\), combine modulo the
word size, then decode to the two centered residues. This
could replace a plain fold, one root product and two input
half folds costing 11 instructions with two encodes and two
decodes costing six. Per 16-word middle path the gross saving
is 40 instructions before constant preparation. Retain the
first 17 signed layers and the signed inverse. Try the shared
one-word deep quotient plus reconstructed limb. Also test
storing the exact low limb in that slot, retrieving the
quotient from the existing ordinary or inverse root by the
deep orientation bit. Keep the root bank size fixed.

An independent proposal is to add and subtract the positive
and negative 64-bit octet accumulators before Montgomery
reduction. Centered inputs bound both dots, potentially
saving all eight negative half folds against two additional
32-bit operations per pair. Check both an ordinary wide join
and a chained second dot starting at the first subtotal, with
difference twice the first minus the sum. Compare against
the wrapping split alone and the original parity square.

* Recompute input bounds and the tightest decode margin over
  all fields. Check the 64-bit partial sums, signed reduced
  joins, first two inverse levels and final carry bounds.
  Test deterministic endpoints, independent random rows,
  wrong weights, double scaling and sign damage with seed
  20261221994. Compare the sixteen outputs with direct signed
  polynomial squares modulo the parent relation. Test every
  deep root selector at production length on the benchmark
  fields. Require bitwise equality between exact and compressed
  centered outputs and between the two joined variants.
* Check the actual generated layout with Clang integer safety
  checks and the existing 142-epoch host replay including both
  multipliers, parity, carry, restart and guard damage. Price
  root loads and the weighted additions. Inspect virtual and
  where available linked sm_75 code, keeping other phases
  fixed. Count visits, issue spacing, waits, memory and
  occupancy for complete 32 and 33 step slices. Require
  improvement in visits and spacing with matched resources
  before considering device measurements. Compare the implied
  campaign sensitivity to 98,766.185452 T4-years at equal
  nominal delivery odds. Credit only verified device timings.
  Low-priority CPU, single-thread offline arithmetic, zero
  GPU or Colab budget and no reserved outcomes.

## Compiler follow-up before the second build

The first linked builds sent widened decoded values to the
64-bit dots. The 86 wide sites fell to 18–19 while total
visits rose from 1,422 to 1,662–1,687. Apply the existing
explicit 32-bit decoder boundary to both outputs of the
wrapping split. Rebuild all four variants with the same
two controls. Test for recovered signed wide operations and
recheck complete slice prices. The move copies the low 32
bits in device code. Host arithmetic is identical.

## Exactness on the last split

The [generator](gfn_discovery_terminal_bridge.py) changes only the
last forward split and the square that follows it. Set \(R=2^{32}\),
\(h=\lfloor q/2\rfloor\), and let brackets denote nearest rounding
with half ties up. Store \(Rt+u=[R^2r/q]\) for \(r=1\) or the
oriented root. The encoder \(E_r(a)=at+[au/R]\pmod R\) has error
at most \(B(|a|)=1/2+|a|/(2R)\) in word units. Decode the signed
representative of \(E_1(a)\pm E_r(b)\) by multiplying by q,
dividing by R and rounding. An error strictly below \(R/(2q)\)
recovers the centered residue.

The [compressed root calculation](gfn_discovery_torus.md#range-certificate)
recovers the low limb from the signed low word of \(-qt\) and the
unit root. It replaces one B term by \(1/2+|b|B(h)/R\). The exact
version stores u in the same slot and obtains t from the existing
ordinary or reciprocal table. Both use a spare eight-byte unit
slot per field. Each field bank still occupies 2,831,232 bytes.
Preparing exact low limbs adds 131,072 rounding operations per
field at setup, a cost to include in later timing.

For an ordinary selector, let the two halves be A,B and the root
be w. Squaring \(A\pm wB\) modulo \(X^8\mp w\) and joining by sum
and difference times \(w^{-1}\) gives twice the square modulo
\(X^{16}-w^2\), scaled by the Montgomery factor \(1/R\). For a
reversed selector the halves arrive swapped. Then
\(B\pm w^{-1}A=\pm w^{-1}(A\pm wB)\), so both squares gain the
same \(w^{-2}\) scale. The two octet wraps and the inverse join
continue to use the ordinary roots. This accounts for bit 1 in
the zero-based selector.

The joined version forms both 64-bit combinations of the raw
octet accumulators P and N before reduction. The chained version
starts the second dot at P and recovers the difference as
\(2P-(P+N)\). The reduced combinations are congruent to the
sum and difference of the separate finishes. With
\(z=\lfloor(qR/2+h^2)/R\rfloor\), each partial dot has magnitude
at most \(D=\max_{0\le i<8}((i+1)h^2+(7-i)hz)\). This bounds
the doubled subtotal, running sum and difference by \(2D\).
The code checks \(2D+Rq/2<2^{63}\) and the signed representatives
after reduction. The usual fold and root product then meet the
[parity inverse bounds](gfn_discovery_parity_check.py).

| Bound over 64 fields | Value |
| --- | ---: |
| Maximum input after 17 forward splits | 2,141,433,635 |
| Minimum decoding margin, compressed | 0.415222595673 |
| Minimum decoding margin, exact | 0.447251857062 |
| Largest wrapped word cap z | 622,709,520 |
| Largest combined dot cap | 5,419,665,401,996,902,400 |
| Separate and joined finish caps | 1,749,500,541 and 1,813,677,304 |
| Later inverse and output caps | 2,141,433,607 and 826,942,377 |

Both minimum margins occur at q = 1,103,626,241. An independent
implementation reproduced the bounds and checked 20,480 split
words and square coefficients. The [C++ oracle](gfn_discovery_terminal_bridge.cpp)
checked all 8,388,608 root selectors. In 121,464 cases the
compressed low limb differed by one. All four split outputs
agreed on 24,576 vectors, with 393,216 coefficients checked
against direct sixteen-term squaring. All 1,024 root substitutions
and all 24,576 mutations each of scale and wrap sign were detected.

The [physical CPU replay](gfn_discovery_parity_chain.py) at d = 484
passed for both joined and chained. Each checked 46,137,344
inverse and carried words over 142 epochs, a second full-width
step with multiplier three, two 25,165,824-word restarts, five
damaged transfers and three parity faults per restart. The
sparse restart crossed the wrap. These checks use Clang with
undefined-behavior instrumentation. The explicit move executes
only in the CUDA path.

## Linked T4 code

Across d = 484 and 538, the initial compiler output used 72
unsigned wide multiplies with extra sign corrections in each
alternative. The 18–19 count in the initial diagnosis covered
only signed wide instructions. The explicit 32-bit move restored
the signed lowering in every case. The seven other device
functions per build matched the control within each d, including
scheduling bits. Each middle kernel used 80 registers per thread
and 17,408 bytes of shared memory per block, allowing three blocks
per SM. Both builds had two barriers, 16 global stores and zero
spills. Direct inspection of the embedded ELF code independently
reproduced the counts.

| Mode | Initial PTX | Initial visits / spacing | Revised PTX | Revised visits / spacing / waits | Signed high / wide | Global loads / lane bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Control | 1,945 | 1,422 / 2,908 | 1,945 | 1,422 / 2,908 / 67 | 171 / 86 | 56 / 580 |
| Compressed | 1,913 | 1,662 / 3,336 | 1,954 | 1,387 / 2,928 / 65 | 195 / 86 | 58 / 592 |
| Exact | 1,912 | 1,668 / 3,375 | 1,953 | 1,392 / 2,920 / 60 | 194 / 87 | 59 / 596 |
| Joined | 1,895 | 1,687 / 3,347 | 1,936 | 1,383 / 2,869 / 60 | 194 / 87 | 57 / 588 |
| Chained | 1,902 | 1,677 / 3,300 | 1,944 | 1,387 / 2,837 / 61 | 194 / 87 | 57 / 588 |

The PTX column uses the Clang d = 484 probe. Visits, spacing and
waits use both linked NVCC builds. The extra 64-bit load for
joined and chained reads the same unit slot across a warp, at
offset 0x22230 from the field bank. Eleven distinct values
supply the grid. Requested lane bytes overstate incremental
traffic when reads are coalesced or cached.

### Whole-slice comparison

All values below are percent reductions in static counts versus
the linked control. The [schedule calculation](gfn_discovery_parity_work.py)
includes both boundaries, the pipeline and 45,056 middle warps
per square. The sums count all assigned work. The peaks use the
retimed critical path at each price separately.

| Mode | Steps | Pricing | Visits | Encoded spacing | Wait sites |
| --- | ---: | --- | ---: | ---: | ---: |
| Joined | 32 | Sum | 1.151994 | 0.542222 | 4.113424 |
| Joined | 32 | Peak | 1.096265 | 0.518398 | 3.920562 |
| Joined | 33 | Sum | 1.151972 | 0.542203 | 4.113196 |
| Joined | 33 | Peak | 1.096193 | 0.518358 | 3.920176 |
| Chained | 32 | Sum | 1.033841 | 0.987123 | 3.525792 |
| Chained | 32 | Peak | 0.983828 | 0.943749 | 3.360482 |
| Chained | 33 | Sum | 1.033821 | 0.987088 | 3.525597 |
| Chained | 33 | Peak | 0.983763 | 0.943677 | 3.360151 |

The initial builds cost 7.089057–7.827500% more summed visits
at 33 steps. The revised compressed and exact splits alone
still increase summed spacing by 0.278053% and 0.166832%.
Only joined and chained clear both preregistered comparisons.
Chained has the largest minimum reduction across visit and
spacing counts. It saves 35 visits per middle warp and adds 23
high multiplies. In a sensitivity that charges additional cost
only to high multiplies, 35/23 = 1.522 extra visit equivalents
per high would erase its visit advantage. For joined the tie is
39/23 = 1.696. These ratios omit latency, load effects and
execution overlap.

## Campaign sensitivity

The [discrete replay](gfn_discovery_parity_depth.py) at 80.773
bits gives 1,619,814 primaries, 3,226,561 retry grants, and
nominal delivery 0.500088714359. Holding supply, proof, screening,
overhead and verification charges fixed, run the same totals
function with both arithmetic rates multiplied by x.

| x | Pilot T4-years | Integration T4-years | Savings using larger bill |
| ---: | ---: | ---: | ---: |
| 1 | 98,766.185452 | 98,730.007362 | 0 |
| 0.99 | 97,828.790875 | 97,793.580004 | 937.394577 |
| 1.01 | 99,703.580028 | 99,666.434719 | −937.394577 |

The pilot rate-sensitive amount is 93,739.457661 T4-years,
also obtained from the [direct count](gfn_discovery_smooth_twist.py)
using 330,727,760 mixed and 2,097,151 plain steps per primary,
plus the retry allowance. The 1% scenarios test sensitivity.
Actual GPU time remains unmeasured for these variants. Keep the
control price. A matched device comparison should start with
chained against control on identical bases, draws, warmups,
restarts and mixed and plain intervals, including root setup
and independent endpoint verification.

## Reproduction and resources

In the [existing offline environment](gfn_discovery_survival.md#reproduction-and-resources)
use one low-priority thread and assertions enabled. Run
`gfn_discovery_terminal_bridge.py` with `local`, `ptx`,
`chain --mode joined` and `chain --mode chained`. Use
`ptx --initial` to reproduce the first PTX output.
For the [native comparison](gfn_discovery_terminal_native.py)
run `stage DIRECTORY`, then `build DIRECTORY --toolkit CUDA_ROOT`
on Linux ARM64 with NVCC 13.0.88, g++ 13.3.0, sm_75, and then
`audit DIRECTORY` on the host. Stage in separate fresh directories
for each version, adding `--initial` at stage and audit for the
first. The audit regenerates the source and verifies the linked
images against pinned digests using the [existing symbol normalization](gfn_discovery_torus_native.py).
For the sensitivity table use the nominal half-window inputs
of `panel` with `totals(case, phases, hist, x)` at each stated x.

On the M4, final local, revised PTX, joined and chained host
checks used 2.55, 4.53, 12.45 and 12.54 CPU seconds respectively,
peaking at 351,911,936 bytes RSS. The two native batches used
27.94 and 27.67 CPU seconds in a disposable single-core guest,
peak 352,648 KiB. The final native audits used 1.51 and 1.48
CPU seconds and the pricing replay used 8.05. The guest was
removed. No GPU or Colab allocation. The 42-bit holdout stayed
sealed.
