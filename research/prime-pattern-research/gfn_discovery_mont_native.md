# Native evaluation of a paired modular reduction

## Protocol before native compilation · December 22, 2026

Use the two [paired layers](gfn_discovery_mont_pair.md) at
depths 3 and 6 with the original 142-epoch dispatch. Static
virtual instruction visits increased by 3%, but the signed-only
build had a similar pattern and saved native visits. Compare
the emitted instructions with both archived, pinned controls
K and signed for d = 484 and 538 at both multipliers. Regenerate
all input scales, two carry rows and the witness. Keep the
same wrapping operation, inverse, middle layout, barriers and
field count. Use a disposable single-core 1 GiB Linux guest
for compilation with the existing CUDA 13.0.2 archives and
g++-13. Use one low-priority thread, no GPU, the two existing
compiler inputs and the 64 published moduli.

1. Test the current paired code and a version computing the two
   low multiply-adds independently. Look for one wide product
   feeding two high extractions per pair. Check whether instruction
   selection, register pressure, wait sites or extra reads cancel
   the nominal ten-operation reduction over K.
2. At the two preceding skips try producing the already scaled
   low words for the next plain arms. Use each parent's existing
   two slots. Try separate additions and a variable high addend.
   This could eliminate one or two operations per quartet.
   Require exact equality with the paired code after the two
   layers at every physical start, both child orientations,
   signed edges and seeded interior inputs. Damage a role or root
   to check sensitivity. Use the existing full-host chain for a
   candidate that improves the compiled costs.
3. Check the original generated sources, both disassemblies,
   resource contracts and encoded control words. For 32, 33,
   1,537 and 1,584 steps charge standalone and cooperative work
   and exits. Check summed and peak warp visits, instruction
   spacing and sites with a dependency wait mask. Include a
   separate assessment of the forward kernels to isolate the
   benefit of the new arithmetic over signed. Require improved
   summed and peak spacing over both controls on both inputs and
   improved summed visits over K to pursue hardware timing.
   Review any wait, traffic or residency penalty first. No
   elapsed-time credit from static counts.

## Additional low-word form before compilation

For \(A=q-2\), \(B=Aw\bmod R\), \(h=[yt/R]\) and
\(D=yw-qh\), form \(V=By+h=AD\bmod R\). The plain parent
can also return \(U=Ax+V,\ U-2V\), and the weighted parent
\(Y=x-qV,\ 2x-Y\). Both parents cost one rounded high, two low
multiply-adds and one three-input addition under the ideal
model. Include this folded version with both preceding-layer
choices in the comparison. The new paired children take the
precomputed low word directly. The target is 80 nominal
operations over 17 layers, including only two paired layers.

## Sign-extension follow-up before the second build

The folded layout took 632 visits and 1,445 spacing units per
forward path at d = 484, versus 609 and 1,333 for K. Its 16
shared wide products reached pairs of high extractions. The
following skips acquired 16 unsigned high products and a series
of sign extensions and corrections. Check whether supplying
both outputs of each paired split through a 32-bit identity move
recovers signed high products. Do this on the original pair and
the folded variant. For the latter also constrain just the next
skip's rounded multiplication by expressing it as a signed wide
multiply-add with a half-limb offset. Compare all costs by the
same rule as above. These are device-side instruction selection
changes to identical host expressions.

## Decision

All eight versions missed the joint spacing criterion. The
best, folded_narrow, reduced full summed visits by 2.565225%
versus K and 0.724301% versus signed at 1,584 steps. Its
summed spacing improved by 0.157057% against K and **worsened
by 0.257766%** against signed. The peak spacing also missed
signed. Retire these variants from the hardware queue under
this rule. The [existing cost model](gfn_discovery_prefix42.md)
retains 95,750.485438 T4-years. The compiled counts give no
new elapsed measurement.

## How the neighboring layers combine

The [paired split](gfn_discovery_mont_pair.md#exact-paired-split)
consumes a plain input x through the low word of \(Ax\) and
the weighted input y in full. At the previous layer both
outputs feed plain inputs or both feed weighted inputs. For
base 2 at local depth 1, the plain case is integer offset
divided by two equal to group. For base 32 at local depth 0
it is offset below four. The [generated code](gfn_discovery_mont_native.py)
applies that choice at compile time.

Replace the parent root value w by \(B=Aw\bmod R\) in the
same table slot and retain the rounded reciprocal t. Since
\(qA=-1\bmod R\), the word \(V=By+h\) equals \(AD\bmod R\)
and \(-qV=D\bmod R\). Hence the plain pair gives
\(A(x+D),A(x-D)\) and the weighted pair gives \(x+D,x-D\)
as required. All operations here use low words. The child's
high extractions still receive the original weighted values.
The existing signed range proof applies to the original
inputs. The separate form computes the two additions directly.
The upper form places the variable low sum in the high
addend of an unsigned 64-bit expression. The folded form uses
the first sum twice to form the second. Each prepared child
omits its own multiplication by A.

**A limited obstruction to saving another extraction.**
For \(q=1,103,626,241\), \(w=-258,002,562\), take the eight
points in \(\{0,4\}\times\{0,4,-4,8\}\) and also \((36,8)\).
Their x, y and \(W=yw+R/2\) all vanish modulo four and the
high word of W is always zero. For \(z=yw\pm x\) take k
as the centered residue of \(-q^{-1}z\bmod R\), and compute
\((z+qk)/R\) exactly. The two results have nine distinct
ordered residue pairs modulo four. If only one additional
arbitrary word and one bit may be supplied, subsequent
operations preserving congruence modulo four can produce at
most eight such pairs. This excludes the shortcut for those
representatives and operations. Additional right shifts,
comparisons and changes of representative fall outside the
argument.

## Verification

* The [local C++ check](gfn_discovery_mont_native.cpp) compared
  the four other initial versions with paired at 2,176 starts
  in 64 fields. It used 139,264 rows with edge values, unit
  vectors and seeded inputs. The expected preconditioning
  changed 870,400 parent words. All 8,912,896 child words
  agreed and all 2,176 damaged roots were detected.
* The full two-square host replay passed for paired and
  folded_narrow at d = 484. Each checked 46,137,344 internal
  words through 142 epochs, both multipliers, the wrap and
  five corrupted transfers. Each of two restarts checked
  25,165,824 ordinary words and rejected three parity faults.
  The device-only narrowing moves are checked at compilation.
* Rebuilt sources agreed with the archived inputs for both
  controls and all 16 trials. Both disassemblies agreed for
  every image. The [native audit](gfn_discovery_parity_native.py)
  checked the embedded binary digests, control words, barrier
  shapes, spill and stack limits, and required residency.
  All new images used 64 registers in the columns and pipelines
  and 80 in the middle. Both multipliers agreed. At both d
  values the standalone forward path and each cooperative
  forward path had 16 shared wide results, each feeding two
  high extractions. Paired and parallel had identical binaries
  after normalizing the anonymous symbol tag.

### Cooperative forward paths

These are instruction visits, encoded issue spacing and the
number of sites carrying a dependency wait mask. The two
radices agreed throughout. The last two columns count signed
and unsigned high multiply-adds.

| Form | Visits | Spacing | Waits | Signed high | Unsigned high |
| --- | ---: | ---: | ---: | ---: | ---: |
| K | 609 | 1,333 | 35 | 72 | 0 |
| Signed | 578 | 1,322 | 35 | 72 | 0 |
| Paired or parallel | 635 | 1,474 | 34 | 72 | 16 |
| Separate | 632 | 1,452 | 32 | 72 | 16 |
| Upper | 656 | 1,467 | 34 | 64 | 16 |
| Folded | 632 | 1,445 | 32 | 72 | 16 |
| Narrow | 560 | 1,379 | 37 | 88 | 0 |
| Folded narrow | 555 | 1,349 | 33 | 88 | 0 |
| Folded mad | 592 | 1,381 | 34 | 72 | 0 |

The narrow identity moves recovered signed high operations
and removed 77 visits from folded. The explicit wide rounding
version used 35 signed wide operations versus 19 for the two
narrow versions. The standalone folded_narrow forward triple
was (539, 1,274, 29) versus K (592, 1,249, 39) and signed
(563, 1,191, 34).

The original audit assumed equal middle counts across the
controls. K actually has (1,327, 2,825, 61) with 56 global
loads and 584 lane bytes. Signed and the new versions have
(1,298, 2,803, 63) with 57 loads and 588 bytes. The new
versions match K's forward reads, 35 loads and 328 bytes
cooperatively and 34 loads and 324 bytes standalone, saving
one load and four bytes on each versus signed. All inverse
read counts match. The final comparison uses each linked
image's own costs throughout.

### Full slices

The [accounting](gfn_discovery_parity_work.py) includes both
standalone columns, all middle launches, cooperative epochs
and the carry exit. The peak sums separate retimed maxima
per metric. Grid synchronization, dynamic stalls and cache
effects require hardware measurement. Positive values below
are percent savings for folded_narrow versus the named control.

| Steps | Control | Sum visits | Sum spacing | Sum waits | Peak visits | Peak spacing | Peak waits |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | K | 2.566088 | .151150 | .160357 | .937467 | .155159 | 1.118606 |
| 32 | Signed | .725773 | −.286735 | 2.518198 | .040701 | −.068981 | 2.443435 |
| 33 | K | 2.566061 | .151333 | .155507 | .935974 | .155337 | 1.114852 |
| 33 | Signed | .725728 | −.285837 | 2.517429 | .040047 | −.067933 | 2.442630 |
| 1,537 | K | 2.565225 | .157053 | .003780 | .889343 | .160912 | .997569 |
| 1,537 | Signed | .724302 | −.257784 | 2.493401 | .019623 | −.035188 | 2.417496 |
| 1,584 | K | 2.565225 | .157057 | .003681 | .889313 | .160916 | .997493 |
| 1,584 | Signed | .724301 | −.257766 | 2.493385 | .019610 | −.035167 | 2.417480 |

## Reproduction

Use the [host environment](gfn_discovery_full_trits.md#reproduction)
and [archived controls](gfn_discovery_signed_branch.md#compiler-results).
Stage into an empty TRIALS directory. For the build transfer
the trials, gfn_discovery_mont_native.py, gfn_discovery_parity_native.py
and gfn_direct_sass.py to the guest and return the built directory
to the host for the audit. CONTROLS contains the skipped and
shift subdirectories for each d.

~~~sh
python -B gfn_discovery_mont_native.py host
python -B gfn_discovery_mont_native.py chain --modes paired folded_narrow
python -B gfn_discovery_mont_native.py stage TRIALS
python -B gfn_discovery_mont_native.py build TRIALS --toolkit /var/tmp/gfn-cuda
python -B gfn_discovery_mont_native.py audit TRIALS --controls CONTROLS
~~~

One low-priority M4 thread used 3.34 CPU seconds for the
local check, 29.52 for the two replays and 2.96 for the
completed audit. Peak RSS was 351,862,784 bytes. The disposable
one-core 1 GiB Debian 13 ARM64 guest used g++ 13.3 and NVCC
13.0.88 targeting sm_75. All seven cached CUDA 13.0.2
archives passed digest checks. The two batches used 32.50
and 19.15 child CPU seconds and at most 352,876 KiB RSS.
Preliminary checks and failed assertions are additional.
The guest was removed after verification. Zero GPU or Colab
use. The original 43-bit outcomes and reserved five-set
labels stayed sealed.
