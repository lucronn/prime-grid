# Recover the carry parity from a dot product and simplify rounded shifts

## Protocol before testing · December 21, 2026

Test two exact changes against the [existing square](gfn_discovery_parity_chain.md).
Both have to preserve the current signed digits and parity
bytes. They need no new search labels. The earlier middle
kernel [saved 14 to 24 native visits per warp](gfn_skip_middle_scout.md#result--december-21-2026)
on another layout with a widened multiply by four. The current
carry uses five XORs for six inputs. Getting their parity from
an existing product can remove at most five logical operations
per projection. Each full internal square performs one
projection per digit plus edge work. At 2,097,152 digits,
five eliminated operations per 32-lane warp would save about
328,000 warp instructions. This is a small opportunity, worth
testing alongside a change to the whole transform.

* H replaces the terminal half-fold quotient by the existing
  signed high product by four rounded to nearest with ties
  upward. L applies the same replacement to the last inverse
  sum. P changes the high/low split of six weights to force
  odd high coefficients. Compare the actual baseline, H, L,
  P and HLP on both the 484 and 538 hardware inputs.
* Prove the rounding identities for signed inputs in range.
  Include the two signed endpoints, every reachable tie and
  its two neighbors, and 4,096 pseudorandom signed inputs
  with seed 20261221974. Check all field bounds, including
  the changed lift error. For both scalar factors, compare
  the original and revised h and level on synchronized integer
  inputs at maximal signed magnitudes, ties and random positions.
  Force the parity representing each possible original lift.
  Include a negative control with one incorrectly even high
  coefficient. Reject any change in level, h or projected parity.
* Rebuild the PTX for each alternative with identical flags and
  the same compiler. Record sites by role and test local storage,
  helper calls, branch targets and the counts of memory operations,
  barriers and shuffles. Flag any increase in sites or memory
  for review. Promote a variant for native analysis only with
  exact arithmetic, a smaller role and no larger role on both
  bases. An earlier native win in a different layout motivates
  recording a wide-multiply PTX regression separately.
* Check combined arithmetic on the existing physical d = 484
  CPU harness with UBSan and both wraps. Use one low-priority
  thread. Retain baseline files and budgets. A favorable static
  comparison needs native resource checks and paired device
  evidence to support a timing reduction.

## Identities

Write \(B=2^{24}\). Both old quotient expressions round
\(x/2^{30}\) with ties toward positive infinity. The exact identity
\[
 \left\lfloor\frac{\lfloor x/2^{29}\rfloor+1}{2}\right\rfloor
 =\left\lfloor\frac{x+2^{29}}{2^{30}}\right\rfloor
 =\left\lfloor\frac{4x+2^{31}}{2^{32}}\right\rfloor
\]
follows by dividing x by \(2^{29}\) with a nonnegative remainder.
The middle expression is used on bounded terminal values only.
The right numerator fits a signed 64-bit integer even at the two
signed 32-bit endpoints.

For the carry, write \(W_i\) for an existing 48-bit-scaled
projection weight, and \(v_i\) for the six fixed-field words.
Choose
\[
 H_i=2\left\lfloor W_i/(2B)\right\rfloor+1,\qquad
 L_i=W_i-BH_i .
\]
Then \(-B\le L_i<B\) and the low bit of
\(t=\sum H_i v_i\) equals the XOR of the six word parities.
The accumulator already gives this bit under unsigned wrap.
With \(u=\sum L_i v_i\), the combination \(Bt+u\) is fixed.

The lift matters because the integer estimate forming the high
quotient can change across a rounding boundary. Put
\(Y=\sum v_i c_i/T\), where \(c_i\) are the odd reconstruction
cofactors and T is the product of the fixed primes. The correct
lift j satisfies \(|Y+j|\le G\) under the [carry guard](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks).
If the unrounded estimate s differs from Y by less than \(1-G\),
then \(-1<s+j<1\). Thus \(j=-\lfloor s\rfloor\) or
\(j=-\lfloor s\rfloor-1\), and parity uniquely selects j.
The low limb now costs at most \(\sum |v_i|/B\) in the scaled
estimate, twice the old bound on that term. The updated
[integer check](gfn_discovery_parity_folds.py) recomputes the
largest error and the signed accumulator inequalities.

Once j is fixed, the final draw projection is
\[
 j\,\mathrm{whole}+
 \left\lfloor\frac{Bt+u+2^{32}\mathrm{draw}+Bj\,\mathrm{frac}}{B^2}\right\rfloor .
\]
Integer floor division absorbs the nested low-word floor, even
for negative carries. This proves the same h for every draw.
The transmitted parity check and emitted digits therefore agree
with the original algorithm on its guarded domain.

## PTX screen and CPU results

The 4,111 signed inputs agreed on all three quotient forms.
The uniform bound on lift plus estimation error increased
from .995087203741 to .995152487188, below one. In 19,596
vectors across the two bases and two factors, the high quotient
z changed 18 times. These totals include the constructed boundaries.
All 36,011 guarded choices of the lift and 144,044 checks of
h agreed. The other 3,181 choices lay outside the proven
lift region. Forcing the first weight to even in the parity
calculation while holding z fixed flipped 18,756 decisions.

At d = 484, the combined HLP [host replay](gfn_discovery_parity_chain.cpp)
passed Clang undefined-behavior checks, both full-width squares,
all 46,137,344 scheduled inverse and carry words and both
opposite sparse wraps. The ordinary restarts matched all
2,097,152 positions and rejected the parity faults. The
nearest-only rule disagreed with 636,291 lifts. This measurement
used the revised split. The inherited dense fixture's analytic
nearest-only lower estimate is specific to its original split.

The [Clang screen](gfn_discovery_parity_folds.py) found exactly
the same changes on d = 484 and 538. H adds 24 virtual sites
in the 1,945-site middle kernel, L has zero net change, and
P removes eight sites in each pipeline and four in each
standalone exit. Combining HLP gives the sum of those changes.
All control and memory comparisons passed. The test took
20.54 CPU / 21.14 elapsed seconds on a low-priority M4
thread, peak 350,814,208 bytes.

## Native protocol before the linked builds

Only P advances. Compare unmodified and odd high weights for
both d values under NVCC 13.0.88 and g++-13. Keep the 484
control identical to the earlier pinned parity source. Use
the second base's existing warm preparation and signed square
for 538. Verify input hashes and both disassemblies, and read
instruction control fields from the binary. Require 8 device
entries with zero local storage, stack or spills and the same
minimum occupancy per role. Compare the summed and peak
scheduled warp visits, encoded spacing and nonempty waits over
32 and 33 steps. Require a reduction in visits without worse
spacing or waits for either length or base for a standalone
timing proposal. Retire a sub-percent change as a standalone
allocation unless combined with a larger gain. Use a disposable
one-core 1 GiB ARM64 guest, the seven locally cached toolkit
archives checked against the pinned NVIDIA manifest, and no GPU.

## Native result · December 21, 2026

**P failed the spacing criterion on both bases.** The ordinary
internal carry path fell from 410 to 408 warp instructions.
Its encoded issue spacing rose from 861 to 873, with 16 nonempty
wait masks on both builds. The final full exit moved from
(410, 872, 14) to (408, 860, 14). Each slice has only one such
exit and 31 or 32 internal boundaries. The internal cost dominates.

| Steps | Aggregation | Fewer visits | More encoded spacing | Change in waits |
| ---: | --- | ---: | ---: | ---: |
| 32 | Sum | .086012% | .294655% | 0 |
| 32 | Peak | .101670% | .401519% | 0 |
| 33 | Sum | .086010% | .295172% | 0 |
| 33 | Peak | .101682% | .402109% | 0 |

All four linked modules passed the eight-entry checks. Sites
fell from 9,128 to 9,112 for both d values. Registers per
thread were 64 for pipelines and columns, 80 for the middle,
43 for the exit and 14 for comparison. All stack, local and
spill counts were zero. Minimum resident block capacities
were 1, 2, 3, 4 and 4 in that order. The same counts held
for both scalar factors.

The [path reader](gfn_discovery_parity_work.py) uses the
[converged schedule](gfn_discovery_parity_native.md#compiled-142-epoch-trials).
An independent check read the ELF words of all 32 entries,
compared both NVIDIA disassemblies and replayed the 40 × 142
dispatch. Its first pass included a divergent fallback in
the isolated carry count and used the polling loop as the
epoch header. Using the converged branch and the outer loop
at 0x80 gave the same common cost (1,423, 8,376, 142) and
reproduced the table. The grid barrier has a separate price.
The static comparison establishes no runtime difference.
Retire P as a standalone proposal. Credit zero added savings.

## Reproduction and resources

Run the [arithmetic check](gfn_discovery_parity_folds.py) and
[stage, build and audit driver](gfn_discovery_parity_folds_native.py)
using the [one-thread environment](gfn_discovery_survival.md#reproduction-and-resources).
Use an empty TRIALS directory. Copy the stage output and the
driver, gfn_direct_sass.py and gfn_discovery_parity_native.py
into Debian 13 ARM64 for the build command, then bring the
whole compiled tree back to the host for audit.

~~~text
gfn_discovery_parity_folds.py
gfn_discovery_parity_folds_native.py stage TRIALS
gfn_discovery_parity_folds_native.py build TRIALS --toolkit /var/tmp/gfn-cuda
gfn_discovery_parity_folds_native.py audit TRIALS
~~~

NVCC 13.0.88 from CUDA 13.0.2 and g++ 13.3.0 produced these
raw SHA-256 digests of the extracted sm_75 modules. The toolkit
manifest digest was
`fce66717a81c510ffeb89ecc3e79849ab34af3b80139f750876d9033e31d71c2`.

~~~text
484  3736b1cb7e8f539e69995582a5bdcc1b4c0fe8818d97586fa1c9740f01a2a83d
484P 3019ea3b1975b48f296f1a7fe4fdc74b316fb000b6cfcf368eacc239414636f3
538  8a0607431e9d49520c243c3b7e42d46bdad97bc3cc59b3cdda641edb309441e3
538P 1056d61e71142091757de3f62c53b7136007d6e2d01def4b93ae418aa46b8083
~~~

The audit checks each source manifest and pins the module
after [normalizing twelve instances of one symbol tag](gfn_discovery_torus_native.py).
The 484 control reproduced the earlier module digest. The
other three reference digests come from this build. The
returned [temporary archive](/private/tmp/gfn-parity-folds.0LuKcCZK/compiled)
contains the inputs, executable, compiler output, extracted
modules, resource reports and disassemblies.

Four serial builds took 12.72 CPU / 12.89 elapsed seconds,
peak 352,636 KiB. The final pinned audit used 1.11 CPU /
1.13 elapsed seconds and 91,881,472 bytes peak on the M4.
The independent final replay took .29 CPU / .36 elapsed
seconds and 30,228,480 bytes. The one-core guest was removed
after copying the archive. Colab usage was zero.
