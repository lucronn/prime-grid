# Direct multiply-adds for the two rectangular conversions

## Protocol · December 21, 2026

Compare against the [inverse permutation](gfn_skip_weave.md).
The paired identity reduces wide products by forming
\((x+b)(y+a)-xy-ab\). With constants known at compile time
one such pair requires two additions and a wide multiply-add
even before paying for the shared cross term. In the current
sm_75 binary some sign extensions also survive optimization
in the last correction. Two wide multiply-adds with immediate
constants could be cheaper. There are 33 pairs in the main
matrices, another five in the projections and eleven in the
last correction. A gross saving of 49 visits per carry warp
would remove 3,211,264 visits or 2.06% of an internal step.
Charge the additional wide arithmetic separately.

* On shift one test a direct final correction only, direct
  dots throughout, direct dots with one combined Montgomery
  multiply-add and the latter with a common sign mask on the
  incoming residues. Use the same middle with both terminal
  changes from gfn_skip_middle_scout.py on all four. Compare
  the best carry with a separate middle address change and
  check the selected pair on shift four. Keep the original
  ordinary boundary. Include all controls, startup, retries
  and each phase in the accounting.
* Require integer equivalence for clean arithmetic including
  the wrap and a defined damaged-input path. Verify against
  the original paired dots, GMP and the full-pitch replay,
  including deferred block starts and stalls. Verify the
  middle terminal and addresses independently. Inspect both
  disassemblies, spills, occupancy, issue mix and sensitivity
  to the price of wide multiply-adds. Require fewer than
  156,153,352 direct visits on both shifts and both
  multipliers, with no loss at fixed equal-cost placement.
  Hardware timing and a fresh replication remain necessary
  to change the campaign prices.

## Selected formula

Choose the direct signed carry with four input pointers,
two output pointers and a constant-four rounded high fold
in the middle. The [generator](gfn_skip_direct.py) selects
the unpaired templates on the five paths through bootstrap,
regular lifting, correction and output. Those templates were
previously used for the dense host control. The final carry
at an interval boundary keeps its old paired body.

For each signed pair of input words x,y and centered weights
a,b the previous shared-pair dot recovers
\[
 (x+b)(y+a)-xy-ab=xa+yb.
\]
All paired operands fit signed 32 bits under the
[scaled envelope](gfn_skip_scale_split.md#two-rectangular-residue-conversions).
The sum is evaluated modulo \(2^{64}\) on both paths.
In the two rectangular maps and both projections the new
form uses direct signed products with constant weights.
For each final field the PTX sequence adds
\(h\,a+(Xh)\,b\) with two signed wide multiply-adds.
This avoids propagating the sign of the preceding 64-bit
calculation through eleven separate corrections. The
signed products fit in 64 bits, and addition wraps. The
host branch uses unsigned addition of the same bit patterns.

At index zero the incoming value must be the 64-bit
negative of a signed word p. XOR with an all-ones mask and
then sign extend before adding one. In the other lanes
the XOR mask and final addend are both zero. This identity
holds at \(-2^{31}\), where negating inside a 32-bit word
before extending would lose \(2^{32}\) and change the
Montgomery result by one. No root or draw changes.
The [middle identity and address checks](gfn_skip_middle_scout.md)
cover the shared address and high product transformations.

The [extreme-input comparison](gfn_skip_direct_guard.cpp)
tested the actual generated templates under Clang UBSan.
At each multiplier and shift it used 4,096 rows of arbitrary
signed raw words with valid encoded nonzero roots, boundary
words, arbitrary predecessor fields, 14-bit interior draws
and signed final predecessors. All lift words, corrections,
output words and parities matched the paired implementation.
In each wrap case replacing the signed negation of the
minimum word by its narrow counterpart changed each of the
five fields by one. Across 16,384 rows this detected 20,480
field differences. The multiplication and wrap are defined
even on damaged inputs. The proof of correct quotient
selection still requires the .995Q guard.

The joined grid changed the full-pitch reference to use the
previous paired dots. The independent GMP oracle checked
the integer coefficients, both residue groups, the final
residual and parity. Four cases at two radices and both
multipliers matched **92,274,688 output words and 8,388,608
parities**, with zero adjacent floors. Each grid included
9,640 releases and 182,600 waited words, variable progress
and later generations. Both ×1 cases exercised suspension
and recovery of the delayed issuer.

## Compiled result

In the [eleven shift-one alternatives](gfn_skip_direct_counts.md)
the direct constant version reduced regular carry work from
9,247 to 6,831 visits per block and the full carry count by
26.1040%. The selected middle saved 4.4823%. The independent
shift-four compile reproduced all four role counts. The
combined direct visits fell from 156,153,352 to **143,396,040**
per internal step, saving **8.169733%** at first-poll success.
The alternative fused reduction inside the carry triggered
additional signed extensions and high-word arithmetic, with
a larger carry than even the paired control. Retain the
existing two-high-word reduction.

The [placement analysis](gfn_skip_direct_critical.md)
found 1.75182–3.28543% less assigned peak work on every
one of the 352 matched supports. The independent-block
path shortened only .923631%. Seven extra unsuccessful
polls per wait reverse that path advantage. The extra
2,032,096 wide multiply-add visits also matter. At a
relative wide price of six the aggregate still improves
but 254 paired supports lose. The forward and inverse
blocks now govern the ordinary peak at unit cost.
Further carry-only savings have zero effect on this
peak. Reducing both column phases by 5% in the same
model would reduce the path by 4.9264%.

Use n−1 internal steps and one ordinary exit. The new
middle also applies at exit, reducing that count from
158,038,725 to 155,040,453. The historical comparison
includes all earlier changes. All rows exclude failed
polls, grid synchronization bodies, launches and latency.

| Interval | Timed control V visits | Previous | Direct | Saved vs previous | Saved vs V |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed one | 375056038618 | 247348794941 | 227150971773 | 8.165725% | 39.435458% |
| Mixed four | 375055906512 | 247348794941 | 227150971773 | 8.165725% | 39.435437% |
| Plain | 363927242000 | 240009587397 | 220411357893 | 8.165603% | 39.435323% |

## Worker and timing evidence

The [paired worker](gfn_skip_direct_t4.py) compares the
selected arm with V on the same input. The [reader](gfn_skip_direct_replay.py)
pins 75 source files per shift. The two source-map digests
in shift order one and four are

~~~text
382686e03f7b6cdcc43e75f498fc799dd6d896140c7b61be5c31ca09049fb048
91a52884835cd8b2ca41f4127dbad03cbb0ad2a373db7528c2d0941a7e28e2fb
~~~

Each compile matched 11,568 control and 8,808 revised internal
instruction sites. All seven revised kernel bodies matched their
standalone versions. The 23 audited kernels were spill-free.
Three other kernels in each 54-kernel build reported spills.
The pipeline uses 64 registers per thread and 32 KiB of shared
memory per block. The middle uses 80 registers and 17,408 bytes.
The occupancy limits are two and three resident blocks per SM.

Per shift, host replay passed 48 restores, 24 parity restores,
seven damaged restarts, conversion and refresh of 2,097,152
digits, 18 launch traces and seven negative launch controls.
The synthetic checks rejected 249 altered receipts per shift.
The earlier inverse worker passed its native and 248-receipt
regression on both shifts. The [separate weight experiment](gfn_skip_weight_scout.md)
passed residue checks but changes some signed representatives.
Its savings are excluded from this comparison.

On December 21 at 20:40:54.679 UTC the free T4 supervisor
requested shift one, attempt ca7ec9def1684922ab3c231b026fad98.
Colab returned Service Unavailable before assignment. The
request closed at 20:41:58.949 UTC. The archived sources match
the first pin. Initial, release and subsequent account readings
showed zero assignments, rate and balance. Metered use was zero
CU. The elapsed ceiling estimate was .02356576 CU. The archive
contains no device report.

Use the [paired timing rules](gfn_skip_held.md#t4-timing-and-release)
when free capacity returns. Check gfn_skip_direct_t4.py
--point one --status, then --point one --run for an idle
free account. Check the released receipt with
gfn_skip_direct_replay.py --one ID. Require the full resource,
correctness and order checks, 1% overall timing gain, positive
gains in each required slice and drift at most 2%. Check both
pricing tariffs and densities including scale arithmetic.
A first pass calls for a fresh independent allocation at shift
four and --one ID --replication ID2. Both individual results
and the pooled rates must pass.

## Discovery cost

This revision earns zero elapsed credit until timing and
replication succeed. Keep the [fixed wider price comparison](gfn_skip_weave.md#campaign-sensitivity)
with 1,562,424 and 1,578,221 primary jobs, the calibrated supply
assumptions, full screening, proof, replay, verification, audit,
retry and storage charges. Always using midpoint recovery at
the full retry allowance gives 112,524.879600 / 113,642.206628
T4-years. A measured 1% reduction in both primary step times
at fixed other prices would save 1,072.203538 / 1,083.049971
years. The [quiet-history check](LEDGER.md#2026-12-21--sanity-check-on-the-retry-allowance)
and [adaptive price bound](gfn_wave_grant_limit.md) examine the
effect of varying retry counts. The measured elapsed improvement
for these new kernels remains open.

## Reproduction and resources

Use the [one-thread offline prefix and guest procedure](gfn_skip_signal.md#reproduction-and-costs).
Create a fresh empty /tmp/workers. Run the following host steps.

~~~text
gfn_skip_direct.py --stage /tmp/direct
gfn_skip_direct.py --join
gfn_skip_direct_replay.py --stage /tmp/workers
~~~

The [guard](gfn_skip_direct_guard.cpp) uses the generated
headers and Clang UBSan. Run with the same Python prefix.

~~~python
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from gfn_pair_connected import COMPILER

with TemporaryDirectory() as tmp:
    binary = Path(tmp)/"direct_check"
    for point in ("one", "four"):
        folder = Path("/tmp/direct")/("constant_"+point)
        run([*COMPILER, "-I", folder, "gfn_skip_direct_guard.cpp", "-o", binary], check=True)
        run([binary], check=True)
~~~

In the one-CPU Debian 13 ARM64 guest use g++-13 13.3.0 and
nvcc 13.0.88 from the seven [verified archives](gfn_direct_sass.md#reproduction).
For the standalone builds use

~~~python
from pathlib import Path
from gfn_skip_scale_sass import compile_all

compile_all(Path("/tmp/direct"), Path("/tmp/gfn-cuda"),
            expected=("constant_one", "constant_four"))
~~~

For the exploratory comparison use --pilot, --trial and
--finals in separate fresh trees, with the corresponding
PILOTS, TRIALS and FINALS names suffixed by _one. Use the
[full count invocation](gfn_skip_direct_counts.md#reproduction)
with the previous inverse control. Compile the [integrated
workers](gfn_skip_interval.md#reproduction-and-resources) and
return both trees to the host. The selected source and binary
digest is 827d987f2738b7f30d7d00c638d28374ac800a1e250b12ed67742493a7d6c3b1.

~~~text
gfn_skip_direct.py --check /tmp/direct
gfn_skip_direct_critical.py
gfn_skip_direct_replay.py --audit /tmp/workers /tmp/direct
gfn_skip_direct_replay.py --replay /tmp/workers
gfn_skip_direct_replay.py --controls /tmp/workers
~~~

| M4 work | CPU seconds | Elapsed seconds | Peak RSS bytes |
| --- | ---: | ---: | ---: |
| Joined arithmetic | 27.85 | 31.05 | 380469248 |
| Extreme rows | 2.34 | 3.00 | 119668736 |
| Standalone signature | 1.68 | 1.87 | 83722240 |
| Package stage | 1.86 | 1.92 | 84934656 |
| Integrated audit | 2.34 | 2.71 | 177668096 |
| Launch and receipt tests | 5.60 | 6.42 | 122519552 |
| Host restart replay | 7.37 | 8.71 | 308822016 |
| Allocation and release | 2.69 | 67.73 | 132055040 |

Four standalone guest batches used 14.82, 14.28, 14.54
and 3.97 CPU seconds. The integrated builds used 29.24 CPU
seconds. Peak guest RSS was 374,592 KiB. The disposable guest
was removed. Prior-worker regressions used another 2.09 and
5.36 M4 CPU seconds. Exploratory pilots, staging checks and
independent audits were additional.
