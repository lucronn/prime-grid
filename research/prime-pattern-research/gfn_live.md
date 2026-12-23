# Streaming the two-term GFN square and checking a mixed exponent

## Protocol · December 21, 2026

Use D = 90,999,989 at 100,301,039 digits. Test whether the
[two-term square](gfn_tail.md) still saves time while feeding the
[nine-row checker](gfn_stream.md) and writing actual checkpoints.
Compare a second change, merging the correction power into the
right-hand square chain. The primary code uses the 30-bit fields.
Both checkers use the ordinary 31-bit fields. Keep five direct and
four ordinary rows and the original assumptions about protected
input, shared samples, comparisons and the final proof.

* On the host verify all 20 consecutive instruction words against
  the full GMP exponent checked independently by FLINT. Check the
  five cached widths against the earlier run optimizer. Compare
  the joint chain to direct modular powers on small inputs including
  nonunits and on full-size correction exponents. Run the opposite
  error control first on two small moduli. Test the disk layer with
  mutations, mismatched metadata, truncation, failed writes and rename.
* Use one supervised T4 assignment capped at 145 s. Verify the
  step-27 direct GMP power and next transition. Transfer the 20
  words to the GPU, check against a separate literal table, and
  require a one-bit change and swapped inputs to fail. Read and
  recheck each device word before host dispatch. Test four
  consecutive 80-step intervals from step 28 through 348. Each
  interval contains five 16-bit chunks. Widen one sample at a time,
  immediately updating each row before reusing the sample buffer.
  Require every clean endpoint to agree with a fresh 31-bit path.
  Check every emitted timing and the release record offline.
* Compare the paired square plus a separate base-three correction
  with the two-term square plus integrated correction. Alternate
  order each interval. Measure primary wall time including instruction
  readback, row accumulation, finalization, checkpoint publication
  with file and directory synchronization and full readback, and
  complete interval wall time. Require three of four wins per
  metric and lower total time for the primary. Require at least
  5% lower aggregate checking time and 5% lower full interval
  time to retain the combined path. The independent 31-bit comparison,
  deliberate faults, recovery and GMP control are outside those
  interval times. Record assignment cost separately.
* Save the step-28 seed. After step 108, reject a stale position
  and a damaged parity byte. Restore the earlier seed. Flip the
  two final transition bits after dispatch validation. The errors
  are 3 and its inverse, so row k has residual ratio 3^(2^k−1).
  All rows except zero must fail, giving mask 510. Require a
  different endpoint. Restore the seed again and recover all
  fields and parity exactly with a clean replay. These tests use
  trusted controller RAM across the file failure.
* Charge the complete upper-end schedule at the prior measured
  primitive costs. Compare the original separate check, a tightened
  separate check and the joint scan at spacing 3,276. Also verify
  the proposed spacing 3,100 for 106 intervals and 2,750 thereafter.
  Retain the 10% allowance. The tiny interval overweights row
  finalization and I/O relative to a production interval. Use its
  measurements only to test integration and relative component cost.

## Integrated result

The [trial](gfn_live.cu) passed the input, arithmetic and disk
controls. The [receipt replay](gfn_live_replay.py) verified all
17 archived source hashes, the schedule, the 20 instruction
words against the full odd power and all four scalar interval
endpoints on two moduli. A separate calculation recovered every
word and timing change. The independent 31-bit path agreed on
all eight clean intervals. Both altered instruction controls
failed before use. Each 100 MiB checkpoint plus 24-byte header
was written via a staged file, synchronized, renamed and read
back in full. The [disk helper](gfn_live_io.h) also passed small
controls for each byte mutation and truncation, trailing data,
partial staging, rename failure, wrong step and wrong reference.

The first seed restored correctly after the latest file was
damaged. The two injected errors took 4.0641 s to detect. They
fooled row zero but failed rows 1–8, producing mask 510. Replay
from the earlier checkpoint restored the exact fields, parity
and independently computed endpoint in 4.8404 s. This tests
local file corruption with trusted state still held in memory.

| Four matched intervals | Prior seconds | Joint seconds | Wins | Time saved |
| --- | ---: | ---: | ---: | ---: |
| Primary including instruction reads | 1.689659 | 1.597546 | 4 | 5.452% |
| Accumulating interior samples | 4.134888 | 4.140529 | 1 | −0.136% |
| Finishing rows | 18.263897 | 10.665378 | 4 | 41.604% |
| Combined checking | 22.398784 | 14.805907 | 4 | 33.899% |
| Checkpoint publication and readback | 2.337247 | 2.257829 | 3 | 3.398% |
| Sum of timed components | 26.425690 | 18.661282 | 4 | 29.382% |
| Recorded interval wall time | 27.482844 | 19.727358 | 4 | 28.219% |

**Timing correction.** I started the first wall timer in each
pair while the independent reference still had GPU work queued.
Seed widening waited for that work before the first component
timer. The unassigned time was 0.5236–0.5346 s on first runs
and 0.00094–0.00095 s on second runs. Each arm went first twice.
Removing all unassigned time from the prior arm and retaining
all of it for the joint arm gives 26.425690 versus 19.727358 s,
still four wins and at least **25.3478%** saved under that timing
correction. The current source synchronizes before either timer.
The receipt covers the original run. Primary, combined checking
and complete interval times cleared their thresholds. The
three-wins-per-metric requirement failed on accumulation alone,
with one win in four. Keep the joint scan experimental pending
replication. The short intervals spend much more time
checking than doing the primary arithmetic.

## Joint correction and long schedules

The [independent host calculation](gfn_joint_rows.py) passed
14,732 small cases including 6,380 nonunit inputs, and 180
target-width rows. For each direct row form the clean cached
run J^(2^m−1). The bits of 2^B−2^k from B−1 through k are
ones. Inject the cached run at shifts B−m, B−2m and so on for
complete runs, then J at each trailing one. For an ordinary row
inject J at B. Both forms inject the seed at h. Scan downward
from the greatest injection or correction bit. At each step
square and optionally triple using that correction bit, then
multiply all operands scheduled at that position. Each operand
is raised to precisely its desired power. The first factor can
be copied, or use the literal three if the highest bit is set.
The cached run is independent of both seed and correction.
The calculation works even when none of the input residues
admits an inverse.

With 318 intervals and the original spacing 3,276, maintaining
the nine checks gives 14,886,065 ordinary squares and 942,169
products. The projection falls from 133,372.05 seconds to
116,153.80 s. Even allowing the separate correction its tight
all-ones bit bound, 133,292.50 s, saves 12.8580% by merging
the scans. Aligning every full interval to 320 times 3,276 costs
129,870.45 s because the first gap increases the seed shifts.

The alternative uses 106 intervals of length 1,047,776 with
spacing 3,100, then 143 of the same length and 69 of length
1,047,777 with spacing 2,750. The change comes after the
110,894,726th mixed step. Both spacings are zero modulo five
and have sufficient rows for the [fault proof](gfn_stream.md).
This costs 13,782,401 squares, 1,095,934 products, 117,130
widenings and 3,180 comparisons. At archived T4 prices with
ten seconds per interval it costs **110,263.01 projected seconds**.
For shorter exponents only the final plain interval shrinks,
to at least 47,745 steps. The worst-case allowance of 414.3225 s
there gives at most 110,361.25 seconds across the entire job.
This fits the prior 10% provision. The 135,331.34-year estimate
already pays that provision and receives no second discount.

## Reproduction

The T4 lease lasted 86.10 s including 15.554 s build time and
59.210 s trial time. There were 28 meter checks, with zero
assignments and zero CU/hour on release. The time-based estimate
was .031570 CU and the metered charge was zero. The Mac controller
used 11.74 CPU seconds. The final offline replay used 0.92 CPU s,
0.93 wall s and 332,251,136 bytes of peak RSS. The timing fix
has been applied to the next trial source.

Report SHA-256 d49f8f92bbcae37a30b2badc1bfa50b1469215e3b561b1680114fe1f84bfe5fb.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_joint_rows.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_live_replay.py d7506b7a993046dbbcee264ea2b991cb
~~~
