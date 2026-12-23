# Restarting a split power from a paid ticket

## Protocol before the receipt tests · December 21, 2026

The [split-span price](gfn_wave_bisect_price.md#matched-costs)
saves 101.903620 T4-years on the wider nominal list and
has 6.513398 seconds of slack per full original. Challenge
the assumption that old right endpoints can be reused
after delayed diagnostics, retries and interrupted writes.
First test the projected path on small exact residues,
then charge the entire extra transfer in a sensitivity.
Use the existing [controller assumptions](gfn_wave_bisect.md#trusted-state-and-recovery-decisions).
The trusted head must bind a ticket to one original job,
parent, span, exponent, split, generation, source attempt
and repair mode. No republishing a ticket after consumption.

* Keep the midpoint and weighted prefix resident during
  the original attempt. After a granted ticket and any
  required diagnosis, persist only the next mode's exact
  values. A left repair retains the old M and old E even
  when E is zero. A right repair needs only its locked
  M. Try both stale and damaged copies, same-generation
  mismatches, interrupted single-copy publication and
  agreement of both replicas before head advancement.
  Try a delayed old writer after two-slot reuse and a
  crash after claiming a ticket. Require either the
  exact authorized mode and values or a closed job.
  Preserve ticket counts and spent work even on failure.
* Reproduce a 312-prefix independent tree pilot, including
  45 quarantines and 119 granted transitions. Check all
  prefixes at both copies and a separate small disk replay.
  Test a genuine left promotion, its right rejection, a
  retained zero, a repeated left failure and a splice.
  Require the final arithmetic to match a separate direct
  power on all successful paths. Test exhausted tickets and
  eighth failures before diagnosis. Show an actual wrong
  endpoint from accepting a stale suffix. Reuse the earlier
  synced writes and direct comparison equations.
* Price two copies of at most two packed values with
  4 KiB headers, write and read back both, then restore
  both. Add up to four 4 KiB controller operations per
  attempt. Check the independent pilot of 1.564 PB
  cumulative on the wider nominal plan. At 100 decimal
  MB/s allow 40 ms extra latency per attempt, double
  staging of every granted ticket and charge even the
  included operations again. Require at least 100
  T4-years saved in this sensitivity at both depths and
  densities. Show the time at break-even. Separately
  bound an interrupted job left unresolved under a
  conditional per-attempt loss assumption. Do not
  allow interrupted execution to receive free attempts.
  Use one low-priority CPU thread and tiny files.
  No device, cloud, target powers or new prime labels.

## The binding and its failure modes

A ticket specifies the next attempt, its mode and the
attempt that created the retained material. The job
binds the run, rank, span, parent, modulus, seed, first
width, other width, split and exponent chunks. Use a
new run identity on any restart of a search. Real
inputs can use the independently trusted input and
schedule reference. Within one run, the controller
permits no reset of the attempt counter.

There is a concrete ambiguity even on four width-three
transitions modulo seven. With seed one, the all-zero
chunks and chunks \((0,0,0,1)\) share midpoint one
and end respectively at one and three. A pair of
replicas with the old endpoint three agrees on every
bit. A midpoint-only rule would splice three into the
first job. Likewise a left repair after a rejected
left repair still needs the **original** midpoint and
suffix. Their source stays fixed while the ticket's
own generation advances. A zero old endpoint is a
valid diagnostic result which forces a fresh right.
This differs from the nonzero requirement on a
[committed power boundary](gfn_stream.py).

The [replay](gfn_wave_receipts.py) models one serialized
controller with a trusted, monotone head per job.
For the ordinary clean execution the prefix snapshot
remains resident until its diagnostic or release.
After a grant the only additional bulk record is
empty in original mode, M in right mode and \((M,E)\)
in left mode. Require \(0<M<N,\ 0\le E<N\), canonical
fixed widths, the exact header and the expected
parent. A promoted fresh right failure locks its new
midpoint, drops the old suffix and changes to right
mode. This is a single transition. The old prefix
accumulator cannot enter a fresh set of checks.

1. From ready validate both replicas when a ticket
   exists, and consume the generation before execution.
   Issue a single live handle. The implementation marks
   the claim before recovery so a read failure also
   closes the job. A foreign handle, spent attempt or
   late result fails even on a purported clean success.
2. At a rejection check quarantine and denial first.
   Debit the ticket before any diagnosis. Run the
   [original diagnostic and repair policy](gfn_wave_bisect.md#trusted-state-and-recovery-decisions)
   and seal its authorized next record. The controller
   holds a SHA-256 commitment using the same integrity
   convention as the earlier checkpoint replay.
3. Write two copies into the other generation slot.
   For each copy the disk path writes a private file,
   syncs it, replaces the named file, syncs the target
   directory and reads the bytes back. Only then can
   the controller advance the head to ready. Re-staging
   requires the exact sealed bytes and current head.
   A late writer cannot restore an earlier attempt.
   Calls are serialized through the head check and
   publication. The model assumes trusted serialization
   even after writer replacement.
4. The next claim checks equality of the two copies,
   their commitment, binding, attempt and canonical
   encoding. A mismatch closes the current job as
   unresolved. No old ticket is reissued. If a sealed
   body survives, repeating its persistence costs I/O
   but no arithmetic. Losing execution after claim and
   before recoverable publication leaves an unresolved
   job with spent charges retained. A controller can
   continue with the next preselected job. No new
   candidate enters the admitted list.

The head is an explicit trusted input to recovery. The
disk experiments exercise receipt writes and restores.
The head transitions run in memory. A physical service
must supply durable atomic head changes, binding of
the ticket debit to the head, isolation of the two
replicas, reliable cleanup and a single writer. A stale
or damaged trusted head can allow both rollback and
extra attempts. Those failures need separate coverage.
One writer and two files on the M4 exercise logical
protocol behavior, with no claim of independent physical
failure domains or power-loss durability.

## Tests on the actual decisions

The full decision tree has 312 prefixes, 148 possible
finishes, 45 quarantines and 119 grants. Of these grants,
77 retain an earlier pair or locked midpoint. At each
grant the checker attempted to claim again at reservation,
sealing, each replica write and each readback. All 714
precommit claims failed. On the last three cuts both
new copies can already agree. Every resulting ready
transition restored the proper next ticket. A separate
prime-researcher reproduced these counts independently.

Ten changed job fields and six invalid value patterns
failed. For a left ticket the checker used every strict
byte prefix, a single-bit change at every byte and
three other record changes. Replacing the first, second
or both copies gave 501 denied restores. On disk the
checker interrupted three generations at each of four
internal cuts, then completed the same sealed writes.
Replaying generation two in both files for generation
four failed. An old writer was rejected while the new
generation was sealed. Lost execution in claimed,
reserved and sealed states could not restart for free.

Eight separate disk histories used [direct arithmetic](gfn_skip_scale_checkpoint.py)
on four chunks. These include the two-transition error
modulo seven, a failed promoted right with a new M,
a zero endpoint on 25, repeated left and right failures,
an early left rejection, a splice and a right repair
on mixed chunks modulo 1009. Every successful endpoint
matched a single direct exponent calculation. A denied
first ticket and a rejection on attempt eight needed
no delayed diagnosis. Claims from another run, a prior
attempt and an already completed span failed.

## Cost of the two copies

The maximum packed residue has \(P=41649105\) bytes.
A replica with both values and a 4 KiB header uses
\(R=2P+4096=83302306\) bytes. Two live generations
need up to \(4R=333209224\) bytes of record storage
per job. A private staging file can require a further
R during replacement, plus the original checkpoints
and resident working images. The [two-job schedule](gfn_wave_bisect_overlap.md#what-setup-can-be-shared)
needs space for both jobs. Only one writes at a time.
The resident allowance for the [saved arithmetic state](gfn_wave_bisect.md#storage-and-timing-that-still-need-testing)
is separate. File-system allocation, traffic amplification
and metadata overhead must fit the chosen tariff.

With C primary jobs, J paid retries and \(A=318C+J\),
write, read back and restore both copies at every grant.
Charge four 4 KiB head operations per attempt for claim,
reservation, seal and final state. This gives
\(V=6RJ+16384A\). Even all seven grants on one span
use at most 3,498,827,924 bytes at this rate. Counting
a second full write and readback of both replicas at
every grant gives another \(4RJ\). In the adverse price
below **also** charge a separate readback of all four
head operations, giving \(V'=10RJ+32768A\). This
last addition strengthens the protocol's proposed cost
test. At the earlier 90.69-second residual per retry
and zero fixed latency, the two bulk cases with one
set of control operations require 5.511416 and 9.185572
decimal MB/s rounded upward. The original administrative
allowance still has to cover the heads at clean attempts.

For the independent stress charge \(V'/10^8+.040A\)
additional serialized seconds even where earlier fees
already pay for persistence. The 40 ms covers aggregate
extra latency per attempt. Assume at most one repeated
stage per ticket. Additional failed I/O must fit these
limits or terminate as a charged loss. The 100 MB/s
and 40 ms are scenarios. The small files only test
correctness. With the one-stage V on the nominal wider
list, 1,563,867,961,744,128 bytes over the entire search,
the break-even rate at zero added latency is .486303
MB/s rounded up. At 100 MB/s an additional 6.400859
seconds per attempt consumes the saving. Sustaining the
individual restore allowance can demand a higher rate.

| Quantity | Original 1 | Original .99 | Wider 1 | Wider .99 |
| --- | ---: | ---: | ---: | ---: |
| V in decimal PB | 1.570867 | 1.586710 | 1.563868 | 1.579641 |
| V′ in decimal PB | 2.620854 | 2.647287 | 2.609177 | 2.635494 |
| Added T4-years | 1.467057 | 1.481868 | 1.460514 | 1.475260 |
| Serial with V′ | 112579.973834 | 113702.212213 | 112523.037206 | 113640.345608 |
| Saved vs late signs | 100.963908 | 102.141046 | 100.443106 | 101.615981 |
| Reduction | .08960159% | .08975144% | .08918487% | .08933904% |
| Speedup | 1.00089682× | 1.00089832× | 1.00089264× | 1.00089419× |
| With 3,600 s overlap and V′ | 112053.255898 | 113170.177254 | 111998.668007 | 113110.682831 |
| Combined saved vs late signs | 627.681845 | 634.176005 | 624.812305 | 631.278758 |
| Combined reduction | .55704351% | .55725110% | .55477979% | .55500956% |
| Combined speedup | 1.00560164× | 1.00560374× | 1.00557875× | 1.00558107× |

For the last three lines compare the total setup bill
\(4625(C+J)\) to \(1085(C+J)+3600\cdot400\) under
the [one-lane overlap assumptions](gfn_wave_bisect_overlap.md#how-many-starts-must-be-serial).
Subtract this difference once from the serial V′ total.
Host work can still reach 533.303217 host-years on the
wider nominal list. All extra receipt I/O is charged
serially. The pairing assumes measured simultaneous
rates and sufficient independent host capacity. Keep
the [late-sign quotas](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
and their complete proof and audit charges. No overlap
has been measured on these paths.

## When the claimed attempt disappears

A failed receipt or lost executor can remove a prime
from consideration. Suppose the chance of any such loss
per attempt is at most d given the list, true flags
and full pre-attempt history, covering the entire
claim, any grant, staging and restore. Assume the
controller can account for every such attempt, place
that job in unresolved status and continue the fixed
order, including when a lost attempt consumed a ticket.
Any paid unused standby keeps its fees. Other jobs
and their accepted evidence must remain intact.
The [prefix proof](gfn_prefix_recovery.md#incident-and-retry-bounds)
already charges the first overload on the first true
prime. Before it, continuing on that job to another
attempt of the same span requires an incident or alarm.
The extra loss of an otherwise deliverable first prime
is therefore at most
\[
 d\cdot318\sum_{i=0}^7(.006222981)^i<320d .
\]
This is a union bound on reached attempts. It does
not permit rolling back a spent attempt, substituting
a new job or losing the whole campaign on a single cut.
A missing first-job result is itself a charged event.
Stopping that job early cannot increase future retry
demand beyond the old padded bounds. An interrupted
attempt counts the full authorized work, retaining a
short credit only when it is bounded by that half
or covered by the original promotion rule.

The [minimum margin](gfn_wave_bisect_price.md#checking-the-old-probability-charges)
at the ordinary clean alarm rate exceeds
\(5.2685390\cdot10^{-8}\). Even including \(1.1\cdot10^{-22}\)
for both new dispatch tails, \(d=1.5\cdot10^{-10}\)
fits with its extra risk below \(4.8\cdot10^{-8}\).
At the higher clean-alarm limit \(d=7\cdot10^{-16}\)
fits the smaller \(2.4132272\cdot10^{-13}\) margin.
Both settings retain the four quoted scores. Under the
larger loss assumption \(d=2\cdot10^{-7}\), separately
subtracting the full extra loss from every schedule
still gives at least .500024364 on all four.
These are required conditional reliabilities. Their
empirical validation is open.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_receipts.py
~~~

Three passes through the [controller and prices](gfn_wave_receipts.py)
as the disk cases were added used 2.61 M4 CPU seconds,
2.78 elapsed, peak 76,759,040 resident bytes. A separate
researcher checked the ticket tree, interrupted claims,
volume and margins in .06 CPU and .13 elapsed seconds
with peak 18,071,552 bytes. The [staging replay](gfn_wave_bisect_overlap.md#reproduction)
also reproduced its counts and prices in .80 CPU and
.83 elapsed seconds, peak 74,956,800 bytes. One low-priority
thread per run. No GPU or cloud work. A physical check
needs a durable serialized head and simultaneous measurement
of the two job states, host stage and replica transfers.
