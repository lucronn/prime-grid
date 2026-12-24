# Can each thread carry 128 consecutive digits of a prime test?

## Protocol before building and timing the combined implementation · December 24, 2026

The [previous T4 profile](gfn_family_join_stage.md) places
65.38% of mixed square time in the cooperative columns and
carry, with nearly all the rest in the middle transform.
The [row split](gfn_family_join_balance.md) missed its target.
Try changing which digits meet inside the memory system.
Use the known 100,042,392-digit composite and the original
mixed exponent. Keep candidate outcomes and future screens
sealed. Limit local numerical work to one low-priority thread.

* Give a lane the 128 successive low positions in its own
  part of a 4,096-digit row. Keep the six outgoing words and
  the previous slope in registers. Read the two predecessor
  digits before the first emission, correcting signs on the
  single negacyclic wrap. Keep the exact signed arithmetic,
  draw values and parity rule. Preserve both column phases.
* Tile by the low seven bits of the logical digit. Move four
  consecutive middle registers together. Exchange physical
  lane bits 1 and 7 in addition to 3 and 5 on the outside of
  the middle pass. Check sector use, alignment, bank conflicts,
  wing addressing, parity and two-way data conversion. Prove
  all inverse, carry, bootstrap and forward dependencies in
  the 40-block schedule, including every subset used by a seed.
  Compare to the naive transpose and reject damaged maps.
* Require a full-length host comparison of both carry
  multipliers with independent predecessor indexing. Check
  the new middle and cooperative code with the sm_75 frontend,
  archive the generated source manifest and keep every pinned
  original module. Include the conversion costs in the trial.
* After passing checks, allow one automatically released
  zero-balance T4 pilot. Preserve the paired mirrored orders
  and timing thresholds of the earlier row-split trial. Require
  all 34 saved state checks, 48 injected faults, the original
  resource and text checks, new kernel resources and dispatch
  validation. Stop the timing attempt on failed validation.
  Report the measured effect alongside the cost of the known
  benchmark. Replication and real-script evidence are required
  for a change to the search estimate.
