# Global reads in the raw held inverse

The extra 37.5 MiB in the [regular-path count](gfn_skip_held.md#direct-comparison-with-the-timed-implementation)
comes from 27.5 MiB of modulus loads, 6 MiB of terminal corrections and
4 MiB of parity loads. The modulus loads broadcast within a warp. Counting
distinct 32-byte sectors per warp instruction gives **60.125 MiB less**
read coverage per internal step. With full reuse of small tables within a block's work on
one tile or row, raw instead reads **10.34375 MiB more**. The elapsed
effect depends on the device's cache behavior and scheduling.

## Pinned instruction and address replay

The [replay](gfn_skip_held_traffic.py) runs the [worker and independent
kernel checks](gfn_skip_held_replay.py), then traces the regular direct
paths in both integrated sm_75 listings. Both shifts and both multipliers
give the same widths. As in the earlier count, exclude initialization,
dispatch, grid synchronization, the ordinary interval boundary and
host work. Each column direction and the middle have 45,056 warp
visits. The inverse count includes one held tile and 127 ordinary
tiles. The carry has 65,536 warp visits.

| Per internal step | V logical MiB | Raw logical MiB | V warp sectors in MiB | Raw warp sectors in MiB |
| --- | ---: | ---: | ---: | ---: |
| Forward columns | 434.5 | 434.5 | 132 | 114.125 |
| Inverse columns | 434.5 | 434.5 | 132 | 112.75 |
| Middle | 770 | 803.5 | 188.375 | 161.375 |
| Carry | 92 | 96 | 92 | 96 |
| Total | 1,731 | 1,768.5 | 544.375 | 484.25 |

* The V middle reads a four-byte modulus and 60 eight-byte short roots
  per lane. Raw reads the modulus pair at instruction 31 and reloads
  the negative modulus at 326, 555, 1,044 and 1,264. The extra 20
  bytes per lane total 27.5 MiB. Four eight-byte and 28 sixteen-byte
  loads carry the same 480 root bytes. Including the modulus, the
  warp visits 37 short-table load sites in raw and 61 in V. Both
  retain three contiguous deep-root loads. Only the first six raw
  fields execute instruction 905, an eight-byte correction pair on
  each of 786,432 lanes, covering eight sectors per warp.
* In each column direction V uses a scalar modulus and 31 eight-byte
  roots, including the outer pair's root. Raw uses 14 sixteen-byte
  loads, two eight-byte roots and 12 bytes of modulus data. The
  latter take three forward loads or two inverse loads. The short
  table count falls from 32 to 19 or 18 warp loads. The two sixteen-lane
  groups access the same 32-byte sector on every short load in both
  kernels, including mirrored and strided planes. The replay checks
  both addresses against each plane's layout.
* The [original column](gfn_ring_indices.py) and [permuted
  column](gfn_skip_wings_address.py) maps touch four sectors per
  scalar input load. The middle swaps lane bits 3 and 5, retaining
  four sectors. The draw table uses two sectors per carry warp.
* Raw's two predicated byte loads touch only even lanes, reducing
  the active-lane figure from 1,768.5 to 1,766.5 MiB. Each reads
  16 consecutive bytes in one sector. Neighboring tiles read the
  other half. This costs 4 MiB with per-instruction accounting and
  2 MiB with full reuse. Raw also writes 2 MiB of parity, charged
  separately from reads.

## Sensitivity to reuse

Keep the common 372.5 MiB of coefficient, draw and deep-root streams
at their per-instruction sector counts. Merge repeated short-table
sectors only within the indicated scope. The final row merges parity
across tiles too. Each time difference prices the read change alone
at a fixed transfer rate. Negative values favor raw.

| Reuse scope | V MiB | Raw MiB | Raw minus V MiB | µs at 320 GB/s | µs at 160 GB/s |
| --- | ---: | ---: | ---: | ---: | ---: |
| One warp instruction | 544.375 | 484.25 | −60.125 | −197.018 | −394.035 |
| One warp on a tile or row | 500.375 | 466.375 | −34 | −111.411 | −222.822 |
| One block on a tile or row | 406.875 | 417.21875 | +10.34375 | +33.894 | +67.789 |
| Entire field in one step | 383.500671 | 392.235504 | +8.734833 | +28.622 | +57.245 |

An independent count checks the field-wide union. For widths 32,
512 and 8,192 the two directions in V use six direct root planes,
three distinct depth-two planes and six distinct depth-three planes.
Together with eight initial and two inverse sectors at width two,
this gives 32,770 distinct sectors per field. Raw has 4,370 sectors
of single roots and modulus, seven paired planes across the three
larger widths, three paired sectors at width two and ten sectors
of special outer roots. That gives 34,959 per field. The difference
over eleven fields is 0.734833 MiB, on top of 6 MiB of corrections
and 2 MiB of parity in the last scenario.

At [nominal T4 bandwidth](gfn_warp_ring.md), a single transfer of
the additional parity output costs 6.554 µs. The scenarios omit
hardware splitting of wide loads, cache set conflicts, interactions with writes, memory-level
parallelism and overlap with arithmetic. Actual misses can differ
between the arms. Timing and campaign credit stay at zero pending
paired device measurements.

## Reproduction

Run against the integrated and standalone build directories used by
the [interval audit](gfn_skip_held_interval.py).

~~~text
python -B gfn_skip_held_traffic.py VALIDATED_DIRECTORY BUILT_DIRECTORY
~~~

The December 21, 2026 replay on one low-priority M4 thread used
1.69 CPU seconds, 1.71 elapsed seconds and 195,887,104 bytes peak
RSS. The check ran offline against existing builds.
