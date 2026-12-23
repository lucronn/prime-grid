# Register lifetimes for an integer tensor carry

## Experiment before compiling · December 21, 2026

The [weighted byte carry](gfn_byte_scale.md) needs at least
16 of 18 matrix words per lane to survive the 128 ring tiles
under an optimistic vector-load price. Compile the entire
[split pipeline](gfn_ring_split.md) with the two physical
sets of weighted constants, the original column paths, both
multipliers and the actual startup calculation. Use the same
Clang sm_75 frontend and grid barrier stub as the previous
compiler probes. Test per-tile reload, full retention, and
retention with dead panel values overwritten at the end of
the noncarry arm. A loop-invariant load might otherwise be
live through the entire column path.

* Compute one output quartet at a time. Start at position
  three and exchange only that position with the adjacent
  quartet. Keep the negative wrap and startup warps. Use
  one shared input transpose buffer and three consecutive
  four-field groups. Check the register-to-matrix map,
  dummy lanes, bank use, bootstrap pairs, odd rows and
  on-tile, cross-tile and wrap predecessors independently.
* Count exact loads, transposes, arithmetic and synchronization
  sites in virtual assembly, rejecting calls or local arrays.
  Solve liveness on the control flow including backedges.
  Compare the peak on the column path and steady carry with
  the unmodified pipeline and the 64-register target. Check
  for live panel words across the shared grid barrier, and
  verify the analysis with straight-line and loop controls.
  Distinguish virtual pressure, the native register cap,
  and sustained speed. No new GPU allocation for this test.
* Retire a proposed layout if its actual load/use schedule
  loses the 10% local work margin under the original pricing.
  If the remaining schedule needs compiler action, identify
  the required load and register changes before device work.
  Keep all credited prices at the verified conditional level.

## Shared memory and operands

The [carry implementation](gfn_byte_scale_ring.cuh) uses
26,240 bytes of the carry half's 32 KiB. The transpose,
slopes, saved quotients, panel and padded constants occupy
8,192, 8,448, 6,912, 2,304 and 384 bytes respectively.
Load the panel into shared memory once per block. Stage from
global memory because lanes in a warp need different words.
The first compilation used a const global, which Clang put
in constant memory. The final comparison uses ordinary global
storage for all tensor versions.

For a warp lane \(4g+s\), store a vector of four words
at \(8s+(g\mathbin{\rm xor}2s)\). Supply its address to
ldmatrix.x4 at lane \(8s+g\). At lane \(4g+t\) register
s now supplies four bytes of field \(4b+t\) for digit
\(4g+s\) in block b of the inner product. Its matrix word
contains column g at positions \(16b+4t\) through \(16b+4t+3\).
The output pair goes to columns \(2t\) and \(2t+1\).
Restore an input for emission by XOR. Use unsigned 32-bit
arithmetic to pack the low 24 bits of the correction.
One tested correction had magnitude 3,945,435,880.

Each warp owns a 33-slot row of each slope. At tile T
positions 0 and 32 alternate, with 32 supplying startup.
For each of the three field groups store only the fourth
quotient. The eight quartets use positions 1 through 7
and either 0 or 8. Four owners occupy each position.
Permute warp w to \(\lfloor w/2\rfloor+8(w\bmod 2)\) so
the two startup writes by odd legs 1 and 3 each use all
32 banks. On the very first quartet, negate the incoming
slope for digit zero and the incoming quotient in all
four owners. The input buffer reuse and each quotient
exchange have explicit warp barriers.

The [independent layout replay](gfn_byte_scale_layout.py)
passed 2,816 direct arithmetic comparisons, the two odd
startup legs and the bank tests. The first and last groups
of 16 rows over 128 tiles matched 1,441,792 predecessor and
output positions. Exactly eleven field predecessors were
negated at the wrap. The plane index and ring slot were
included in the sector checks. This tests the specified
lane mapping with host emulation.

## Compiled paths

The [generator](gfn_byte_scale_ring.py) inserts the carry
into a temporary copy of the shift-specific split kernel.
The [liveness calculation](gfn_byte_scale_live.py) takes
the union of successor live-ins, subtracts destinations
and adds sources, iterating to a fixed point. Count two
words per 64-bit register, one per 16- or 32-bit register
and exclude predicates. Split the paths at the role branch
following the grid barrier. The steady count begins after
the startup publication and excludes the dispatch, panel
loads before the startup test, and common loop tail.

| Panel policy | Body | Steady | Grid live | Column peak | Steady peak | Startup peak | Local column / steady | Panel at column stores |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original scalar | 4,028 | 819 | 183 | 219 | 231 | 227 | 39 / 51 | 0 |
| Reload all | 3,837 | 686 | 249 | 285 | 309 | 306 | 39 / 63 | 0 |
| Keep 18 | 3,856 | 686 | 231 | 267 | 273 | 270 | 57 / 63 | 18 |
| Keep 16, overwrite | 3,902 | 686 | 233 | 267 | 277 | 274 | 53 / 63 | 0 |
| Keep 18, overwrite | 3,902 | 686 | 231 | 263 | 273 | 270 | 53 / 63 | 0 |

All 20 cases matched across workload and multiplier, with
no calls or local storage in virtual assembly. The local
diagnostic discards all invariant values at the grid barrier
apart from panel words. This would require regenerating many
addresses. The original has 183 live words there in virtual
code, yet used 64 native registers. Neither liveness column
predicts native allocation. An initial experiment testing
the role again after the merge kept all 18 panel words live
through the column. Writing dummy values before the merge
removes them from column stores, but adds operations and
causes the compiler to merge final stores on the column paths.

## Cost decision

Each steady carry has 72 signed MMA instructions, 11 DP2A,
three warp matrix loads and three vector stores to shared
memory, six vector shared constant loads, three vector global
stores and nine warp barriers. With k pinned panel words the
carry arm loads the remaining \(18-k\) per active epoch.
All eleven DP2A coefficients also have explicit immediate
moves to registers in the steady virtual code.

The [additive model](gfn_byte_scale_cost.py) had room for
.195 or 4.164 additional units at k=16 or 18 respectively
before missing the 10% local threshold. Charge one per
barrier site, crediting two old counted barriers, or one
per extra coefficient move, or both. The original proxy
already includes the shared traffic, assembly, corrections,
bias and field constants. The following tests use the same
one-warp startup allowance as before.

| Added work | k=16 affected saving | k=18 affected saving |
| --- | ---: | ---: |
| Seven net barrier sites | 8.077% | 9.198% |
| Eleven coefficient moves | 6.946% | 8.068% |
| Both | 4.968% | 6.089% |
| Both and noncarry dummy writes | −1.921% | −1.661% |

For the last line charge \(130k(40\cdot1024-32\cdot512)/2^{21}\)
extra units per live digit. The calculation gives no benefit
for potential elimination of waits or native instruction
folding. It also omits the new global staging cost and
possible spills. Retire this implementation under the work
gate. The [two-product scalar inverse](gfn_floor_weight.md)
needs no long-lived byte panel.

## Reproduction

Run in the project directory, first with the layout script
and then with the ring script.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_byte_scale_layout.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_byte_scale_ring.py
~~~

The layout run used 1.39 M4 CPU / 1.43 elapsed seconds with
peak 72,417,280 bytes. The 20-case compilation used 11.68
CPU / 12.01 elapsed and peak 198,017,024 bytes. Earlier
compilation probes used 5.04 and 2.72 CPU seconds. The
cost calculation was checked separately. No accelerator
or search jobs for the byte implementation.
