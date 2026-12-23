# Native audit of the preweighted generalized Fermat power

## Decision rule before compilation · December 22, 2026

The [preweighted first split](gfn_discovery_prefix_weight.md)
removes a modular product from a forward pair. Virtual code
increases peak work on the timed 142-epoch dispatch at equal
prices, but the conclusion reverses with free conversions.
Rebuild K and the selected fence for d = 484 and 538 using the
existing complete linked parity trials, CUDA 13.0.2 targeting
sm_75, g++-13 and a disposable 1-core, 1 GiB ARM64 Debian guest.
Check the normalized controls against the archived K hashes.
The guest compiles and disassembles. Use zero GPU time and
Colab units. Keep 43-bit outcomes and reserve labels 7–15 sealed.

* Check both multipliers for register allocation, spills, stack,
  local memory, shared memory, occupancy, actual branch lowering,
  field loads, parity traffic and convergence. Compare both
  disassemblers with embedded control words. A spill or invalid
  role or synchronization path rejects a build for timing.
* Recover issued warp paths including the fifteen bootstrap
  skips per carrying block and the mixed-lane initializer. Count
  predicated sites even if a predicate is false. Count the
  appropriate path of a uniform branch. Replay all 40 blocks
  per epoch for each metric. Check against the old control
  accounting independently. Use aggregate and busiest-block
  visits, encoded issue distance and wait-mask sites. These
  measures omit dynamic stalls and repeated synchronization
  polling. Include standalone edges, exits and middle roles
  at lengths 32, 33, 1537 and 1584.
* Compare the existing 142-epoch forward-first and inverse-first
  permutations and the 95-image schedule, each against its
  matched K and against the original K. Keep reassignments
  conditional on unchanged role prices. A new placement must
  carry its own memory charge. A priority candidate improves
  both summed and peak visits and issue distance for both bases
  and both multipliers, with no additional waits or load bytes.
  Retain any unfavorable counts. A trade-off requires separate
  evidence before allocating hardware. An independent elapsed
  comparison including setup, retries, proof and verification
  costs is needed for any new campaign credit.

## Follow-up before rebuilding the carry

The fence costs 22–23 extra native visits per regular warp on
average, losing the total even after 20 fewer forward visits.
Its extra wait sites also appear in both carrying arms. Move the
uniform row decision up to the beginning of the carry while
retaining all existing words and columns. The arithmetic right
shift of the signed dispatch word yields −1 for idle, 0 for
initialization and 1 through 127 for regular work. Group the
two exceptional cases before the block-uniform branch. This
could eliminate a regular-path test and move emission selection
ahead of the live projected values. Compare full specialization
with a second variant retaining the original tile test to
isolate the effect of the signed decode. The first iteration
must still reach the common grid synchronization on all lanes.
Use the same resource and timing gates. Check the actual
lowering for merging, divergent masks and duplicated cold
paths. Cross-check all physical dispatch codes and the two
row choices before relying on the comparison.

## Signed product check before building it

Independent inspection of the original fence identified six
fixed-field multiplies emitted as unsigned wide products with
an extra sign shift and high-word correction. The K control
keeps the signed forms. In the fence source, constrain the
six \(v_j\) inputs with a single 32-bit register move per
operand before the fixed-field product. Also try the explicit
signed multiply-add for just those six products. For a constant
row coefficient \(w_j\), both compute
\(z+v_j w_j\bmod 2^{64}\) with signed 32-bit inputs. Require
the revised code to preserve all previous residue and range
checks, then check whether NVCC drops the redundant conversions.
Keep the guard, output row values and paired cross terms fixed.
Compare against the fence and K. Prior successful use of a
32-bit move concerned a different [terminal square](gfn_discovery_terminal_bridge.md#linked-t4-code).

## Placement check before the last two builds

Both product variants recovered six signed-wide operations
yet used 417 visits and at least 19 waits on a regular warp.
Early specialization with signed decode used 410 visits
and 18 or 19 waits against K at 410 and 16. Test the remaining
two natural cut points with the signed decode. Keep recovery
shared and branch before the predecessor exchange, or keep
that exchange shared and branch immediately before projection.
The first makes the loaded field words common to both branches.
The second also shares neighbor reads. A warp may only exchange
with other lanes in its own uniformly selected arm. End this
placement study after these two cuts. Test both inputs under
the same predeclared native comparison.

## Result · December 22, 2026

The fastest-looking variant by aggregate encoded spacing branches
immediately before projection. At length 1,584 it cuts that sum
by 1.218878% and adds 2.960990% more dependency wait sites.
The original schedule's busiest blocks also execute 0.230873%
more instructions. Every alternative adds wait sites in both
metrics, across both inputs, both multipliers, three schedules
and four lengths. End this placement study with **zero elapsed
credit**. The earlier virtual instruction counts overstated the
benefit of the fence. The [campaign price](gfn_discovery_prefix42.md#result-at-matched-odds)
is 95,750.485438 modeled T4-years.

### Arithmetic and dispatch checks

The [preweighting proof](gfn_discovery_prefix_weight.md#residue-and-signed-range)
applies unchanged. In the upper half the emitted residue is
\(\beta y\bmod q\), so the first forward pair needs just
\(x+\beta y,x-\beta y\). The two internal product variants
respect that identity. A 32-bit move preserves the operand.
Signed wide multiply-add computes the low 64 bits of the same
signed product plus the unsigned accumulator. Each product fits
in a signed 64-bit word and the established final bound permits
the existing signed interpretation.

The 17,040 dispatch words across three tables all use high
byte 255, 0, or 1 through 127. NVCC emits a signed right shift.
For unsigned low part \(0\le r<2^{24}\), the signed value is
\(-2^{24}+r\) for idle, \(r\) for bootstrap and \(t2^{24}+r\)
otherwise. Testing the word against 0 and 0xffffff makes these
three cases disjoint. A live block b owns rows
\(16(b-8)\) through \(16(b-8)+15\) for \(8\le b<40\).
Thus b ≥ 24 selects exactly rows 256 through 511. At every
cut all lanes sharing a predecessor agree on the branch.
The idle arm rejoins at the loop tail, so every lane reaches
the next grid synchronization. The column and bootstrap
barriers use IDs 1 and 2 respectively, each with 512 threads.

A [two-square host replay](gfn_discovery_parity_chain.cpp) using
the revised signed and projection sources separately at d = 484
checked 46,137,344 inverse and carried words per implementation,
142 epochs, both wrap draws 1212 and 1220, the subsequent square
and both checkpoint restarts. Each run recorded 636,298 misses
with nearest-only lifting, rejected five corrupted transfers
and rejected three parity faults per restart under UBSan. The
host selects the early carry specialization by group ≥ 16.
The CUDA-only dispatch, inline PTX and synchronization checks
come from the tables and disassembly. Hardware timing and
execution of these new device images remain untested.

### Native counts

The [audit](gfn_discovery_prefix_native.py) regenerated all
sources, checked both disassemblies of each of 16 linked sm_75
images and verified control words against the binary. Each image
contains eight kernels. Both pipeline kernels use 64 registers
per thread, 1,024 threads and 65,536 dynamic shared bytes per
block, allowing one block per SM. All passed stack, spill and
local-memory checks. The five arithmetic kernels outside the
pipeline matched K. Both K digests matched their archived values
after [normalizing one NVCC symbol tag](gfn_discovery_torus_native.py)
at twelve positions. All role triples agree across d = 484, 538
and multipliers 1, 3 except for the original fence.

Triples give instruction visits, encoded issue spacing and
nonempty wait masks on an issued warp path. Take the converged
branch around the fallback helper. Include predicated sites,
the mixed-lane seed warp and fifteen skip warps per initializing
block. The signed idle arm includes both the predicated break
and the branch. Grid polling and dynamic stalls are excluded.

| Carry implementation | Regular lower | Regular upper |
| --- | ---: | ---: |
| Original K | 410 / 861 / 16 | 410 / 861 / 16 |
| Fence, d = 484, a = 1 | 432 / 908 / 22 | 433 / 906 / 22 |
| Fence, d = 484, a = 3 | 432 / 897 / 21 | 433 / 892 / 22 |
| Fence, d = 538, a = 1 | 433 / 891 / 21 | 431 / 893 / 21 |
| Fence, d = 538, a = 3 | 434 / 904 / 22 | 430 / 902 / 20 |
| Signed register move | 417 / 889 / 20 | 417 / 889 / 20 |
| Explicit signed multiply-add | 417 / 883 / 19 | 417 / 883 / 19 |
| Early, ordinary decode | 411 / 890 / 18 | 411 / 879 / 19 |
| Early, signed decode | 410 / 869 / 18 | 410 / 858 / 19 |
| Before exchange | 415 / 865 / 17 | 415 / 865 / 18 |
| Before projection | 414 / 837 / 18 | 414 / 837 / 19 |

The forward role changes from 609 / 1333 / 35 to 589 / 1277–1278 / 36
and requests 316 instead of 328 global load bytes per lane.
The inverse changes from 656 / 1343 / 32 to 656 / 1337 / 32.
The fence converts six signed wide operations to unsigned
forms with sign corrections, dropping the signed count from
70 to 64. The two explicit signed variants restore all six.
The signed high-byte decode reduces regular work at the cost
of increasing idle carry from 11 / 42 / 2 to 17 / 60 / 2.
The fence adds 0.629–0.667% aggregate visits per boundary.

The independent K accounting gives the same original aggregate
(85,994,176, 188,872,480, 4,302,208) and 40 times the sum of
epoch maxima (95,080,560, 203,722,280, 4,665,440). The slice
adds the standalone edges and one middle per step to the
internal boundaries. Positive entries are percentage savings
against K on the same dispatch for a 1,584-step slice.

| Variant | Aggregate visits / spacing / waits | Original peak visits / spacing / waits |
| --- | ---: | ---: |
| Fence, range | −0.3931 to −0.3707 / −0.0699 to 0.2409 / −8.3060 to −6.2123 | −1.2324 to −1.1895 / −0.9739 to −0.6075 / −10.1632 to −7.7302 |
| Move | 0.3032 / 0.3030 / −4.3544 | −0.3536 / −0.5086 / −5.5216 |
| Multiply-add | 0.3032 / 0.4273 / −3.4255 | −0.3536 / −0.3602 / −4.4173 |
| Early | 0.5728 / 0.3820 / −2.9605 | −0.0364 / −0.5082 / −3.5367 |
| Signed | 0.5124 / 0.6699 / −2.9605 | −0.0195 / −0.0410 / −3.5367 |
| Exchange | 0.2878 / 0.6388 / −2.0321 | −0.2837 / 0.0325 / −2.4329 |
| Projection | 0.3327 / 1.2189 / −2.9610 | −0.2309 / 0.7250 / −3.5373 |

The following projections hold the compiled role prices fixed.
The 89-image permutation places inverses first. Its widths and
live footprint agree with the original. The 95-image schedule
also changes the widths of the inverse and forward portions.

| Variant and live images | Peak savings against matched K | Peak savings against original K |
| --- | ---: | ---: |
| Signed 89 | 0.0798 / 0.0472 / −4.5063 | 0.3126 / 0.0703 / −4.8308 |
| Exchange 89 | −0.1850 / 0.1461 / −3.4059 | 0.0483 / 0.1693 / −3.7271 |
| Projection 89 | −0.1321 / 0.8389 / −4.5068 | 0.1012 / 0.8618 / −4.8314 |
| Signed 95 | 0.3890 / 0.3979 / −4.4317 | 1.3364 / 0.4922 / −4.4857 |
| Exchange 95 | 0.1222 / 0.4969 / −3.3285 | 1.0722 / 0.5911 / −3.3820 |
| Projection 95 | 0.1755 / 1.1901 / −4.4322 | 1.1250 / 1.2837 / −4.4863 |

### Exact sensitivity to dependency waits

Price every nonempty wait mask at \(w\ge0\) additional fixed
spacing units. If block b in epoch e has spacing \(s_{eb}\)
and wait count \(t_{eb}\), the peak proxy per boundary is
\[
40\left[32(s_{\rm entry}+w t_{\rm entry})
+\sum_e\max_b(s_{eb}+w t_{eb})\right].
\]
A change of maximizing block requires a pairwise intersection.
Group equal sets of block lines, enumerate every nonnegative
intersection with exact fractions and take the steeper maximizer
at ties. Check continuity, increasing slopes and both endpoint
metrics. The difference between two such functions is affine
between consecutive knots of their union, so solving each piece
gives all strict winning intervals. The common middle and edge
charges cancel. An independent calculation reproduced the
original and inverse-first projection crossings and all three
original exchange crossings.

| Cut | Spacing saved per boundary | Added wait sites | Aggregate wins for w |
| --- | ---: | ---: | --- |
| Signed | 2,119,168 | 208,864 | [0, 66224/6527) |
| Exchange | 2,020,864 | 143,360 | [0, 3947/280) |
| Projection | 3,855,872 | 208,896 | [0, 443/24) |

| Cut | Original peak vs K | Inverse-first 89 vs matched K | Inverse-first 95 vs matched K |
| --- | --- | --- | --- |
| Signed | None | [0, 3904/4319) or (16256/1729, 125216/8383) | [0, 7152/509) |
| Exchange | [0, 28/43) or (91/10, 1057/47) | [0, 35/2) | [0, 3220/193) |
| Projection | [0, 4963/205) | [0, 5257/262) | [0, 5012/257) |

Against the original K, inverse-first projection wins the
peak proxy up to 5317/280 at 89 images or 2511/130 at 95.
Thus the aggregate threshold **443/24 ≈ 18.4583** limits
simultaneous improvement for projection across these comparisons.
Wait masks can hide different amounts of latency and the
single price is uncalibrated. Also, scaling the observed
3.978355331 ms mixed step by the 95-image peak spacing reduction
of 1.283687% suggests 51.07 µs at zero extra wait cost. The
[traffic model](gfn_discovery_prefix_weight.md#alternative-dispatch-and-traffic)
charges 25.37–249.89 µs for extra data and draws at 320 GB/s.
Even the sign of that comparison depends on cache assumptions.

### Budget sanity check

Replaying the [conditional bills](gfn_discovery_resident_price.py)
gives 95,695.402956 and 95,750.485438 T4-years. Take the larger.
The 1,591,069 primary jobs each include 312,013,152 eligible
mixed steps. At the campaign rate of 5.386190571241010 ms per
step, these alone cost 84,730.479313 T4-years, or 88.49% of
the budget. Compute this as the product of jobs, steps and rate
divided by 31,557,600,000 ms per year. A 10% change in that
rate moves the total by 8,473.047931 years with all other
charges fixed. The [observed shorter timing](gfn_discovery_signed_middle.md#connected-t4-result-and-sanity-check)
covered just 0.001914% of one known composite. The 42-bit
screen and the assumed 82.232432-bit depth also differ.
The [yield replay](gfn_discovery_full_trits.md#campaign-sanity-check)
reproduced 50.008899% conditional delivery, dropping to
49.660167% at 1% lower prime yield. Winning priority and
refereed publication remain separate requirements under the
[EFF rules](https://www.eff.org/awards/coop/rules).

### Reproduction

Use the [offline host environment](gfn_discovery_full_trits.md#reproduction).
Stage in an empty directory. Copy the tree and the driver with
gfn_discovery_parity_native.py and gfn_direct_sass.py to Debian
13 ARM64. Build there, then return the entire tree for audit.

~~~sh
python -B gfn_discovery_prefix_native.py stage TRIALS
nice -n 19 python3 -B -u gfn_discovery_prefix_native.py build TRIALS --toolkit /var/tmp/gfn-cuda
python -B gfn_discovery_prefix_native.py audit TRIALS --verbose
python -B gfn_discovery_prefix_native.py replay
python -B -c 'from gfn_discovery_full_trits import campaign; campaign()'
~~~

NVCC 13.0.88, g++ 13.3.0-16, nvdisasm and cuobjdump 13.0.85
used the seven SBSA archives from CUDA 13.0.2. The host and
guest checked them against the [toolkit manifest](https://developer.download.nvidia.com/compute/cuda/redist/redistrib_13.0.2.json)
with SHA256 fce66717a81c510ffeb89ecc3e79849ab34af3b80139f750876d9033e31d71c2.
The toolkit root uses lib64 pointing to lib. The driver pins
all [new module digests](gfn_discovery_prefix_native.py) and
imports the [two K digests](gfn_discovery_centered_native.py).

Four serial batches of four builds used 54.65 CPU seconds and
353,084 KiB peak in a one-core, 1 GiB guest. The guest was
removed after copying and checking the results. On one
low-priority M4 thread the verbose audit used 2.46 CPU seconds,
2.52 wall seconds and 103,677,952 peak resident bytes. Both
host replays together used 25.45 CPU seconds, 26.45 wall
seconds and 351,879,168 peak resident bytes. The two campaign
checks used 1.99 CPU seconds. Setup, development and independent
review are additional. Zero GPU and Colab use. The original
43-bit outcomes and reserved labels 7–15 stayed sealed.
