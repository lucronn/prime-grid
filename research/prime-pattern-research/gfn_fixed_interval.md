# Continuous timing of the fixed-index eight-term square

## Protocol before integration · December 21, 2026

The [offline hardware compiler](gfn_direct_sass.md) showed that
the alternating middle still contains four two-trip loops.
Use the existing named layers for the two middle subtransforms
in each direction, keep the full fold for the deepest octet
split and use the [earlier row addressing](gfn_ring_alternative.md#middle-pass)
in the middle only. Select the eight-term version first because
it saves 755 of 2,582 instruction visits with three additional
wide multiply instructions, compares bitwise at every exit and
keeps the same root bank. The direct version saves 90 additional
visits at a cost of another 64 wide multiplies and a separate
normalization. Its measured runtime is an open question.

Compare both octets on the original cooperative schedule.
Keep the previous column functions, root bank, signed carry,
draws, multiplier stream and buffers, including the cooperative
scratch address for both arms. The only change to the timer
is the middle kernel call. Run the first input at shift one
with a new allocation at shift four if it passes. Use the
[interval protocol](gfn_ring_interval.md#timing-gates) and
[price rules](gfn_ring_interval.md#rate-transfer-and-price-gates)
including all boundaries, proof costs, independent verification
and retries. No combination with split rates or new screening
prices.

* Require the checked GMP prefix and 18 damage controls, four
  segmented six-field reference blocks per phase, all input
  restores and continuous output comparisons. Check all 13
  native resource records against the build log, requiring
  zero stack, local storage and spills. Require two active
  column and cooperative blocks and three middle blocks on
  each T4 SM. Check 16 KiB and 17 KiB in the two middles.
* Each phase has four warmup pairs and eight scored pairs
  over 1,584 mixed or 1,537 plain steps. Preserve the timing
  order, phase reversal and sensor checks. Require at least
  1% pooled arithmetic saving, positive gain in each phase
  half, ordering and matched time slot, and at most 2%
  absolute rate drift per arm per phase.
* Require both nominal and .99 prices to beat the matched
  original and the 112,729.032848 / 113,852.375993 T4-year
  baseline on each allocation and in the pooled comparison.
  Verify the frozen source maps and resource gate before
  requesting a supervised free T4 with the existing cutoff.
  Validate the source, measurement order, release and rates
  independently before giving any timing credit.

## Offline preflight

The [trial generator](gfn_fixed_interval_t4.py) produces 57
files at both shifts. Sorted source-map SHA256 digests are

* One b9c9f74f92f3079c8ef3214c865a9259f5d41cca905c21ea58adf3a9b35b359c
* Four 892199b68298c1908a1b12efa5c28de930ea58da013ee87e4166b130e2bd4e66

The [package check](gfn_fixed_interval_check.py) used a fresh
isolated Python import without access to the project path
and verified both host-compiler choices, artifacts and trial
identities. Both 3,197-bit exponent schedules matched an
independent power calculation. The mixed intervals have
784 and 796 multiplications by three respectively. Both
timers coincide after changing the function and middle
symbol. All other steps use the same buffers and kernels.
There are 37,452 steps per arm including warmup and
24,968 scored. An independent dispatch review verified
the two original and fixed setup paths, all 32 four-layer
pair choices, the last full fold and all 12,288 shared
memory reuse events per block. The setup compares both
representations at each block to the six-field reference.
Each timed input and output is checked against both
corresponding octet snapshots.

The generated C++ from both source bundles has identical
transform and arithmetic headers. UBSan compared signed
words directly across 512 blocks in each of eleven fields.
Inputs use seed 20261221 and include signed endpoints.
All **230,686,720** comparisons agreed across four layer
groups, four shared exchanges, the final split and the
eight-term squares. These are ten views of one full-width
input. The signed comparison and bundle checks took 4.82 M4
CPU / 5.15 wall seconds and 165,216,256 bytes peak RSS.

Both complete Linux aarch64 worker executables built offline
using the [NVIDIA compiler setup](gfn_direct_sass.md#reproduction)
with libgmp-dev, the driver's build command for g++-13 and
the toolkit library directory on the linker search path.
The executable was disassembled without running it. For
all 13 kernels whose resources the trial records, the
assembler reported zero frame and spill bytes. Each
cooperative kernel uses 64 registers and 32 KiB shared.
The two timed middles use 80 registers with 16 and 17 KiB
respectively. The compiled middle instruction encodings
matched the standalone builds exactly at both shifts,
including padding and instruction control bits.

The hashes below are over the concatenated hexadecimal
words of each cuobjdump function, in display order with
the 0x prefix and delimiters stripped. This checks the
same control and fixed body across all three compilations.

* Original 612a0b824fb8875640dc32cb00e7ba3e07f05467f8cb9dd68e1e3d9d96f7aff5
* Fixed 76191187dd130c123c62fd183afcb48ab6a2d83d32c0c57b9d70a09478755023

Full compilation and disassembly used 29.18 guest CPU /
29.31 elapsed seconds and 368,360 KiB peak RSS for both
builds. The independent text and opcode check took 1.15 M4
CPU / 1.18 elapsed seconds. Static allocation leaves room
for both required cooperative and middle block counts.

### Receipt controls

The [reader](gfn_fixed_interval_replay.py) checks each build
record against the device, uses the lesser of both middle
occupancies and applies the earlier full-interval timing
and price gates. For each shift an independent synthetic
186-line schedule built from the real compiler log passed.
Replacing any one line with a bad record failed. Ninety-one
additional controls per shift changed a register count,
local bytes, shared bytes, block count, frame, spill stores
or spill loads. All failed. Reducing just the fixed middle
to two blocks also failed, as did equal timing, insufficient
elapsed time and three changed source maps per shift.
Synthetic controls took 1.95 M4 CPU / 1.99 elapsed seconds.
No synthetic observation enters a timing estimate.

### Campaign sensitivity before native timing

Taking the original two arithmetic fees times a common
factor and keeping every other fee fixed gives the following
[prices](gfn_ring_interval_cost.py) at the same workloads.
A uniform 1% cut in both fees saves 1,080.465505 nominal or
1,091.391244 reduced-density T4-years, equivalent to .958463%
or .958602% of the whole campaign. A 5% cut gives
107,326.705323 / 108,395.419773 T4-years. These are price
sensitivities. The machine-code counts supply neither fee.
Replay used 2.71 M4 CPU / 2.74 elapsed seconds.

## Reproduction

Run the source checks from the project directory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_fixed_interval_check.py
~~~

For each point the packaged map can be rebuilt by calling
configuration(point).payload() from the trial generator and
writing its name-to-content mapping into an empty directory.
Use the result of the trial's build("g++-13", False) in the
toolkit environment, then cuobjdump --dump-sass check and
cuobjdump --dump-resource-usage check. The supervised T4
command for the first point is

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_fixed_interval_t4.py --point one --run
~~~

Use gfn_fixed_interval_replay.py with the released first
attempt ID. A passing first result allows --point four on
an independent allocation and --replication followed by
that second ID in the reader.

## From middle instructions to the repeated step

A separate inspection of the complete one-shift disassembly
identified the ordinary paths in ring::pipeline for both
multipliers. Rechecking both executables against the launch
schedule gave these same counts. Read cuobjdump offsets in
hexadecimal, inclusive. Each instruction uses 16 bytes.
Take the fallthrough at BRA.DIV for converged column warps.
Count all predicated sites in each body.

| Body | Start | End | Visits per warp | Warps per internal step |
| --- | ---: | ---: | ---: | ---: |
| Carry advance | 24f0 | 4f50 | 679 | 65,536 |
| Forward | 5050 | 82a0 | 806 | 45,056 |
| Held inverse | 82b0 | b3d0 | 787 | 352 |
| Ordinary inverse | b3e0 | e610 | 804 | 44,704 |
| Fixed middle | 0000 | 7220 | 1,827 | 45,056 |

The [schedule](gfn_ring_indices.py) uses 32 carry blocks and
22 of each column role with 16 warps each, over 128 tiles.
The held inverse replaces one ordinary tile. Each of the
5,632 middle blocks has eight warps. The cooperative
bodies total 117,033,120 visits. Adding the [middle](gfn_direct_sass.md)
gives 233,367,712 visits in the original and 199,350,432 in
the fixed version, down **14.576687%**. Giving the original
middle its 388 disabled visits per warp for free and keeping
the common bodies identical gives **7.659391%**. Both
conventions omit common dispatch, bootstrap, the grid
barrier protocol, launches and interval endpoints. Neither
models clocks, memory stalls, overlap between roles or
instruction throughput. The second figure is a sensitivity
to predication. Elapsed savings remain unmeasured.

Both stand-alone column kernels are straight-line, with
803 forward and 800 inverse sites. Ten loop-control visits
per transition across 129 transitions and 76 blocks of
16 warps amount to just 1,568,640 visits. The separate
[barrier cost](gfn_ring_probe.md#native-results) depends on
device synchronization. Rechecking both executables used
.18 M4 CPU / .20 elapsed seconds, peak 70,172,672 bytes.

## First shift-one allocation

Attempt afa967672fb64eea9fa2be6245347cf4 returned HTTP 503
before assignment after a 26-minute gap since the previous
release. The 57-file source manifest matched the pinned
build. The supervisor closed the reservation after 64.42 s
including the delayed assignment check. The archive contained
no assigned endpoint or report. The starting and release
meters were idle at zero balance and zero metered CU. A
separate read at 16:46 UTC on December 21 verified zero
assignments and zero CU/hour. M4 controller cost was 2.30
CPU / 67.32 elapsed seconds, peak 126,091,264 bytes.
The first timing is pending. Keep the original campaign
prices until both independent timing gates pass.

## Second shift-one allocation

Attempt d8a0750753bc4e1b8ac7fbd95a8c06e1 returned HTTP 503
before assignment after more than 56 minutes since release.
The reservation closed in 64.40 seconds. Both source maps
matched the 57-file pinned build, both budgets showed zero
metered CU and both archives lacked an assignment or report.
A fresh free-account read showed zero balance, zero assignments
and zero CU/hour. The controller used 4.78 M4 CPU / 71.17
elapsed seconds, peak 126,091,264 bytes. Further setup attempts
are deferred while testing [shared folds](gfn_fold_reuse.md)
offline. The fixed-index timing is pending.
