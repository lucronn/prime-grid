# Matched full-interval timing of the weighted inverse

## Protocol before allocation · December 21, 2026

The [combined local check](gfn_floor_weight.md) reduced the
standalone arithmetic instruction proxy by about 2.45%. A
proportional effect on measured arithmetic would save about
2,649 nominal or 2,676 reduced-density T4-years. Compare the
original 76-block ring with the same geometry using the
weighted octet, one-word interior carry and two-word weighted
exit. Each arm uses its own root bank. Both run at the same
input, work, scratch, and draw addresses with identical initial
signed images, multiplier stream and draws. The [trial](gfn_floor_interval_t4.py)
has its own 64-file source bundle. Use the existing free T4
controller, watchdog and 780-second work limit. Start with
shift one. Require a qualifying first result and a verified
release before an independently assigned shift-four repeat.

### Correctness and matched timing

Keep the existing GMP prefix, 18 damage controls, redraws and
three signed paths checked against a six-field reference for
each of the four setup blocks. Switch the vector path to
the new roots only after both starting images are prepared.
The two-bank setup test checks all fields for equality
outside inverse slots 6 and 7.

Each setup interval has 24 slices ending with a strict carry.
The [continuous run](gfn_floor_interval.cuh) uses a strict
carry only on its final step. The different rounding choices
can change the signed output even when it decodes to the same
number. During the first warmup, read the independent six-field
endpoint for the current phase. Check each continuous result
against it after validating the signed export and carry witness.
Require the original ring also to match its segmented result
exactly. Save the continuous weighted result after validation.
Every subsequent replay must match its own continuous endpoint
bit for bit. Check the input copy for every timing. Keep the
value checks and copies outside the arithmetic timer.

Use the [existing order, timing and price gates](gfn_ring_interval.md#timing-gates)
for 1,584 mixed and 1,537 plain steps. Four warmup pairs per
phase precede eight scored pairs. Require valid sensor records,
at most 2% absolute half drift per arm and phase, positive
savings in each phase by half, direct order and matched slot,
and at least 1% pooled time saved on each allocation. Check
19 kernels against native register, shared memory and spill
reports. Both cooperative grids need two blocks per SM for
both multipliers. Require two resident blocks for each octet
column kernel and three for each middle kernel.

Apply the same worst-case ratio and absolute time charges,
draw and export maxima, retry schedule and independent proof
and recovery costs. Require both primary costs below the
matched original and frozen 112,729.032848 / 113,852.375993
T4-years for each point separately and pooled. Check
[receipts](gfn_floor_interval_replay.py) and arithmetic prices
independently before crediting any savings. The earlier split
trial has a separate comparison and replication requirement.

### Pinned local inputs

SHA-256 of the sorted maps of transmitted file hashes follows.

* One 886f5f0ec88af50a0a0a843a3ef1561fe374607a8960e2cbc553c78a46a8d902
* Four 17590ae21a18a468e5a513465c6209c27a95be91e74c86a4f986db194df5b79d

Each map includes the driver, generated kernels, complete setup,
timing logic and power headers. The offline command is

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_interval_preflight.py
~~~

### Placement check before choosing a device comparison

Check the [fixed-placement warning](gfn_aligned_octet_placement.md)
using the measured compiler counts of 1,015 inverse, 1,039
forward, 681 interior and 726 exit for the weighted arm.
Enumerate all assignments of the 76 original blocks to
40 SMs with at most two blocks per SM. Compare the sum of
per-epoch peak loads on the same placement for both arms.
Allow the weighted arm a free bootstrap and price the old
bootstrap at up to a full carry per startup warp. Include
the changed initial or final columns and one strict exit at
both interval lengths. Cross-check the comparison for the
[split layout](gfn_ring_split.md#what-the-load-model-predicts)
with both halves active. Keep the original ordinary timing
driver as a control. Prefer a direct comparison on the layout
where the smaller carry can shorten the critical path if the
ordinary upper bound lies below the 1% device gate. This is
a sensitivity to warp costs and scheduling.

## Local results

The [preflight](gfn_floor_interval_preflight.py) isolated the
worker import chain with only the packaged sources and Python
standard library. It checked both compiler commands and worker
identities, the independently computed 3,197 exponent bits and
the two complete manifests. Clang 22 accepted each complete
host and sm_75 device translation unit with CUDA declarations,
a block-barrier substitute for grid sync, and a declaration
for the Linux random source. All three CPU validators compiled.

Both full virtual assemblies had 50 kernel entry points. The
19 reported resource symbols were unique and present for each
configuration. The original ring counted 4,325 instructions and
the new ring 4,139, both with seven block barriers including
the stub and one warp barrier. Inverse and exit counts matched
the earlier 1,022 to 1,015 and 770 to 726. These kernel counts
include mutually exclusive paths. Timing and native resource
checks are pending.

The [host dispatch test](gfn_floor_interval_dispatch.cpp) uses
the generated setup and continuous control flow with tagged
kernel calls under UBSan. The mock reserves two bits to force
different valid representations for sliced and continuous results.
Per configuration it matched all 48 restores and visits, four
continuous value comparisons, the 49,936 scored step dispatches
and their order. It caught an incorrect root bank, an incorrect
value at continuous calibration, a damaged restore and a changed
representation in a later repeat. The tags check scheduling.
The [arithmetic tests](gfn_floor_weight.md#arithmetic-checks-and-negative-controls)
supply the independent numerical evidence.

An independent host check generated field roots from quadratic
nonresidues and exact signed reciprocals. The two shapes share
byte-identical transform code. Reusing the bank for the three
initializations in order, the weighted result matched all
71,513,728 bytes after substituting just two predicted entries
per field. It detected 99 bit mutations. All 891 pairs from the
nine-point boundary grid per input matched exact floor products
and the expected rescaling. The old root bank caused 847 value
mismatches. This check used 1.63 M4 CPU / 1.97 elapsed seconds
and peak RSS 123,977,728 bytes.

The receipt reader accepted two synthetic 192-line logs built
from the earlier reference timing. It rejected 134 mutations
per shape covering every round, resource mismatches and both
residency gates, plus four duplicate allocation controls. It
used 2.01 M4 CPU / 2.03 elapsed seconds with peak RSS 81,068,032
bytes. Synthetic times have no weight in the device decision.

The final preflight used 21.96 M4 CPU / 22.84 elapsed seconds
with peak RSS 256,180,224 bytes. Earlier local pilots included
a missing CUDA minimum declaration, an incomplete mock image,
and an assembly probe that picked up the source-tree template
through a quoted include. The final probe selects the packaged
unit by its include path and verifies all 19 reported symbols.
The direct dispatch check also caught a signed size comparison
before the final source pin.

## Placement decision

The [enumeration](gfn_floor_placement.py) pairs 22 inverse blocks,
22 forward blocks, 32 carries and four vacant slots on 40 SMs.
There are 20,952 distinct count vectors, 352 sets of active pair
types and ten differences between peak loads. Compare each
placement to itself. During epochs 2 through 126 every placement
has at least one paired column and \(2I>F+C>2C\) even at the
original carry cost. Thus reducing C can help only on the three
epochs with carry and a single column direction.

The exact upper saving in summed peak load is 1,956 on 128
count vectors. They have neither a paired forward and inverse
nor two forward blocks together. A pair of inverse blocks
is then required, along with forward blocks sharing with carry.
The changes at startup, first carry, steady state, final two
carry epochs and drain sum to \(14+14+125\cdot14+2\cdot89+0\).
At the first carry, two inverse blocks still cost more than
the next pair even if each carry block incurs an extra warp for
initialization. Checking both extremes of that allowance on
both arms gives the same maximum.

Let H be the sum over epochs of the largest assigned SM load
in units of a 512-lane block. For an interval of n steps use
\[
 T(H)=(n-1)(40\cdot512 H + 11\cdot2^{17}\cdot2382)
       + 8{,}033{,}501{,}696.
\]
The ordinary exit step saves \(7\cdot11\cdot2^{17}+
44\cdot8257\cdot256\) in either geometry. On the split layout
the [per-epoch expression](gfn_ring_split.md#what-the-load-model-predicts)
gives \(H=234626.5\) before weighting and 223217 after.
Price either startup at zero to one full additional warp on
the SM with carry.

| Same-layout effect of weighted arithmetic | Mixed | Plain |
| --- | ---: | ---: |
| Original, maximum at fixed placement | .4533192% | .4533337% |
| Original, allowing different placements | 1.7776156% | 1.7776070% |
| Split, low | 2.8244031% | 2.8243741% |
| Split, high | 2.8465901% | 2.8465607% |

Even allowing two full old startup warps off the critical
path and normalizing by n ordinary exits, the fixed-placement
upper bound is .523680%. The same normalization on split
gives 2.896750% to 2.919887%. The split uses one block per
SM, avoiding the placement ambiguity. A second pairing
enumeration checked all 130 epochs individually and reproduced
the count vectors, extrema and costs. Main check .11 M4 CPU /
.19 elapsed seconds and 45,318,144 bytes peak. Independent
calculations .09 CPU / .12 elapsed and 16,121,856 bytes peak.
These models omit cache behavior, issue rates, native register
effects and synchronization latency. Neither normalization
supplies a measured saving.

In a retrospective check, apply this load model to the
already measured split-only trial. Both arms use the same
strict exit. The model gives 6.842055–8.092347% mixed and
6.841935–8.092207% plain. The shift-one T4 measured 2.305791%
and 1.114414%, respectively. Even the low end materially
overpredicts the earlier device benefit. Use the placement
calculation to pick the layout and require direct combined
timings for the cost calculation.

Keep this ordinary layout as a local control. Prioritize a
direct combined split and weighted comparison against the
original at unchanged work. The following commands reproduce
the placement check and identify the optional ordinary trial.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_placement.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_interval_t4.py --point one --run
~~~

## Combined trial before allocation

The [combined driver](gfn_floor_split_t4.py) uses the original
76-block engine as the reference. Its other arm has 40 blocks
of 1,024 threads with the split columns, weighted inverse and
one-word carry together. It must occupy one block per SM with
65,536 dynamic shared bytes, zero static shared bytes, at most
64 registers and zero local, stack or spill traffic for each
multiplier. Check the 17 static kernels and both dynamic
resource records. Use the same complete timing, verification,
replication and price requirements stated above. This compares
the whole change against the reference. A direct attribution
of time to the carry alone would require another comparison.

Each combined bundle contains 65 files. Sorted map hashes follow.

* One e60f3ce904bd1f8ec1e1ad16ef3ccf8c491b6534e70bca85728e5de7769773cc
* Four 899a8eddd9c1cc281604a4c56eecfcc52463438ef60ee541c5da9843bd31f55c

Independent reconstruction matched both packaged transform
namespaces, the original kernel, the weighted split header,
the two interior headers and the strict exits. The [numeric
replay](gfn_floor_split_check.py) shuffles the block order in
each of 130 epochs. It tests both bases and multipliers one
and three, with the same eleven-field images, held last tile,
edge banks, negative wrap and active narrow lanes as the trial.
The dense reference computes the carry in natural index order.
All **92,274,688** words after the next forward columns matched
bit for bit under undefined-behavior trapping. The strict path
chose different quotients at 1 and 13 positions on shift one
and 3 and 8 on shift four. Each difference \(\delta_i\) was
one in magnitude and the emission change equaled
\(-C\delta_i+\delta_{i-1}\) in each field, with the signed
predecessor at zero. These changes cancel on evaluation modulo
\(C^n+1\). All 44 reversed wrap signs were detected. M4 costs
were 9.49 CPU / 10.00 elapsed seconds and 9.26 CPU / 9.68 elapsed
seconds with peak RSS 288,145,408 bytes. The independent source
check used .93 CPU / .94 elapsed seconds.

The combined preflight passed both complete CUDA units, all six
host validator builds, the isolated worker imports, both
3,197-bit exponent comparisons and the 96 tagged visits with
99,872 scored dispatches. Both multipliers have 3,842 virtual
instructions in the split body, three occurrences of each
counted barrier, a warp barrier and the grid stub. The preflight
used 25.91 M4 CPU / 27.44 elapsed seconds, peak RSS 256,802,816
bytes. Rerunning the ordinary dispatch after extending the test
used 1.93 CPU / 2.34 elapsed seconds. The split-only model
control used .11 CPU / .12 elapsed seconds.

The extended reader checked four synthetic transcripts. It
rejected 155 changed reports per ordinary shape and 167 per
split shape, four altered source maps and eight missing or
duplicate allocation identities. This included changes to
each split resource field, swapped readers, absent or duplicate
compiler symbols and bad stack, spill or shared memory counts.
M4 3.33 CPU / 3.41 elapsed seconds, peak RSS 84,197,376 bytes.
Native synchronization, allocation and timing are still open.

Reproduce the local checks with

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_interval_preflight.py --split
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_split_check.py
~~~

Use the following free trial for a first combined timing.
Pass the attempt ID to gfn_floor_interval_replay.py with
the flag --split. After a qualifying result and confirmed
release, repeat at point four and include its ID after
--replication. The separate [split-only trial](gfn_ring_interval.md#replication-on-shift-four)
has the first qualifying timing on record and awaits its own
shift-four allocation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_floor_split_t4.py --point one --run
~~~
