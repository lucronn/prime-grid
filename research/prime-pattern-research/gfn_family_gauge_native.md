# Native comparison of the one-root middle

## Protocol before building · December 23, 2026

Start from the [signed-range repair](gfn_family_gauge.md) with
98 reflected exchanges and the −2 stripe. Compare the exact
shared_both middle B against the new gauge variant at d = 484
and 538, using the pinned parity launchers, CUDA 13.0.88 and
sm_75. Change only the transform header. Regenerate the sources
from their archives, check B's original binary digests and
compare all seven other kernels by instruction encodings.

Exercise the generated C++ expressions against B on all 64
permitted fields with undefined behavior instrumentation.
Require congruence on dense inputs in all 512 physical blocks,
including the affected subtrees, and on sparse and boundary
data at least once per field. Count differences of signed
representatives separately. Suppressing the final rotation or
corrupting an inverse multiplier must break the replay in each
field. Check the selector and exchange counts. The earlier
range proof and direct polynomial squares are independent
checks of the construction.

Require agreement between both disassemblers, no stack,
spills or local memory, at least three resident 256-thread
blocks, two block barriers and 17,408 shared bytes. Count
middle warp visits through EXIT, encoded scheduling spacing,
wait sites, root load widths, logical bytes and requested
32-byte sectors before caching. Inspect any deviation from
the predicted 40–41 sectors against B's 42, including load
splitting or duplication. Inspect both builds for control flow.

Retire this lowering before device timing if it fails correctness
or residency, loses its sector advantage without reducing issue
work, or increases all three instruction measures. Otherwise
estimate the break-even cost per sector saved before deciding
on additional work. Static quantities carry no elapsed time
credit. Use one low-priority CPU thread and a temporary single-core
compiler guest. Keep full-size tests, reserved outcomes, GPU
time and Colab expenditure at zero.

## Result

**Retire this implementation before GPU timing.** It removes
one 32-byte root request per warp. Both native builds require
32 additional instructions, 15 more units of encoded spacing
and 11 additional wait sites. The aggregate program also loses
on all three static measures. The conditional discovery estimate
stays at 93,490.705158 T4-years for .500089126765061 modeled
delivery. These counts do not establish a timing difference.

### Implementation and host check

The [root initializer](gfn_family_gauge_bank.py) regenerates the
98 exchanges from the integer range calculation. It negates
each selected d14 root, swaps its descendants and packs the
d13–16 roots into twelve planes. One plane occupies the space
before the existing small tables. The two remaining d17 planes
contain the ordinary quotient and wrapping low limb.

The [generated code](gfn_family_gauge_native.py) uses the same
terminal root in the forward split, both signed wraps and the
high inverse product. Reversing the d16 differences in two
groups absorbs reflected signs at d15. Corrections at rows
0, 5 and 7 precede the final transpose. The reader restores
the row order inside the existing padded scratch space.

The [instrumented replay](gfn_family_gauge_host.cpp) checked
32,768 dense blocks and 128 sparse or boundary cases at 4,096
words each. All **134,742,016 residues** matched B. Of these,
370,720 used a different signed representative. All 64 fields
passed the two fault controls. Skipping the final row change
gave 196,608 wrong residues across those controls. A damaged
inverse root gave 131,072. The test covers middle arithmetic
with simulated barriers. A full carry and restart trajectory
would require separate verification.

### Compiled sm_75 code

The [native audit](gfn_family_gauge_sass.py) compares the
executed straight-line paths through EXIT, checks scheduler
fields against the cubin and counts every global load. Both
disassemblers agreed. The seven other kernel encodings matched
between arms in each plan. Each arm's middle encoding was
identical at 484 and 538. Both arms use 80 registers per
thread, 17,408 shared bytes per block, two block barriers and
zero stack, local or spill bytes. The resource bounds permit
three resident blocks of 256 threads.

| Middle, per warp except where stated | B | One root |
| --- | ---: | ---: |
| Instructions through EXIT | 1,286 | 1,318 |
| Encoded issue spacing | 2,746 | 2,761 |
| Wait sites | 55 | 66 |
| Work image loads | 16 | 16 |
| Root loads of width 4 / 8 / 16 bytes | 4 / 5 / 24 | 5 / 2 / 28 |
| Total root load sites | 33 | 35 |
| Logical root bytes per lane | 440 | 484 |
| Deep planes | 3 | 2 |
| Requested root sectors before caches | 42 | 41 |

The first audit rejected the unit load because it expected
a single 64-bit read. The new binary issues two 32-bit reads
at offsets 0x22234 and 0x22230. The final checker requires
both offsets in the new arm and a single 64-bit load in B.
The d13 pair is reused. All three correction products compile
to nine predicated multiply-add sites. Uniform loads and two
adjacent aligned half-warp records use one sector per site,
and each aligned deep load uses four. Thus 35 + 3 × 2 gives
41. One fewer sector on each of 45,056 warps saves 1.375 MiB
of requests per square before caches. Even this reduction
depends on counting instruction-level requests, since the
split loads share an address sector.

The [connected static model](gfn_discovery_parity_work.py)
charges the same exterior and cooperative boundary for
both programs. The table gives percentage **increases** in
work, identical for both parameter plans.

| Squares | Boundary model | Visits | Spacing | Wait sites |
| ---: | --- | ---: | ---: | ---: |
| 1,537 | Sum | 1.016014% | 0.216735% | 6.770391% |
| 1,537 | Peak | 0.951959% | 0.206236% | 6.427413% |
| 1,584 | Sum | 1.016014% | 0.216734% | 6.770374% |
| 1,584 | Peak | 0.951957% | 0.206236% | 6.427392% |

A future proposal needs a cheaper way to restore the stripe
order or a different way to remove products. Saving a second
sector by packing the unit would leave the extra arithmetic.

## Reproduction

Use the [run13 environment](prime_thirteen_survival.md#reproduction)
with `--with google-colab-cli==0.8.1` added to the offline
uv arguments to import archived launchers. Call this variant
`run_native`. No Colab connection is required.

~~~sh
trial_dir=$(mktemp -d /tmp/prime-gauge.XXXXXXXX)
run_native gfn_family_gauge_native.py host "$trial_dir/host"
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -O2 -fsanitize=undefined -fno-sanitize-recover=all -Wall -Wextra -I"$trial_dir/host" gfn_family_gauge_host.cpp -o "$trial_dir/replay"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/replay" --all
run_native gfn_family_gauge_native.py stage "$trial_dir/staged"
~~~

Use the [pinned Linux ARM64 toolkit](gfn_direct_sass.md#reproduction)
with g++-13 13.3.0 and all seven verified archives. Place the
toolkit in /var/tmp/gfn-cuda with lib64 linked to lib. Transfer
the staged directory, gfn_direct_sass.py and
gfn_discovery_parity_native.py to the guest's /var/tmp.
From that directory run the following.

~~~sh
env LIBRARY_PATH=/var/tmp/gfn-cuda/lib nice -n 19 python3 -B -u - <<'PY'
from pathlib import Path
import gfn_discovery_parity_native as native
for path in sorted(Path("staged").iterdir()):
    native.build(path.resolve(), Path("/var/tmp/gfn-cuda"), arms=("parity",))
PY
~~~

Copy the resulting staged directory back as `$trial_dir/built`
and run `run_native gfn_family_gauge_native.py audit "$trial_dir/built"`.
The audit regenerates sources and checks the normalized cubin
digests for all four linked programs. The new middle instruction
SHA256 including its control words and alignment padding is
`ca1abb953194bb084488a2f38a664ad8318b8b68c822266976f11d4e96ac6bc3`.

| Final low-priority M4 runs | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Header generation | 1.40 | 1.92 | 96,370,688 |
| Clang build | 1.81 | 2.40 | 182,796,288 |
| All-block replay | 5.67 | 5.99 | 22,659,072 |
| Parity source staging | 1.19 | 1.28 | 100,515,840 |
| Final native audit | 1.41 | 1.42 | 103,153,664 |

The first partial host replay used another 0.60 CPU seconds.
The four builds together used 20.015092 compiler child CPU
seconds in a one-core, 1 GiB Debian 13 guest, with a maximum
of 353,284 KiB resident. Setup, transfers, preliminary audits
and inspections are additional. The guest was stopped and
removed. Zero device time, Colab units or new candidate tests.
