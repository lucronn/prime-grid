# What does a local handoff cost inside the connected worker?

## Protocol · December 24, 2026

The [26-code prototype](gfn_family_peer.md) has no critical
work gain under the previous fixed instruction costs. Test
whether removing grid synchronization could pay after charging
the actual new paths in a connected worker. The prior virtual
compiler represented a grid synchronization by a block barrier.

* Recreate the full [confirmed B](gfn_family_column_middle.md)
  comparison on the public 484 composite. Preserve the baseline
  and its middle transform. Replace N by a peer arm P using B's
  middle transform, the peer handoff and 40 progress words
  beyond the last scratch word. Preserve the warm-up, ordinary
  comparison, endpoint checks, reversed visits, both parity
  planes, exposure of cold and live results, separate launch
  modules and cooperative occupancy gates. Use the unused
  first table slot in the column module.
* Replay the linked host paths on a complete public mixed span.
  Inspect each cooperative launch argument and table. Reject
  overlapping, short, unaligned or stale scratch, a rejected
  cooperative launch and insufficient occupancy in the simulator
  where observable. Keep the resource check on the real worker.
* Compile the whole worker for SM75 with the native NVIDIA
  toolkit and actual cooperative groups. Require both P kernels
  to stay within 64 registers with no spills, local memory
  or static shared allocation. Check the release, acquisition,
  reset, synchronization, dispatch and unchanged B body from
  the resulting binary. Compare two disassemblers and the ELF
  contents. If a gate fails, record the cause and test a bounded
  repair. Keep only a version meeting the gates for timing.
* Charge at least one successful peer and grid poll where
  required. Analyze scheduling costs including bootstrapping,
  the one-time grid reset, stalled blocks and the 1,583 internal
  launches of a full 1,584-step interval. Compare instruction
  visits, encoded scheduling intervals and wait sites where
  recoverable. Find the sensitivity to additional polls. Give
  elapsed credit only for a matched, independently replicated
  device result. The net 1% target at fixed fees is 57.467 µs
  per internal launch.
* One low-priority M4 thread or disposable one-core, 1 GiB
  compiler guest. No new labels, GPU time or cloud compute
  in this offline study.

## Second comparison before compiling an alternate wait

The first native peer build used 60 registers. A successful
or failed acquire load reached one CCTL.IVALL cache invalidation
site. The one-hit estimate removed 1,561,482 warp instructions
per launch. About 28 additional passes per polling warp would
exhaust that instruction margin with immediate baseline arrivals.

Try a relaxed GPU-scope polling load followed on success by one
GPU-scope acquire-release fence. The [PTX memory model](https://docs.nvidia.com/cuda/parallel-thread-execution/#memory-consistency-model)
allows an acquire pattern consisting of a strong read followed
by a fence with the requisite scope. Check the actual emitted
path. Compare the one-hit and retry charges including fence,
cache invalidation and warp divergence. Reject a placement
that drops a required acquire or orders a consumer before
its producer. Keep both kernels if the new one trades extra
success costs for fewer retry costs. Require a real device
comparison for either choice.

## Connected results

The [worker generator](gfn_family_peer_link.py) regenerated
the archived 41-source comparison and decoded every packed
entry against the independent schedule before compiling. B
keeps the staged grid pipeline in slot one. P takes slot zero.
The two share the B middle, input and output transforms and
final carry. K is the older middle used as an additional check.

Each host recorder saw 2,098,476 launches, 662 calls and 662
state transitions over a 1,048,576-step mixed span at width
1,584. P rejected 19 damaged configurations including inadequate
occupancy, invalid ranges, overlap and launch failure. The
additional allocation consists of 40 aligned words at the end
of the work area. The host poisons them once. Each launch
clears them before one cooperative grid reset. The recorder
checks the pointer and control flow. Visibility of a fresh
value after stale data requires a real execution.

The [native audit](gfn_family_peer_native.py) reconciled all
29 functions of each executable with two disassemblers and
the ELF text. The four timed pipeline entries per build used
60 registers, three barriers, zero stack, spill, local and
static shared bytes. Launch still requires one cooperative
block of 1,024 threads with 65,536 dynamic shared bytes on
each of 40 SMs. Both builds retained the original B text for
both multipliers and the middle. Table size was 48,640 bytes.

| SHA-256 | Digest |
| --- | --- |
| 42 worker sources, acquire | `6b1552b79b594416e8154082c62dff31a34dd4748365e1a5fb928305ac53b6a0` |
| 42 worker sources, fenced | `7ab85913dd9d3d11873e98ad3fc906a34101dd67071eab452a05e3a9fa97fd1c` |
| Packed plus staged table | `63ec6c2bfa8130c1543ed7488963fe015c05bc9bf3ff063f9bde29568afb8746` |

### First arrival model

One row covers the two exterior transforms, a final carry,
1,584 middle transforms and 1,583 internal pipeline calls.
Count predicated sites on visited warp paths. Spacing sums
the encoded stall fields. Wait counts sites with a nonzero
dependency mask. These quantities have different units from
elapsed time.

| Path | Warp instruction visits | Spacing | Wait sites |
| --- | ---: | ---: | ---: |
| B | 230,414,886,974 | 489,359,784,594 | 13,218,040,491 |
| P acquire | 227,943,060,968 | 479,970,541,443 | 12,983,227,769 |
| P fenced | 227,992,078,563 | 480,117,594,228 | 12,993,031,288 |

The first P path saves 1,561,482 visits per internal launch.
Independently subtract the grid overhead
$141(16·1280+34·40)$, then add the reset
$19·1280+34·40$ and the local work
$141(6·1280+22·120)+6·6193$. This reproduces the
path count. Across the interval the decreases are 1.072772%,
1.918679% and 1.776456% respectively. The fenced path gives
1.051498%, 1.888629% and 1.702289%.

The packed rows imply 4,449 releases and 135,301 requested
lanes in 6,193 polling warps per launch. The baseline visits
5,640 grid poll warps. P has 40 grid polls in the reset.
The direct acquire executes CCTL.IVALL in the polling loop.
The fenced image converges through BSYNC before MEMBAR.ALL.GPU,
ERRBAR and CCTL.IVALL. Each success costs five extra visits,
15 spacing units and one extra wait site there. Each failed
probe avoids the cache invalidation.

| Extra warp pass | Visits | Spacing | Wait sites |
| --- | ---: | ---: | ---: |
| Acquire | 9 | 40 | 1 |
| Fenced | 8 | 40 | 1 |
| Further reconvergence detour | 6 | 26 | 0 |

At five additional probes per polling warp the two visit
counts tie. With immediate grid arrivals and no further
detours the direct P savings vanish at mean extra passes
28.015178, 23.943553 and 23.951881 for the three columns.
The fenced thresholds are 30.892076, 23.568553 and 22.951881.
Divergent subwarps, cache effects, release latency and stalls
can change the outcome. The [critical path](gfn_family_peer.md)
also retains equal arithmetic cost under the earlier weights.

### Reproduction and cost

Use the [prior host environment](gfn_family_peer.md#reproduction).
Stage to fresh directories, transfer each to a Linux CUDA
compiler environment and copy back the directories with all
outputs. Run each command separately. Use the [existing build
helper](gfn_discovery_byte_nvcc.py) with CUDA_ROOT set to the
toolkit directory and LIBRARY_PATH including its library
directory. The guest used g++-13 13.3.0, libgmp-dev, NVCC
13.0.88 and cuobjdump and nvdisasm 13.0.85.

~~~sh
nice -n 19 python -B gfn_family_peer_link.py --stage worker
nice -n 19 python -B gfn_family_peer_link.py --fenced --stage fenced
python3 -B -c 'from gfn_discovery_byte_nvcc import build, Path; import os; build(Path("worker"), Path(os.environ["CUDA_ROOT"]))'
python3 -B -c 'from gfn_discovery_byte_nvcc import build, Path; import os; build(Path("fenced"), Path(os.environ["CUDA_ROOT"]))'
nice -n 19 python -B gfn_family_peer_native.py worker fenced
~~~

| Check | CPU seconds | Wall seconds | Peak resident |
| --- | ---: | ---: | ---: |
| Acquire host | 5.55 | 6.52 | 184,598,528 bytes |
| Fenced host | 5.23 | 6.08 | 184,582,144 bytes |
| Acquire native build | 7.74 | 8.04 | 409,816 KiB |
| Fenced native build | 7.70 | 7.89 | 409,884 KiB |
| Both image audits | 3.59 | 3.65 | 227,655,680 bytes |

One low-priority M4 thread or one-core 1 GiB compiler guest.
Setup, transfers, pilots and repeats extra. No candidate outcomes
or cloud compute in the offline study. Keep 93,490.705158
conditional T4-years at .500089126765061 modeled delivery.
The next test is a physical comparison of P against B using
identical arithmetic, endpoints and fees.
