# Running the two sides of the fourth-power screen together

## Protocol before compiling or timing · December 23, 2026

The [grouped ladders](gfn_family_four_roots.md) recover 77
inverse seeds in three phases before either axis starts.
The forward graph only uses the original 82 seeds and the
common multiplier. Run those three phases alongside its three
product phases, build the right side of the lookup first, then
probe with the left. Retain the same 2,675 × 2,675 pairs and
exactly the same confirmations, including false probes.
The initial dependency census counted nine right and ten left
conversions of final-level outputs and 24 and 14 conversions
of operands still needed in the final product phase.

* Keep the 96 ladders and 1,872 products. Delay 15 independent
  right products from phase two and 16 left products from
  phase one to the final phase on their side. Target 59
  warp product rounds, the scalar ceiling rounded up.
  Co-schedule each conversion of a new output with its producer
  in the same lane. Remap transforms to avoid concurrent reads
  of overwritten data. Target eight block barriers, at most 32
  KiB shared memory and zero explicit local allocation at
  256, 320, and 384 threads. Check packed reads, writes and
  all terminal identities independently of timing.
* Use the unused link storage during recovery. Keep one extra
  bit per inserted right key to preserve the original probe
  condition under transposition. Test wrapped tags, damaged
  chains, planted hits, zero capacity, invalid phase plans,
  the frozen direct key and hit checks and the entire original
  replay hash. Use the existing true census only through 40
  bits. Use the synthetic multiplier on subsequent windows.
* Time complete serialized screens against the grouped version
  in the archived mirrored order for panels 8 through 11.
  Require lower CPU and elapsed time on both panel pairs to
  claim a host benefit. Check emitted PTX and report the
  limits of the static counts. Compare with the
  [marginal price of screening](gfn_family_four_marginal.md).
  No T4 price credit without device timing and a matched
  delivery comparison. Use one low-priority local thread.

## The schedule fits but the host comparison lost

The [new kernel](gfn_family_four_overlap.cuh) has **eight**
block barriers and 59 occupied product warps per position.
The [grouped implementation](gfn_family_four_roots.md) has 13
and 64 respectively. The arithmetic still uses 1,956 seed
squares and 1,872 products after setup. The serialized host
test took **1.59% more CPU time** on the final run. A device
would need to save enough waiting time to pay for the extra
work and storage in the new lookup.

### Dependencies and memory

The right-hand product graph starts from the original forward
powers and one scale. The left-hand graph needs 77 inverse powers.
The special inverse for two is ready immediately. Compute the
remaining 76 while generating the right side. There are three
product levels on each side. Moving only terminal results gives
the following numbers of products.

| Schedule | Recovery | Right | Left | Products | Sum of ceilings per 32 lanes |
| --- | --- | --- | --- | ---: | ---: |
| Grouped | 50, 74, 76 | 196, 613, 33 | 592, 223, 15 | 1,872 | 64 |
| Overlapped | Included in right | 246, 672, 124 | 576, 223, 31 | 1,872 | 59 |

The lower bound $\lceil1872/32\rceil=59$ concerns product
instructions only. Each instruction has two 11-bit input
slots and a 10-bit destination, with 160 added to the
destination for levels one and two. The first 124 scratch
values occupy 372 link words. All scratch reads end before
any insertion. After the right keys are inserted only the
77 inverse powers need to survive in the product cache.

The final 124 or 31 products fit in one pass at each block
width. Assign the nine right and ten left immediate conversions
to the threads that produced them. No thread may overwrite
a slot another thread is still reading. The first audit of the
right side missed seeds 73 through 76, which the recovery of the
last quartet still needs. Joining both lists before assigning
conversions required **28** right relocations and **14** left.
The [packer](gfn_family_four_overlap.py) checks the terminal
products as exact rational monomials with a separate count for
the scale. All 5,350 identities and every inverse seed passed.

One block barrier follows seed generation. Each side requires
two barriers between product levels and one after conversions.
One further barrier follows insertion. On the synthetic multiplier
the first two threads synchronize before thread zero combines
their scale factors. On the census only its own factor is used.
The launch requires the exact compiled block shape. The device
code increments the error counter and exits for a mismatched
shape. The [second audit](gfn_family_four_overlap_check.py)
walks the packed stream by thread at 256, 320 and 384 threads.
It rejected a duplicated product, swapped producers on both
sides and each of four early seed overwrites at every width.
The monomial check separately rejected four damaged schedules.
The plan uses 82,708 bytes, including the original seed tables.

### Transposing the probe

Let $A$ be a left tag and $B$ a negated right tag. Arithmetic
on tags is unsigned modulo $2^{32}$. The old lookup rounded
$A$ down to $L=4\lfloor A/4\rfloor$. It checked
$(B-L)\bmod 2^{32}\le12$. The new lookup stores
$S=4\lfloor B/4\rfloor$ and one bit for $B=S$. The distance
$(S-L)\bmod 2^{32}$ is a multiple of four. Adding $B-S$
cannot overflow this distance because the largest possible
multiple is $2^{32}-4$. Thus accept distances 0, 4 and 8,
and accept 12 exactly when the stored bit is set. The
bitmap examines both ends of the cyclic interval. A 12-unit
interval can cross at most one bitmap-cell boundary.

There are 84 flag words. Complete the last ballot with 13
zeros at indices 2,675 through 2,687. Only true columns can
enter a bucket. The device uses 336 extra shared bytes for
the words. The serial check tested 12,800 combinations of
column edges, tag offsets and distances including wraparound,
plus a cycle and a full output buffer of capacity zero. The
warp model checked every flag with each of four low-bit shifts.
The offline Clang frontend emitted the full-mask ballot and
two-lane synchronization in each sm_75 entry with 32,724
shared bytes, eight block barriers, launch bounds requesting
two resident blocks and zero explicit local bytes. The host
path serializes insertion and bypasses the warp instructions.
Native register allocation, spills, actual occupancy, races
on device and GPU speed require physical validation.

### Replay and timing

The complete 27,080,216-byte replay matched the original digest.
The 4,858 census positions gave 1,505,438 confirmed triples
from 1,505,545 probes. These are raw grid hits including
duplicates and previous removals. The 41 synthetic windows
gave 42,023 masked positions, 12,956 passing positions, 219,350
directly checked keys, 8,716 hits and 8,985 probes. Both
the planted 85-bit hit and an altered negative control passed.

~~~text
Plan    f1dd52c388cec99cf0f79bc04231aaaf0f1a722e288ecb5b83e436bd2f3d6c67
Replay  4d7b5817c5df457d6cbf3681a0f511fdc403543f7759052a356bb8afc5d7f5fd
~~~

The [timer](gfn_family_four_roots_time.cpp) compared full
serialized screens on the same single M4 thread in mirrored
order, twice per arm per window after warmup. The 64 windows
had 19,002 passing positions and 438 probes per sweep. The
timer compares positions and counts. The predicate proof
above establishes membership even for false probes.

| Panels | Grouped CPU s | Overlapped CPU s | Grouped elapsed s | Overlapped elapsed s |
| --- | ---: | ---: | ---: | ---: |
| 8 and 9 | .886844 | .900508 | .887355 | .900782 |
| 10 and 11 | .885664 | .900199 | .889416 | .904809 |
| All | 1.772508 | 1.800707 | 1.776771 | 1.805592 |

Two of 64 windows improved on CPU. Elapsed time rose 1.62%.
An earlier run before the extra controls went from 1.803129
to 1.828120 CPU seconds, 1.39% slower, with eight wins.
The final driver used 11.04 CPU and 11.60 elapsed seconds
including compilation and checks, with 171,753,472 peak
resident bytes. Pilots and repeats are additional.

The [2.288936% break-even reduction](gfn_family_four_marginal.md)
for the first deeper cutoff refers to the entire timed late
screen at its current modeled rate. This comparison measures
a change from the grouped implementation on CPU. Neither of
these host ratios provides T4 timing. The direct evaluation
still dominates line-density forecasts at the next public
cutoff in the [line study](gfn_family_four_lines.md).

Use the [archived offline environment](gfn_direct_sass.md#reproduction)
and the local Clang frontend. The run needs no cloud session.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --with google-colab-cli==0.8.1 --python 3.12 python -B gfn_family_four_overlap.py
~~~
