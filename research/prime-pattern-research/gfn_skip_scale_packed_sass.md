# Native memory cost of the 40-block column split

The [original packed generator](gfn_skip_scale_packed.py) fails the
resource gate for both arithmetic engines on both radices. The
[precompile estimate](gfn_skip_scale_balance.md) identified a promising
placement using 512-thread prices. The full 1,024-thread builds spill
values to local memory, including addresses reused in each epoch.

## Registers and local traffic

Each compiled cooperative kernel uses 64 registers, four barriers,
zero static shared memory and a required 65,536 dynamic bytes. Both
multipliers give the following compiler reports, in bytes. The ports
comparisons are from separate shift-one builds. The plain ports case
uses the address descriptor alone. The rematerialized case also
recomputes the column block and thread identifiers inside the loop.

| Implementation | Stack | Spill stores | Spill loads |
| --- | ---: | ---: | ---: |
| Packed control | 96 | 92 | 120 |
| Packed scaled | 104 | 112 | 140 |
| Plain ports control | 56 | 52 | 52 |
| Plain ports scaled | 72 | 72 | 72 |
| Rematerialized control | 8 | 4 | 4 |
| Rematerialized scaled | 8 | 16 | 8 |

For the original packed control, the prologue writes 23 words per
thread. Regular inverse and forward warps reload 19 and 12 words
per thread respectively. Scaled writes 26 words in the prologue,
reloads 21 and 14 in each column direction and spends another
load and store per carry step. In the scaled single-square kernel,
the edge at stack byte offset 12 is initialized at instruction 145,
updated at 2559 and accessed in the carry body at 2744 and 2858.
Instruction indices count 16-byte words from function entry.

The [native replay](gfn_skip_scale_packed_sass.py) obtains 1,396,192
load and 29,440 store warp visits per internal square in the control.
Scaled uses 1,643,360 load and 99,328 store visits. At 32 lanes times
four bytes per issued warp the totals are **174.027344 and 212.730469
MiB**. This counts requested local bytes, with cache behavior and
physical transactions still unknown.

The [ports variant](gfn_skip_scale_ports.py) uses the earlier
[split-column descriptors](gfn_ring_split.cuh) and the same addresses.
The unsigned minimum of each launch index and epoch plus 1,024 is
the index itself for this grid. Materializing the minima within the
column branch avoids keeping most address inputs alive across epochs.
For the remaining shift-one control spill, instruction 12 stores
the startup warp index and instruction 2644 reloads it just before
the edge load from shared memory. The scaled case has the same pair
at 12 and 2458. Its persistent edge at offset zero also uses
instructions 3, 2460, 2642 and 2756. Moving this edge into the
existing per-warp shared slot lets lane 31 read and publish its own
edge over successive grid synchronizations.

## Original packed issue counts

The replay compares the seven generated sources in each directory,
the two disassemblies, binary instruction bytes and compiler reports.
For each internal launch charge the entire straight-line prologue
once, then the role decision through the converged join for each
epoch. Omit common grid synchronization, polling and iteration
controls. Dispatch distinguishes all 22 regular inverses, ten T
forwards and eight full plus eight narrow S forwards. Each role
uses the actual branch decisions for the held tile, inactive epochs,
narrow barriers, field group and initial warp. The first carry
warp traverses both odd and even work and takes the converged helpers.
For each subsequent carry or column use either converged execution
or all slow helper paths with their actual calls and returns.
In one control helper the compiler explicitly copies the return
address from R19 to R18 before clearing R19. Check this copy before
following the return. Keep all instruction visits.

For the SM model charge 40 times the largest sum of issued sites
in each epoch. Both models then add the ordinary middle once.
The ordinary last-bit boundary remains separate. The following
numbers diagnose the rejected builds.

| Engine | Direct aggregate | Direct SM peak | Helper aggregate | Helper SM peak | Ordinary exit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Control ×1 | 172,953,408 | 180,453,592 | 181,563,616 | 188,730,392 | 163,641,204 |
| Control ×3 | 173,150,112 | 180,699,472 | 181,760,320 | 188,976,272 | 163,839,372 |
| Scaled ×1 or ×3 | 170,142,592 | 174,479,816 | 178,732,320 | 182,756,936 | 158,038,725 |

Compared with the earlier packing estimate, the direct SM peak
for scaled rises from 167,915,576 to 174,479,816. The instruction
count charges a local load as one instruction. Its latency and
traffic can dominate that difference. No elapsed credit applies.

## Reproduction

Use the environment of the [native scale check](gfn_skip_scale_native.md#reproduction-and-resources).
The original packed replay takes the directory with control_one,
control_four, packed_one and packed_four. Its binary digest in that
order, each square then exit, is
6205b28df910edb2f1fe0bab9618ee7f4247fc998b83b291eeb1c45c180cede3.
The ports resource rows above use the separate compiler reports
from plain_control_one, plain_packed_one, ports_control_one and
ports_packed_one.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 --with python-flint==0.9.0 \
  --with numpy==2.5.5 --with google-colab-cli==0.8.1 \
  python -B -u gfn_skip_scale_packed_sass.py /tmp/gfn-front.h3g7pqfm/built
~~~

The successful full replay took 1.09 M4 CPU and 1.12 elapsed
seconds, peak RSS 86,704,128 bytes. Initial helper inspection and
checks of the ports variant are separate.
