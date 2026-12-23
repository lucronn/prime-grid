# Packed columns and named barriers in the edge variant

## Result · December 21, 2026

The [CPU harness](gfn_skip_scale_edge_columns.cpp) reproduced
**3,244,032 signed words bit for bit** against the existing
full-pitch column operation. It exercised the emitted
[edge pipeline](gfn_skip_scale_edge.py) at both timing radices
and the common unscaled control. Damaging the exchange partner
changed all 196,608 tested words. The [source and binary checks](gfn_skip_scale_edge_columns.py)
also passed on all eight cooperative entries, including both
multipliers. These checks cover the column and launch geometry.
Device synchronization and elapsed time remain unmeasured.

## Functional comparison

Read the exact generated sources and extract the virtual lane
map, port selector, column slots and the whole packed column
function. Run one C++20 coroutine per simulated physical thread.
Replace each named column barrier with a group suspension and
each exchange with a snapshot of all senders followed by the
host exchange using the XOR-16 partner. Keep the original
address calculations, twiddles, signed butterflies and shared
store and load expressions. Count each scratch write and read
by address and require one writer before the suspension and
one reader afterward. The compiler's undefined-behavior checks
were enabled.

The oracle uses the [wide scalar replay](gfn_skip_wings.py)
and its independent full-pitch transpose. Its only loop
shortening is to process the first 32 columns of all 512 rows.
For each field and width, use 512-thread groups covering 16
columns apiece or 256-thread groups covering eight columns.
Compare forward, regular inverse and held inverse passes. The
held pass aliases input and output. Include narrow regular
inverse as an extra test even though it is idle in this grid.
Use seeded signed inputs of magnitude at most q for the forward
case and \(\lfloor q/4\rfloor\) for the inverse cases.

There are \(11\cdot2\cdot3\cdot512\cdot32=1,081,344\)
comparisons per distinct transform. Both control source
variants have identical transform and port code. The scaled
variants differ at shifts one and four. The negative control
uses XOR 8 instead of 16 in the fifth field for forward and
held inverse at both widths, giving 65,536 damaged words per
distinct transform.

The narrow map is a bijection onto virtual lanes with bit
three clear. It commutes with flipping bit four, so physical
XOR-16 reaches exactly the partner used by the wide operation.
The four possible offsets are multiples of eight, preserving
the low degree used for the scaled roots. The harness verifies
the device and host exchange register lists and the 24 inline
XOR-16 shuffles per native cooperative function.

## Grid and data lifetime

The replay ran the actual port function for every active
column group over 130 epochs. The two unsigned minima in the
source preserve the input ID and lane since their other operand
is \(1024+\mathrm{epoch}\). All 40 block IDs and 1,024 physical
thread IDs are smaller than that value.

| Blocks | Lower 512 threads | Upper threads |
| --- | --- | --- |
| 0–21 | Regular inverse on fields 0–10 | 512 carry threads |
| 22–31 | Forward on fields 6–10 | 512 carry threads |
| 32–39 | Forward on fields 0–3 | 256 forward on fields 4–5, 256 idle |

The regular inverse handles tile t at epoch t for 0 through
126. The forward groups first perform the held inverse for
tile 127 at epoch zero. Carry for t runs at epoch \(t+1\)
and the forward pass at \(t+2\). Every pair of adjacent epochs
has a cooperative grid synchronization. Each block reaches all
129 grid synchronizations, including its idle warps. The final
epoch is 129.

The 5,116 full pieces and 1,032 narrow pieces cover
\(2\cdot128\cdot11\cdot32=90,112\) field, tile and column
actions, each once. The replay checks the source and destination
pointer offsets, flags and fields. The regular inverse, carry
and forward access disjoint slots \(e,e-1,e-2\bmod3\)
when active in epoch e. The held inverse reads and writes
its own wide tile. Its carry reads that held image at epoch
128 and publishes the corresponding scratch slot before the
last forward consumes it.

## Launch and resource audit

The compiled function requires a cooperative launch of **40
blocks of 1,024 threads, with 65,536 dynamic shared bytes
per block**. Both multiplier functions need the matching
dynamic shared-memory opt-in. The earlier [split launch](gfn_ring_campaign_t4.py)
shows the CUDA attribute and occupancy checks for this shape.
The control and scaled cubins each report 64 registers per
thread, four barriers, zero static shared bytes, zero local
or stack bytes and zero spills. One block consumes 65,536
registers and two 32 KiB storage regions, giving one theoretical
resident block per T4 SM and 40 blocks on a 40-SM T4.

| Barrier | Purpose | Participants per active block |
| --- | --- | ---: |
| 0 | Cooperative grid synchronization, CTA rendezvous | 1,024 |
| 1 | Full lower column transpose | 512 |
| 2 | Publish the carry initialization to the upper half | 512 |
| 3 | Narrow upper column transpose | 256 |

Storage slot zero belongs to the lower full column. Slot
one holds either carry or the narrow column, with distinct
block IDs for those two roles. Upper narrow participation is
physical threads 512 through 767. The remaining eight warps
stay out of the narrow named barrier. The carry initialization
has all sixteen upper warps participate after the first warp
publishes its initial edges. In later epochs lane 31 accesses
its own edge. The staged control and scaled carry structures
occupy 25,536 and 12,736 bytes respectively within their
32 KiB slot.

Both disassemblies agreed. The replay matched the instruction
words to their cubins and checked all three full/narrow dispatch
pairs in each function. Each full or narrow arm selects the
correct immediate participant count. Each alternate path passes
the same count in a register to its named barrier helper.

## Reproduction

Use a directory with the four compiled edge builds
control_one, control_four, packed_one and packed_four.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_scale_edge_columns.py /tmp/gfn-front.h3g7pqfm/edgebuilt
~~~

The single-thread M4 replay including compilation took 5.89 CPU
and 7.15 elapsed seconds with 184,467,456 bytes peak RSS.
The final source and binary assertions were also replayed
separately at 0.92 CPU and 0.93 elapsed seconds. Exploratory
inspection is additional. No VM or GPU requests were made.
