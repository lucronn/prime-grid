# Shared row edge in the 40-block pipeline

## Protocol · December 21, 2026

Replay the generated [shared edge](gfn_skip_scale_edge.py)
carry lanes of both scaled and control layouts. Use the two
staged benchmark bases, multipliers one and three, true unsigned
upper-half thread IDs and the full 32-block carry geometry.
Compare every paired result against dense full-pitch arithmetic.
Check bootstrap and the edge state at each tile, including
rotation of the scratch slots, the held last tile and negative
wrap. Damage the actual shared edge before it is consumed.
Challenge the incoming residue and parity independently.
Use coroutines to require the original collectives and the
correct number of arrivals at the named barrier. Check the
other barrier IDs and dispatch statically. One nice CPU, no
GPU or VM. Exclude device scheduling and timing claims.

## Result · December 21, 2026

The [driver](gfn_skip_scale_edge_rows.py) and
[coroutine replay](gfn_skip_scale_edge_rows.cpp) passed on
both packed and control sources at shifts one and four with
both multipliers. Each run covered all 512 rows and 128 tiles.

| Check | One run | Eight runs |
| --- | ---: | ---: |
| Signed output words matched | 23,068,672 | 184,549,376 |
| Output parity bytes matched | 2,097,152 | 16,777,216 |
| Full incoming or outgoing edge states matched | 66,048 | 528,384 |
| Named barrier participants | 16,384 | 131,072 |
| Deliberately damaged seams distinguished | 768 | 6,144 |

The checks use the actual generated initialize and advance
bodies. Replace CUDA annotations and suspend at each
collective using the [existing lane and shuffle model](gfn_skip_slope_rows.cpp).
The physical ID is an unsigned 32-bit word from 512 to 1023.
IDs 512 through 543 stop at the first warp barrier. The other
480 first stop at the named barrier. Resume the first 32
lanes and require arrivals from all 512 unique IDs before
releasing the barrier. Check the dispatch, epoch grid sync,
upper storage selection and distinct barrier instructions in
the staged sources. The 512-thread column uses barrier 1,
the 256-thread column uses 3 and carry initialization uses 2.

The scalar reference traverses logical digit positions with
the unpaired dots, full-pitch reads and no shared storage.
It starts from the two preceding digits of each row, including
the wrapped positions. The test uses seeded random signed
words within the three-quarter field cap, both signed extrema,
random diagonal bits and 14-bit midpoint draws. These are
arithmetic stress inputs. They need not encode a square.

After bootstrap and after each tile, compare the cached
correction in the scaled arm or slope in the control with the
scalar predecessor. Also compare the five projected words
or eleven quotient words and parity in the alternating slot
\(33w+32(t\bmod2)\) before tile t of warp w. Rotate the
three scratch buffers. Poison the scratch input to the held
tile to exercise the full-pitch read. Alternate warp order
and reverse the column order between the two collectives.

For the first and last warp of every block on tiles 0, 1,
126 and 127, modify a copy of the current state before running
the original lane bodies. Flip bit zero of the cached correction
or bit 29 of the cached slope. Independently flip bit zero of
the incoming residue and the incoming parity. Every modification
produced a mismatch against the dense result. The scaled
correction fault changed eleven words and one parity. Control
residue and parity faults changed exactly one word and one bit,
respectively. The host comparison detects the discrepancies.
Actual GPU synchronization, fault detection and elapsed cost
need separate device tests.

## Reproduction

Run the [generator](gfn_skip_scale_edge.py) on a new temporary
directory using the [offline environment](gfn_skip_divide8_native.md#reproduction),
or pass the existing staged source directory to the host
driver. All 28 source files in this run matched regenerated
files byte for byte.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /opt/homebrew/bin/python3 -B -u \
  gfn_skip_scale_edge_rows.py /tmp/gfn-front.h3g7pqfm/edgebuilt
~~~

The four C++20 builds and replays with Clang undefined-behavior
sanitization used 8.37 CPU seconds, 10.05 elapsed seconds and
149,159,936 bytes peak RSS on one low-priority M4 thread. The
separate regeneration check used .85 CPU / .87 elapsed seconds
and 74,973,184 bytes peak. No GPU or VM was used.

| Source set | Seven-file fingerprint |
| --- | --- |
| packed_one | ef579262a23bf6953b0262a8a218deb4b66732a58d78f11e4002b5054a6a8a9f |
| packed_four | 851f02ec997e9976c9b24fa9e31284dc87994a9aec46f17b1d693a8fdbf66467 |
| control_one | 9569ebe5d6a59fbe43d680b6eb5e38a2852bf8ef346622cad135fd25062b576b |
| control_four | ef9d5c992fb237f742bca12f44246020233871c2110fd3900515ec80a62d9a23 |
