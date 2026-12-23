# Packing column roots by lane

## Result · December 21, 2026

The [generator](gfn_skip_stripe.py) groups all 30 roots used by one
column lane and two copies of the modulus pair into 16 aligned
loads. The [direct control](gfn_skip_direct.md) uses 19 forward
loads and 18 inverse loads. The scalar lane map saves 225,280
root instructions and **13.51% of column root sector requests**
per internal square. The vector lane map increases sector requests.
Cache effects and elapsed time require device measurements.

| Lane map and roots | Forward loads | Inverse loads | Root sector requests per square | Distinct sectors per field |
|---|---:|---:|---:|---:|
| Scalar, original | 19 | 18 | 1,667,072 | 143 |
| Scalar, packed | 16 | 16 | 1,441,792 | 512 |
| Vector, original | 19 | 18 | 2,387,968 | 143 |
| Vector, packed | 16 | 16 | 2,883,584 | 512 |

These counts cover roots in the cooperative columns, including
the held inverse. Each direction has 22 blocks × 128 tiles × 16
warps. The inverse has 127 regular tiles and one held tile.
For each instruction count the distinct 32-byte sectors across
one warp. Count repeated requests again, even within one warp.
For the footprint, instead take the union of those sectors across
both directions for a single field.

### Native loads

In both multipliers of the eight shift-one builds, the
`packed`, `wide` and `roots` arms have 16 LDG.128 sites in
each of forward, regular inverse and held inverse. The
`add`, `quad`, `forward`, `inverse` and `joined` arms reproduce
the original root loads. Count ordinary LDG.E.SYS instructions
between loop entry and the back edge, plus the corresponding
section before the forward loop for held inverse. Exclude the
16 scalar image loads per section and all strong flag loads.
The ordinary forward root mix is 14 four-word loads, two
two-word loads and three scalar loads. The inverse mix is
14, three and one. Each thus requests 252 bytes per lane.
Packing raises this to 256, or 693 to 704 MiB per square
before counting broadcasts.

### Layout

For the two four-layer runs let j = second − 32. The first
root index is 2 + (j & 1). This holds for both lane maps
because swapping lane bits 3 and 5 preserves bit 4. The
scalar warp selects two adjacent j entries. The vector warp
selects four consecutive entries. A packed plane costs one
or two sectors respectively. With the original roots the
vector map adds one sector at each of the eight base-32
loads per direction. The base-two roots only use bit 4.

Use 16,384 bytes of spare header space starting at byte
262,496 in each field bank. The byte offset within this space
is 8,192 × direction + 512 × plane + 16 × j. Planes 0–7
serve base two, planes 8–15 serve base 32. Each run starts
with the pair (q, −q) and the depth-zero root. The seven
remaining planes hold the two, four and eight roots of the
deeper layers as delivered by the original table lookup,
including mirrors and signs. The two inverse layers fused by
the [butterfly experiment](gfn_skip_butterfly_scout.py) use
the same root groups. The entire bank retains its 3,879,808
bytes. The larger distinct footprint comes from duplicating
root data to remove mirror and modulus addressing.

Both directions still exchange eight 32-bit words per lane
with XOR 16. At fixed ownership the eight remote words can
vary independently. Reducing this exchange would require
changing ownership or the representation.

### Host checks

Run `python3 -B gfn_skip_stripe.py DIRECTORY` with a staged
direct constant source directory. Repeat with `--fused` for
both butterfly changes. The Clang C++20 UBSan comparison
checked 720,896 signed output words per run against the
unpacked four-layer functions on all 11 fields, both
directions, both bases, both maps and every physical lane.
The deterministic inputs lie in [−1,000,000, 1,000,000].
The sector counts use the actual bank offsets checked by
the host compiler.

| M4 one-thread replay | CPU seconds | Wall seconds | Peak RSS bytes |
|---|---:|---:|---:|
| Direct butterflies | 1.10 | 1.41 | 157,319,168 |
| Fused butterflies | 1.24 | 1.49 | 153,468,928 |

These timings include the host compiler. The separate
shift-one listing inspection took 0.09 CPU seconds.
