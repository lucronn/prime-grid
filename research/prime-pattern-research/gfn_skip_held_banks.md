# Shared requests in the original V and raw held-tile kernels

Under a fixed 128-byte subgroup model, raw removes every modeled
bank conflict in the regular carry. Its wider root loads raise the
regular shared-memory total by **0.5012%** including the transforms.
This gives a different result from the [warp instruction count](gfn_skip_held_interval.py).
A T4 timing comparison still needs to measure the combined effect.

## Scope and counting rule

The [offline audit](gfn_skip_held_banks.py) reuses the [integrated
source and machine-code checks](gfn_skip_held_replay.py) at shifts one
and four. The original V kernels match the archived control bodies.
The seven raw bodies match the standalone build at each shift.
The [source and cubin pin](gfn_skip_held_sass.py) is
`7b774ab920d9de2f47e958a6013476408508e5fad070c32c864ea6cf9609e19c`.
The results cover ×1 and ×3, V direct, and raw direct and helper
routes. The V multipliers reorder two scalar reads.

Use the [32-bank model](gfn_ring_banks.py) with four-byte words.
For each shared instruction, split consecutive lanes into groups
of 32, 16 or 8 for scalar, 64-bit or 128-bit accesses respectively.
Count distinct addresses per bank within each group. The largest
count is the modeled number of wavefronts in the group. Repeated
reads of one address share a broadcast. Every store address is
distinct within its warp. The model charges a separate wavefront
for each group even if another group requested the same words.
The figures describe requested addresses and this service model.
They exclude clock rates, realized hardware transactions, scheduling,
latency and overlap.

## Regular carry

The replay checks every emitted shared operand, displacement and
width against its source role, then evaluates all 16 warp positions
and both tile parities. Instruction numbers count 16-byte words
from pipeline entry.

| Quantity per carry warp | V | Raw |
| --- | ---: | ---: |
| Load sites | 13 | 24 |
| Store sites | 13 | 6 |
| Requested bytes per lane, reads + writes | 60 + 60 | 200 + 24 |
| Requested bytes over 32 lanes | 3,840 | 7,168 |
| Distinct bytes summed by instruction | 3,840 | 2,384 |
| Distinct bytes summed by subgroup | 3,840 | 3,360 |
| Width-only groups | 30 | 56 |
| Mean additional waves from conflicts | 25.0625 | 0 |
| Mean waves including conflicts | 55.0625 | 56 |

V stores and loads two 64-bit slopes and eleven 32-bit quotient
planes. Its 31 interior addresses share banks with the exceptional
edge at `512 + 16*(tile&1) + warp` or the preceding edge obtained
by XOR with 16. At warp positions 0 through 14 every scalar plane
and the exceptional half of each slope request incur one extra
wave in each direction. That gives 56 waves. Warp 15 needs 41
because both slope halves fit and one direction of the scalar
planes hits the free bank. The directions exchange on the next tile.

Raw uses six scalar planes spaced 528 words apart. With
`b = 33*warp` and `s = 32*(tile&1)`, stores occupy b+1 through b+31
and b+32−s. Reads use b+s and b+1 through b+31. Every bank occurs
once in each instruction. The remaining shared reads cover two
tables of 53 eight-byte roots. Sites 536 and 537 form byte index
`R7 = (index*8)&0x38`, equal to `8*(lane&7)`.
The table bases are 0x31c0 and 0x3368. Each indexed load uses
eight consecutive roots repeated twice within each 16-lane group.
The other five roots of each table have uniform addresses.
The table alignment puts the single 64-bit uniform read last in
the first table and first in the second table by address.

| Raw root instructions | Sites | Lane bytes | Distinct bytes per warp, summed by site | Distinct bytes summed by subgroup | Groups |
| --- | ---: | ---: | ---: | ---: | ---: |
| Indexed 64-bit | 12 | 96 | 768 | 1,536 | 24 |
| Uniform 64-bit at 0x3360 and 0x34e8 | 2 | 16 | 16 | 32 | 4 |
| Uniform 128-bit at 0x3340, 0x3350, 0x34f0 and 0x3500 | 4 | 64 | 64 | 256 | 16 |
| Total | 18 | 176 | 848 | 1,824 | 44 |

There is a cold exception outside the regular totals. Raw's first
warp initializes 16 pairs in each of the six scalar planes with
`33*(lane//2)+1−(lane&1)`. Sites 347–351 and 357 each hit 15 banks
twice with distinct words. This costs one extra modeled wave per
store, 192 across 32 blocks, once at startup.

## Transform and internal-step totals

The audit checks native widths in ordinary and cooperative column
paths, expands the four two-trip V middle loops and follows both
raw middle field branches. It evaluates the pinned source address
maps for every lane, digit and transpose direction. V uses the
[folded index](gfn_warp_vector.py) in the middle. Raw uses 17
four-word slots per padded row. Both use the outer-lane permutation.
The forward column masks differ between V and raw. Each full
subgroup touches 32 distinct banks in every transform tested.

Each middle warp has 64 scalar and 16 four-word sites for 128
groups. Each column warp has 32 scalar sites. Count 45,056 middle
warps, 90,112 active column warps including the held tile, and
65,536 regular carry warps per internal step.

| Modeled waves per internal step | V | Raw |
| --- | ---: | ---: |
| Regular carry | 3,608,576 | 3,670,016 |
| Middle | 5,767,168 | 5,767,168 |
| Columns | 2,883,584 | 2,883,584 |
| Total | 12,259,328 | 12,320,768 |

The +61,440 difference depends on how wide broadcasts are serviced.
For example, collapsing the groups of just the six uniform root
instructions to one each would drop raw from 56 to 42 waves per
carry warp. That is a sensitivity calculation. The totals exclude
startup, grid synchronization, and the separate ordinary exit.

## Reproduction

Run with the archived worker and standalone build directories.

```sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  uv run --offline --no-project --python 3.12 --with gmpy2==2.3.2 \
  --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 \
  python -B -u gfn_skip_held_banks.py /tmp/gfn-held.jl6CWD0O/validated /tmp/gfn-held.jl6CWD0O/built
```

Final replay on one low-priority M4 thread used 1.75 CPU seconds
and 2.00 elapsed seconds with 196,640,768 bytes maximum resident
memory. No GPU time was used.
