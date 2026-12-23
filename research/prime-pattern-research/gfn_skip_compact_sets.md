# Which column roots can share a packed plane?

## Result · December 21, 2026

The two orientations can share **two 32-byte planes at base 2**
and **three 512-byte planes at base 32**. The two-row and
32-row tables together need 7,104 bytes per field. This reaches
the minimum for aligned 16-byte planes with the prescribed lane
indices and fixed register selections.

The [independent checker](gfn_skip_compact_sets.py) reads both
original [packed builds](gfn_skip_bank.md) using a small C++ host
program. It reconstructs the two directions from signed root
indices and the proposed pair assignments. All **45,056 pairs**
of signed value and fixed-point quotient matched, including
the modulus headers, repeated rows and all eleven fields at
both shifts.

### Exact groups

Slot zero is the pair (q, −q). Slot 2ᵈ + g holds group g at
depth d. A signature lists one slot over every row of a base,
in row order. A common slot requires complete equality of these
lists. The all-pairs check also considers unequal slot indices.

| Base | Shared slots between directions | Distinct signatures | Minimum twin planes |
|---|---|---:|---:|
| 2 | 0, 9, 10, 13, 14 | 27 | 14 |
| 32 | 0, 5, 6, 9, 10, 13, 14 | 25 | 13 |

Keep the header and depth-zero root together in a private
plane for each direction. Pair the remaining shared roots
by **group** within the depth. At both bases use (1,2) and
(5,6) at depth three. At base 32 also use (1,2) at depth
two. The private pairs by **slot** are

| Base | Private pairs in each direction |
|---|---|
| 2 | (0,1), (2,3), (4,5), (6,7), (8,11), (12,15) |
| 32 | (0,1), (2,3), (4,7), (8,11), (12,15) |

The base-two wing formulas change signs in the high half.
For example, depth-two group one has forward node indices
(9,13) and inverse indices (9,−10). Equality at row zero
alone would incorrectly merge those slots.

For the reference lookup use a primitive root of order 2¹⁹.
Node n has exponent given by reversing the low 18 bits of n.
A negative node adds 2¹⁸ to that exponent modulo 2¹⁹.
The first half of this exponent range and its signed image
are disjoint, and reversal is injective. Thus distinct signed
indices denote different field values. The checker derives
the signed lists, computes the powers directly, centers them
and rounds the signed quotients independently. It also checks
injectivity in every field.

The plane bound assumes row j at base 32 and j mod 2 at
base two, common across the two directions. Each aligned
plane supplies two ordered signatures by fixed component
selection. With 27 and 25 distinct signatures, rounding up
half the counts gives the two bounds. The table above
attains both. Changing the lane index per root, selecting a
component dynamically, computing a missing root or keeping
the modulus outside the packed loads changes this model.

### Alignment and traffic

Each field has a 3,879,808-byte stride, divisible by 128.
For a 128-byte-aligned allocation, the original wings begin
at byte 278,880. The following offsets leave the listed gap
between the compact tables and the wings.

| Gap in bytes | Start offset | Start mod 128 | Distinct 128-byte lines |
|---:|---:|---:|---:|
| 0 | 271,776 | 32 | 56 |
| 32 | 271,744 | 0 | 56 |
| 64 | 271,712 | 96 | 57 |

Starting at 271,744, put the 13 base-32 planes first. The
14 base-two planes then start at 278,400. Both segments
begin at 128-byte boundaries. The footprint across both
directions falls from [512 sectors](gfn_skip_stripe.md) to
222, a 56.64% reduction. The compact tables occupy 78,144
bytes over 11 fields inside the existing allocation.

Each warp still requests eight planes per base per direction.
At base two h = j mod 2 is lane bit 4 for either lane map.
Both h values fit one 32-byte sector. At base 32 a scalar
warp requests one aligned sector, a vector warp two. For
the aligned placement every request fits one 128-byte line.
Across 22 blocks, 128 tiles and 16 warps per direction this
gives **1,441,792** sector requests per cooperative square
for scalar or **2,162,688** for vector. These counts assume
one 128-bit load per selected plane. Repeated requests are
counted separately. The smaller footprint alone gives no
elapsed-time credit.

### Reproduction

Use the original packed header directories with the
16,384-byte stripe. Run
`python3 -B gfn_skip_compact_sets.py ROOT/packed_one ROOT/packed_four`.
The M4 replay on one low-priority thread used 0.82 CPU seconds,
1.21 elapsed and 113,917,952 bytes peak RSS including Clang.
