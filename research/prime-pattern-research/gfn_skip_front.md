# Moving the first forward products into the preceding carry

## Protocol · December 21, 2026

Use the [two-way conversion](gfn_skip_scale_native.md) and the
same two benchmark radices. Change only the temporary carry output
and the cooperative forward pass. Preserve ordinary entry, inverse,
middle, ordinary exit and every checkpoint. Transfer both operands
of the first forward split to the carry threads, including the
signed fourth root on the upper operand. Keep the six low-degree
weights and five upper roots in the existing block scratch.

Require bitwise agreement with the old first split in the actual
lane layout for every digit and field. Exercise both multipliers,
the signed wrap, the held tile and both orientations. Check
misindexed weights. Compare against an independent physical
address calculation. Compile for sm_75 with the same two-block
cooperative launch bound. Require zero spills. Charge preparation,
shared loads, all roles and both boundaries. Compare with the
original scaled square and the unconditional exchange at fixed
placement, then under arbitrary reassignment. Check the competing
middle-stage weighting on the same compiler. Retire designs that
fail the arithmetic or add work on both direct measures. Keep
device timing and paired replication as the campaign test.

## Forward results

The [generated carry](gfn_skip_front.py) applies the first
split's two original rounded multipliers to the corresponding
digits before writing the pitched temporary. The block's 16 rows
have the same half and fourth-root sign. For row r use
8 × ((r div 16) mod 2) plus the low three column bits. Use
the first six fields' lower roots even at unit weight. For the
other lower inputs a synthetic value 1 and quotient 0 copies the
exact word. Upper inputs use the signed fourth-root products.
The first warp initializes 53 eight-byte roots, increasing the
carry union member from 12,736 to 13,160 bytes. The column
member fixes the block at 32,768 bytes. Forward then uses just
sum and difference with unsigned intermediates. Each interior
carry now reads 88 more logical shared bytes per position.

The [physical map](gfn_skip_front_map.md) matched 46,137,344
signed split outputs on both radices. On all 512 rows and
128 tiles the new carry matched the old dense carry followed
by the separate first split with a zero partner. Both multipliers
and both inputs gave 92,274,688 correct words and 8,388,608 bits
and exposed all 3,072 seam mutations. The [depth-nine variant](gfn_skip_late_weight.md)
instead restores the original forward column by applying the
weights in the middle. Its transform and exit matched the
[integer oracle](gfn_skip_scale_oracle.md) across 92,274,688
outputs, 8,388,608 parity bits and 432 damaged controls.
These are CPU replays using the undefined-behavior sanitizer.

### Native result

The [interval replay](gfn_skip_front_sass.py) includes every
variable arithmetic and dispatch path, the boundary and extra
controls relative to the [preceding counts](gfn_skip_scale_native.md).
Forward transfer adds six launch sites and a predicate on each
epoch per warp, and one leader site per grid sync. Depth nine
adds one thread-ID read per warp per sync and a second read in
carry initialization. Exclude common controls and polling.
The ordinary kernel counts and traffic are [priced separately](gfn_skip_late_sass.md).

| Direct per warp | Prior scaled | Forward transfer | Depth nine |
| --- | ---: | ---: | ---: |
| Carry | 536 | 582 | 539 |
| Forward S / T | 688 / 662 | 598 / 598 | 623 / 623 |
| Held / regular inverse | 650 / 665 | 642 / 658 | 644 / 660 |
| Dispatch F / held / I | 13 / 11 / 8 | 18 / 16 / 12 | 16 / 14 / 11 |
| Internal aggregate | 163,892,640 | 163,658,348 | 162,755,968 |
| Ordinary boundary | 158,038,725 | 158,038,725 | 157,956,805 |

| Savings versus unconditional exchange | Aggregate | Fixed peak range | Winning type sets |
| --- | ---: | ---: | ---: |
| Forward, mixed one | 1.993169% | −1.244744 to +1.859803% | 128 / 352 |
| Forward, mixed four | 1.994043% | −1.244788 to +1.860891% | 128 / 352 |
| Forward, plain | 1.936021% | −1.246398 to +1.789923% | 128 / 352 |
| Depth nine, mixed one | 2.533260% | −1.860059 to +.159298% | 40 / 352 |
| Depth nine, mixed four | 2.534130% | −1.860103 to +.160406% | 40 / 352 |
| Depth nine, plain | 2.476418% | −1.861712 to +.088239% | 40 / 352 |

With all regular helpers on both sides the forward transfer
wins 40 sets and depth nine wins zero. These sets have unknown
frequencies on hardware. The [alternate 40-block layout](gfn_skip_scale_edge_sass.md)
loses on every direct placement after charging the extra
column setup. Keep the 76-block shape for the next test.

## Next test · move the inverse products too

Emit the raw sum and oriented difference on ordinary internal
tiles. Apply the final two roots at carry input. Preserve the
held inverse for bootstrap and the last tile. This shifts
work off a pair of inverse blocks. Test the unsigned raw sums,
the signed multiplier on both halves, the final tile's identity
and the resulting double transfer against the old schedule.
With 45 more sites per carry, 48 fewer per regular inverse,
26 more at bootstrap and other forward-transfer costs held fixed,
the ×1 internal prediction gives 1.453% fewer aggregate sites
and 1.406–2.922% lower peak work on all 352 sets. At 60 added
and 40 removed it loses on 18 sets. Require a fresh compiled
comparison at the original resource limits and both multipliers.
