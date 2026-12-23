# Auditing the centered inverse columns

## Operand types and physical roots · December 21, 2026

The [independent replay](gfn_carry_center_back_audit.py)
uses the [generated inverse](gfn_carry_center_back.py).
For a matched pair the two magnitudes must be bounded
by one plain and one weighted term. That property
depends on the live exchange and on keeping its sign
and register conventions.

* Depth 8 receives an inverse middle result in global
  row \(32r+j\), \(0\le j<32\). Its transform row
  \(512+16j+r\) has parity r modulo two. The middle
  store switches register bit 3 by that parity. For
  a fixed image column the original high-half bit
  therefore alternates at adjacent input registers.
* At depth 4, the [scalar scratch layout](gfn_skip_bank_map.md#bit-level-equivalence)
  writes the preceding register's bit 3 to address
  bit 8. The next read toggles that bit between
  adjacent registers through the inverse mask.
* At depth 0, register k uses \(2k\) locally and
  \(2(k\mathbin{\mathrm{XOR}}5)+1\) on the partner lane.
  The two sources have opposite bit 3 for all eight k.

The checker compiles the emitted global and scratch
addresses, examines the exchanged sources and walks
the 32 delayed-product expressions by their actual
dependencies. It checks the operand order, delta sign,
centered sum, root slot and final output type. Removing
the middle mask, changing scratch bit 8 and changing
partner register bit 3 respectively break 8,192, 4,096
and eight pair tests per shift. These are address and
operand checks. All 11 fields fail the width certificate
for two maximal plain terms at depths four or zero.

Each shift supplied 11,264 compiled inverse slot pairs
including the modulus headers. All matched the
[signed root table](gfn_skip_compact_sets.md).
The checker independently multiplies all 352 scaled
roots back by the appropriate cofactor, radix power
and \(n/8\), checking the original S scale and the
oriented fourth root. All sign reversals fail. The
existing [middle envelope](gfn_skip_layers.md#signed-range-certificate)
through depth nine supplies the input bound at eight.
For each later pair the signed sum and oriented
difference take the sum of the operand caps. Propagate
the plain cap and rounded-root cap separately, using
the residual of the compiled root. Reset to the two
maxima after each group of four depths.

| Depth | Maximum joined magnitude |
| ---: | ---: |
| 8 | 2,141,218,952 |
| 7 | 1,417,808,082 |
| 6 | 2,135,894,675 |
| 5 | 1,414,356,729 |
| 4 | 2,141,003,525 |
| 3 | 1,406,840,940 |
| 2 | 2,101,445,948 |
| 1 | 1,343,329,572 |
| 0 | 2,056,461,851 |

The two largest fields fail with a uniform half-modulus
error, reaching 2,161,146,166 and 2,154,212,184. With
the physical roots the exit caps after scaling are
792,258,697 and 807,290,314 on shifts one and four.
Each field also passes the three-quarter bound using
any correctly encoded final scale.

Run gfn_carry_center_back_audit.py under the
[one-thread offline prefix](gfn_skip_divide8.md#reproduction).
The final M4 run used 1.84 CPU and 2.21 elapsed seconds,
peak 113,557,504 bytes. Including the first replay
and source probe gives 4.42 CPU and 5.51 elapsed
seconds, peak 113,754,112 bytes. The test assigns
zero elapsed savings to the search.
