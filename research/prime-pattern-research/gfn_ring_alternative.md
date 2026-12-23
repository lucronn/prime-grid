# Shared addresses for the cooperative octet

## Local experiment · December 21, 2026

The [replicated three-slot ring](gfn_ring_sustained.md) needs
about another 0.841% arithmetic improvement to beat the earlier
estimate. The [33-position row](gfn_ring_banks.md) targets carry
bank conflicts. This alternative targets address calculations in
the two column passes and the separate middle pass. Reuse the
same root tables, register ownership and alternating floor
arithmetic. Require identical logical transfers, complete bank
coverage, aligned four-word instructions and the same synchronization.
Treat compiler counts as a way to select a device comparison.

The [generator](gfn_ring_alternative.py) exposes each change
independently through `layout(source, columns=True, middle=True)`.
On the sustained source it specializes the octet namespace.
The standalone probe accepts the same changes before or after
inserting the cooperative column bodies. Both orders generated
identical code for all four switch combinations.

## Columns

Write the original logical address as
\(4096g+256h+16r+c\), with \(g\) a bit and \(h,r,c\)
four-bit integers. Put \(m(h)=4(h\bmod4)\) forward
and \(8(h\bmod2)\) inverse. Use this shared address

\[
4096g+512\lfloor h/2\rfloor+32(r\mathbin{\mathrm{xor}}m(h))
 +16((h\bmod2)\mathbin{\mathrm{xor}}g)+c .
\]

The top bit recovers \(g\), so the saved low bit and high
three bits recover \(h\), then the oriented nibble recovers
\(r\). This permutes all 8,192 words. The two directions
have their own scratch lifetimes.

* On the inner side \(r=i\mathbin{\mathrm{xor}}m(h)\)
  for register \(i\). The two masks cancel. All sixteen
  addresses use the same base plus \(32i\). Across a warp,
  \(c\) and the low bit of \(h\) vary while \(g\) is fixed.
* On the outer side \(h=i\). Only the low two bits of \(i\)
  in the forward direction, or one bit in the inverse, affect
  the XOR terms. The remaining displacement is an immediate
  multiple of 512 words. The [lane exchange](gfn_warp_exchange.md)
  makes \(c\) and \(g\) vary across the warp.

In either direction every scalar request reaches all 32 banks.
The register masks and shuffle partners are the original ones.

## Middle pass

For the logical word \(256g+16r+c\), group four consecutive
values of \(r\) in a 16-byte vector. Store 64 rows with 17
vectors apiece. The physical word index is

\[
4\left(17(4g+\lfloor r/4\rfloor)+c\right)+(r\bmod4).
\]

Each row has 16 distinct live vectors and one unused vector.
The extra vector advances the bank group by one on every row.
Shared capacity rises from 16,384 to 17,408 bytes per block.
Three blocks use 52,224 bytes of a T4's 65,536. Register
allocation can still restrict occupancy.

* At stride 16 the register mask is a multiple of four.
  The four register words within each vector stay aligned
  and in order. In each group of eight lanes, \(c\bmod8\)
  visits every vector bank group while \(g,r\) stay fixed.
* At stride 256 the [existing outer permutation](gfn_warp_vector.md)
  varies the low two bits of \(r\) and low three bits of \(c\)
  across a warp. These give the within-vector bank and the
  bank group. Register \(g\) changes the vector displacement
  by 68 per register.
* At stride one the warp varies \(r\) and the low bit of
  \(g\). Its register index \(c\) is fixed modulo eight.
  The octet's forward orientation toggles only bit three
  of \(c\), and the inverse uses zero mask. Thus the 32
  banks are a cyclic shift of the 32 logical lanes.

The host replay compiled the emitted address helpers as C++
and checked both ends against the original logical words.
It checked 32,768 transfers and 2,048 bank groups of 128
bytes across the columns and middle. Each middle exchange's
next writer was the preceding reader. Both warp-only
exchanges stayed within a warp. Four single-address mutations
were rejected.

## Static result and limits

Clang 22 targeted virtual sm_75 using the [shift-four probe](gfn_ring_t4.py).
CUDA runtime declarations and a placeholder grid barrier apply
only to this local check. The two layouts had identical counts
by instruction type for loads, stores, synchronization and
shuffles. The virtual bodies contained no calls or local
accesses.

| Kernel | Signed floor | Revised addresses |
| --- | ---: | ---: |
| Forward | 1,039 | 951 |
| Inverse | 1,022 | 929 |
| Middle | 2,382 | 2,245 |
| Ring, multiplier 1 | 4,325 | 4,186 |
| Ring, multiplier 3 | 4,325 | 4,186 |

The middle's peak live virtual words between barriers were
51, 74, 104, 71, 59 before and 36, 42, 61, 37, 59 after.
Ring body counts include mutually exclusive roles, loop
paths and the initialization code. Use the ordinary square
work proxy of \(11\cdot2^{17}\) times the first three counts
plus \(8257\cdot256\cdot770\) for the ordinary carry. This
falls from 8,033,501,696 to 7,575,011,840, or **5.707223%**.
The columns account for 3.248451 percentage points and the
middle for 2.458772.

At the [observed shift-one mean](gfn_ring_sustained.md#shift-one-replication)
of 4.999562 ms, proportional conversion of those counts
would correspond to 162.408 and 122.928 microseconds per
step. Reaching 0.840478% would require 14.73% of the sum.
Native address folding, register pressure, role imbalance
and memory stalls determine the real effect. A matched
device trial must check stack, spills, occupancy, exact
outputs, all timing windows and the full price model.
This offline screen earns zero timing credit.

Run `gfn_ring_alternative.py` with the existing low-priority
Python 3.12 environment used by the signed probe. The final
replay used 5.75 M4 CPU seconds, 7.63 wall seconds, peak RSS
194,985,984 bytes. The separate integration check used
1.25 CPU seconds, 1.99 wall seconds and 67,059,712 bytes.
Earlier address and compiler probes added 13.58 CPU seconds
and 19.54 wall seconds, for 20.58 CPU and 29.16 wall in total.
