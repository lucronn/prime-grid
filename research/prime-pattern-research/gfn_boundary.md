# Fusing a generalized Fermat carry with the next forward transform

## Scope · December 21, 2026

The [kernel](gfn_boundary.cuh) replaces the lazy carry followed by
the next full-table Shoup forward column pass. It accepts the previous
inverse result, the previous parity image and the previous square's
multiplier 1, 3 or 5. It writes the same forward image and new parity
as the two original calls. The driver must supply disjoint input and
output images for both arrays. The inverse source is still needed by
neighboring blocks. The table is read only.

For a block of \(m>0\) squares, start with ordinary forward columns.
After each middle and inverse pair, fuse the boundary if another
square follows. Swap field buffers and parity buffers after fusion.
Use the ordinary carry for the final square to materialize a checkpoint.
This replaces \(m-1\) boundaries. A one-square block exercises the
reference path alone.

## Arithmetic

Set \(N=2^{22},\ B=2^{53}D\), with odd \(D\) from 77,137,917 to
90,999,999. Use the six original 30-bit fields. Inverse inputs represent
\(c_i/2048\) modulo each field prime. The existing
[scalar bounds](gfn_fused_scalar.md) apply to the original
[split and residue functions](../eff-prime-search/quartet_lazy_carry.cuh).
The split restores the centered coefficient using parity before
multiplication by \(a\), then returns

\[
 a c_i = u_i + Bv_i + B^2w_i .
\]

For the inverse variant that omits final reductions, a field input
\(x<4q<2^{32}\) remains valid. Its Montgomery scale is smaller than
\(q\), so the high word of the product is below \(q\). The subtracted
high word is also below \(q\), and the original weight correction
therefore gives the unique canonical representative.

Define \(z_i=u_i+v_{i-1}\), with a negative sign on an index crossing
zero. The original center operation gives a unit correction \(e_i\)
and centered part \(z_i-Be_i\). In the split representation, a digit
means \(\ell+2^{53}h\). Rounding \(\ell/2^{53}\) to the nearest integer
with half ties upward and comparing the result plus \(h\) against
\(\pm\lfloor D/2\rfloor\) implements the same correction as the ordinary
carry. The final digit is

\[
 d_i = z_i-Be_i + w_{i-2}+e_{i-1}.
\]

The same negacyclic sign applies separately to each wrapped term.
The combined low word before packing has magnitude at most
\(2^{53}+2^{24}+1\) and fits signed 64-bit arithmetic. The high
intermediates stay within \(2D+2\) in magnitude. The third term plus
a correction has magnitude at most \(2^{24}+1\). By the digit bound,

\[
 |d_i|\le D\,2^{52}+2^{24}+1,\qquad
 -22217\le\lfloor d_i/2^{64}\rfloor\le22216 .
\]

Store the low 64 bits in two words. Two signed upper parts fit in
one word because each fits 16 bits. Restoring the sign before the
original residue conversion preserves all six residues. The low bit
of the first word is the output parity, including for negative digits.

## Tile and wrap proof

Each of 512 blocks owns eight adjacent columns of a 1,024 by 4,096
row-major matrix. Row \(r\) of block \(b\) starts at \(s=4096r+8b\).
The sixteen interior rounds assign lane \(t\) to
\(r=64j+\lfloor t/8\rfloor\) and column \(t\bmod8\). This bijection
covers every digit once and reproduces the original
[column layout](../eff-prime-search/quartet_lazy.cuh).

The four preliminary rounds assign paired lanes to the two preceding
positions \(s-2,s-1\) modulo \(N\), using \(r=256j+\lfloor t/2\rfloor\).
The odd lane receives \(v_{s-2},w_{s-2}\) by pair shuffles and computes
\(e_{s-1}\). Since \(s\) is a multiple of eight, the masked predecessor
is never zero. Both inputs to this center operation are unnegated,
including when the pair is \(N-2,N-1\). The odd lane writes five
32-bit words to shared memory per row. They encode \(v_{s-1}\) in
three words and the two scalars \(w_{s-1}\) and \(w_{s-2}+e_{s-1}\).

The interior uses width-eight shuffles to obtain neighboring terms.

* At column zero, shared memory supplies the previous second digit
  and the combined scalar. Both are negated exactly when \(s=0\).
* At column one, the previous correction comes from column zero.
  The third digit comes from shared memory and changes sign only
  when \(s=0\). The correction at position zero keeps its sign.
* At columns two through seven, all incoming terms lie in the same
  group. Out-of-group shuffle results at columns zero and one are
  discarded where a shared value is needed.

Every warp executes each shuffle with all lanes participating.
One block barrier after the preliminary rounds makes the five planes
visible. All lanes then process all six fields in the same order.
For each field the kernel uses the original two, four and four levels
with the same two reorders, root indices and output addresses. The
[reorder primitive](../eff-prime-search/quartet_bench.cu) starts
with a block barrier before overwriting scratch and has a second
before reading it. This also protects the last halo reads and the
transition between fields. No thread exits early.

## Storage and cost model

The 20 KiB shared halo array and 32 KiB reorder buffer use the same
storage. A lane retains 40 words of packed digits while processing
one field of 16 values at a time. A T4 has 65,536 registers per SM.
With 512 lanes the budgets for one and two resident blocks are 128
and 64 registers per lane. Actual register use, spills and occupancy
require compiler and device measurements.

The ordinary carry launches \(\lceil N/254\rceil=16{,}514\) blocks
of 256 lanes, including masked end lanes. The fused launch performs
\(5N/4\) splits, 5,242,880 versus 4,227,584, an increase of 24.016%.
It removes a 96 MiB field-image write and the following 96 MiB read.
Counting the extra halo reads and parity, the logical payload per
internal boundary falls from 392.7935 MiB to 225 MiB. This excludes
root loads, which address the same entries in both versions.

The following model counts separate 32-byte sectors per warp memory
instruction without cache reuse. It assumes scalar field accesses
and byte parity accesses. The two parity source loads apply to even
positions. The fused halo reads two adjacent words per field per
row, an entire sector for each pair. The interior reads eight aligned
words per field and writes eight adjacent parity bytes per row.

| Memory requests in MiB | Ordinary | Fused |
| --- | ---: | ---: |
| Inverse image reads | 114.9053 | 192 |
| Carry field writes | 114.1421 | 0 |
| Forward field reads | 96 | 0 |
| Forward field writes | 96 | 96 |
| Parity reads | 11.8433 | 64 |
| Parity writes | 7.7795 | 16 |
| **Total** | **440.6702** | **368** |

To reproduce the ordinary counts, take each block \(b\) and warp
\(j=0,\ldots,7\), and let \(p=254b+32j-2\). A contiguous interval
\([l,h]\) uses \(\lfloor h/k\rfloor-\lfloor l/k\rfloor+1\) sectors
when nonempty, with \(k=8\) field words or 32 parity bytes. For reads
use \([p,p+31]\) six times and \([p/2,p/2+15]\) twice. The circular
wrap preserves this count because \(N\) and \(N/2\) are sector aligned.
For writes intersect the first interval with \([254b,N-1]\), then
count six fields and one parity byte array. Both ordinary forward
accesses are sector aligned.

The difference of 72.6702 MiB costs 0.2381 ms at a nominal 320 GB/s.
This is a bandwidth equivalent. Cache locality, instruction count,
register allocation, warp occupancy and repeated splits determine
the actual effect. Timing credit requires matched full-width blocks,
including initial and final materialization and independent checks.

## Host checks

The independent [host replay](gfn_boundary_host.py) supplied synthetic
signed split outputs at each physical index and ran the device helpers
with lane-ordered shuffles. All 4,194,304 interior positions and
1,048,576 halo inputs agreed with the index and signed arithmetic
controls. At three sampled blocks, 147,456 field outputs agreed modulo
their primes with an independent ten-level transform and lay below
four times the modulus. The [original split tests](gfn_fused_scalar.md)
cover the preceding arithmetic. The host replay checks the barrier
locations and emulates their effects. Device scheduling and throughput
require a separate measurement.

The replay also covered 12,960 signed edge cases and 65,536 packed
high pairs. It rejected all 23 adversarial controls. The final run
took .55 CPU seconds, .72 wall seconds and 94,617,600 bytes peak RSS.
The [Clang 22 check](gfn_deferred.md#arithmetic-and-compiler-checks)
produced static sm_75 PTX bodies of 13,392 instructions for multiplier
one and 13,409 for multipliers three and five. Each contains a loop,
25 barriers and 84 shuffle instructions. Time the whole block to
include repeated work, register pressure and memory traffic.

## Device protocol before timing

Use [the compact trial](gfn_compact_t4.py) with case
`boundary-three` at D = 90,999,989. Time paired, two-term, fused
and fused with inverse canonicalization deferred. Include the first
forward transform and the last carry in every block. Fuse 47 of
48 boundaries. Record register count, local and shared storage and
active blocks for both multipliers. Require the [offline replay](gfn_compact_replay.py)
to validate release, source, timing order, 19 field and parity
checkpoints, nine wide comparisons and GMP seed checks.

Use the [same block schedule and acceptance thresholds](gfn_deferred.md#protocol--2026-12-21)
for both fused variants. In each weighted half require savings of
at least 2% against paired and 1% against two-term, with seven
and six wins respectively out of eight blocks per phase and lower
peaks against both. Use 145 seconds per trial. Repeat a passing
variant on `boundary-three-low` at D = 77,137,957 in reversed
order. Only a common passing variant is eligible for repricing
using the worst phase calibrations over both inputs.
