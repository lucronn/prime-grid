# Local carry correction for the 18M reciprocal square

## Protocol

Keep the [six-shift guard](prime_norm_window_reciprocal_phase.md)
and the dense multiplier range. Try to remove both global
centered carry scans, the folded buffer and a separate
histogram input pass. Permit one extra unit on either side
of a centered digit. Predict each final digit from the last
four post-fold coefficients. Compute the outgoing correction
from the top three sites and the spill terms. Test the
corner cases where rounding a prefix at a half changes the
representation.

Require exact integer agreement modulo the reciprocal
candidate for every shift, both signs, all three proof
multipliers and a full-width 2,078-bit u at reduced lengths.
Compare tile boundaries to a single tile, include the smallest
admitted length and a final tile shorter than the dependency
radius. Check the histogram guard on the resulting rows.
Check whether omitting a high limb, a previous quotient,
a midpoint term or the last raw coefficient ever fails.
Price transfers including halos and the new corrections,
keeping the spectral work fixed. Compare 12- and 16-byte
raw slots against like layouts. Credit an improvement in
the discovery model only after verifying total time on a
matched implementation.

## Result · December 20, 2026

Each output uses four adjacent coefficients after the two short
convolutions. One tile handles both ends of the row. All other
tiles can finish independently. With 256 positions per paired
tile, the new schedule saves 13.37–14.13% of modeled logical
traffic at fixed tile size. No GPU timing enters this result.
The [replay](prime_norm_window_reciprocal_local.py) includes
an exact integer check at every step.

## Invariant and reduction

Use \(B=2^{36}, H=B/2, L=B^m, P=L^2+uL+1\) with
\(121\le m\le4,613,789\), \(0<u<2^{2078}\).
The production point has \(m=4,613,789\). Represent \(xL\bmod P\)
by \(X=\sum_{i<2m}d_iB^i\), with \(-H-1\le d_i\le H\).
This implies \(|X|<(H+1)L^2/(B-1)<.501L^2\).
Both initial values \(3L,6L\) fit. At a terminal Euler step,
compare the represented integer with \(-L\). Its other lifts
modulo \(P\) lie outside the interval. The [deterministic proof
for the candidate line](prime_norm_window_reciprocal.md#sparse-deterministic-certificates)
therefore still applies.

Append a virtual zero and count it in the six-shift histogram.
At shift zero use the input digits directly. For the extra
endpoint \(-H-1\), the square exceeds \(H^2\) by \(B+1\),
covered by the existing per-site allowance \(16B+256\).
For shifts \(s=1,\ldots,5\), the closest-integer distance
of \(2^sd_i/B\) uses \(\min(|d_i|,B-|d_i|)/B\) as its
starting distance. The endpoint falls in the same capped bin
as \(H\). Its rounding quotient still has magnitude at most
\(2^{s-1}\). Thus the earlier energy bound and exact recovery
apply throughout the chain.

Write \(D=2^{2s}\). The last raw coefficient is zero for
\(s=0\) and at most \(D/4\) otherwise. The final unshifted
coefficient is zero, though its predecessor needs the raw
remainder. After [unshifting and shortening](prime_norm_window_reciprocal_phase.md)
the four blocks \(C_0,\ldots,C_3\), use
\[
 A=C_1-C_3-uC_0,\qquad F=C_2-C_0-uC_3.
\]
The coefficient array \(Y\) for \(f(A+FL)\), \(f=1,3,6\),
represents \(fX^2/L\bmod P\). Include the full overlap at
the midpoint. Each shortened block has at most \(m+2\)
coefficients of magnitude below \(3B\). The 58 digits of
\(u\) give at most 59 spill coefficients beyond each block.

## Local carries and outgoing correction

Split each \(Y_i=\ell_i+B b_i+B^2 h_i\), with both low
components in \([-H,H-1]\). The bound \(|Y_i|<2^{84}\)
gives \(|h_i|\le4096\). With zero padding define
\[
 t_i=\ell_i+b_{i-1}+h_{i-2},\qquad
 q_i=\lfloor t_i/B+1/2\rfloor,\qquad
 c_i=t_i-Bq_i+q_{i-1}.
\]
Since \(|t_i|\le B+4096\), every \(q_i\) is in
\(\{-1,0,1\}\). This proves the claimed digit range for
\(c_i\). In particular \(q_{i-1}\) depends directly on
three earlier coefficients. Computing it needs no previous
quotient.

Put \(n=2m\). Telescoping the quotient terms gives
\[
 \sum_iY_iB^i=\sum_{i<n}c_iB^i+K L^2,\qquad
 K=q_{n-1}+\sum_{j=0}^{60}t_{n+j}B^j.
\]
Only \(Y_{n-3},\ldots,Y_{n+58}\) enter \(K\).
Keep the 61 signed coefficients of this expansion with
\(q_{n-1}\) added into the first. Their magnitudes are at
most \(B+4097\).

Subtract these digits at the start of the lower block and
their convolution with \(u\) at the start of the upper
block, before emitting digits. The latter touches at most
118 sites. For \(m\ge121\) both subtractions miss the last
three sites used to compute \(K\), so the outgoing integer
is identical after correction. The emitted value is
\(\sum_iY_iB^i-K(1+uL+L^2)\), the required residue.
At every site including the overlap and correction,
\[
 |Y_i^{\rm corrected}|
 <12(3\cdot58 B^2+8B)+58(B+4097)B<2^{84}.
\]
The two correction intervals are disjoint. This closes
the range assumption used for the split.

## Logical transfers

A tile emits sites \([a,b)\) in both halves. Fetch outer
rows at indices \(a-62\) through \(b\), inner rows at
\(a-5\) through \(b\), clipped to \([0,m]\) in each row.
These ranges include the three previous coefficients,
two shortening neighbors, up to 57 earlier multiplier
positions, and one following raw value for the unshift.
The first tile also fetches both far ends to handle the
midpoint and outgoing correction. No reuse across rows is
assumed. Each of the two outer rows adds 63 end reads and
each inner row adds six. At production size the count is
\(4m+4+138J\) for \(J=\lceil m/T\rceil\) paired tiles
of width \(T\). The extra four are the first tile's right
neighbors. On short rows the two intervals can overlap.
The replay measures cache misses and checks their exact
union, including the one-site final tiles at 257 and 513.

The number of short products at full multiplier width is
\(2(m+2+3J)58+61\cdot58\). Each interior boundary repeats
three sites and tile zero repeats the three high sites.
The rest of the high tail belongs to the ordinary convolution.
At \(T=256\) this is 541,475,298 products. A normal tile's
four streams require 1,162 raw loads, or 18,592 bytes at
16 bytes each before local intermediates. Tile zero needs
1,166 loads in total. The 4,096-site option would require further
staging or subdivision.

Count four spectral passes of \(24(18\cdot2^{20})\) bytes
each. For raw slot width \(w\) charge \(w(4m+1)\) bytes
written and \(w(4m+4+138J)\) read. With \(G=2,253\)
entrance groups charge \(8(4m+G-1)\) centered bytes,
\(2\lceil(2m+1)/8\rceil\) parity bytes,
\(4(1+G+J)+8\cdot58J\) constant bytes and
\(2\cdot256\cdot4J\) histogram bytes. Generate the
histogram during output and add the virtual zero once.
This assumes a single reduction of the group counts.
The comparison retains the earlier 4,096-digit entrance
groups and changes the paired tile size in both layouts.

| Tile | Raw bytes per slot | Staged bytes | Local bytes | Saved | 4 passes, ms | 3 passes, ms |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 16 | 3,044,789,804 | 2,637,620,228 | 13.37% | 8.243 | 6.827 |
| 256 | 12 | 2,888,065,444 | 2,480,030,264 | 14.13% | 7.750 | 6.335 |
| 4,096 | 16 | 3,002,820,140 | 2,557,803,524 | 14.82% | 7.993 | 6.578 |
| 4,096 | 12 | 2,854,611,364 | 2,409,540,152 | 15.59% | 7.530 | 6.114 |

Against the earlier 4,096-site staged model, switching to
256-site local tiles saves 12.16% or 13.12% at equal slot
width. The times divide logical bytes by 320 GB/s. Actual
traffic depends on cache, padding, spills and implementation.
The three-pass column assumes one further spectral traversal
can be removed. At 256 sites and 12 bytes it leaves just
0.355 ms relative to the 6.6899224 ms historical proxy.
The cost of arithmetic, synchronization and verification
still needs a device measurement.

## Controls

The [replay](prime_norm_window_reciprocal_local.py) checked
185 signed rows, including 33 with a nonzero outgoing
quotient. On 162 folds at \(m=121,257,513\), the tiled and
single-tile outputs agreed digit for digit and direct modular
checks passed at every shift and multiplier. The 18 original
fault probes detected a missing high limb 18 times, a missing
midpoint 18 times and a missing last raw value 14 times.
None detected a missing quotient. A follow-up with only
\(d_{241}=\lfloor H/3\rfloor\) nonzero at \(m=121\),
\(u=6\cdot2^{2075}-3,\ f=6,\ s=0\) gives an error of
\(L^2\bmod P\) if that quotient is dropped.

Three 12-step chains selected a fresh shift from each
preceding output and matched independent integer arithmetic
after each step. These exercise partial powers. The earlier
phase replay covers complete toy Euler tests with its staged
reduction. A separate scalar implementation checked both
extremes, 735 carry tuples, 1,584 recodings, 24 signed rows
and 72 miniature folds at \(m=121\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_reciprocal_local.py
~~~

The final replay used 4.27 wall and 4.21 CPU seconds on
one M4 thread, peak RSS 39,911,424 bytes. The independent
scalar check used .25 wall and .23 CPU seconds, peak RSS
15,663,104 bytes. No cloud or GPU allocation for these checks.
