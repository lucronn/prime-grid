# Rotating four digits to test both signs

For the [paired grid](grid_parallel_pelldiskmiddenserectsignsample.md), both candidates at one cell
can use a single squaring loop. The exponent difference needs only
a rotation, small binary shifts and additions. I tested this on the
first pair of survivors and computed its full-size rotation schedule.
Allowing shifts through 127 places reduced the special steps from
**83,059,448 to 18,455,892**. Both implementations still need the
full chain of squarings on a double-width modulus.

On 968 reduced pairs, the rotation and a second method that scans
from low to high gave the two correct residues in every case. The
proof and fallback matched all 1,936 FLINT decisions. The rotation
took **94.801 ms** for two 5,627-bit labels in the reference
implementation. A pair of separate binary loops took 55.444 ms.

[Replay](grid_parallel_pelldiskmiddenserectsignsamplerotate.py) · [Width analysis](grid_parallel_pelldiskmiddenserectsignsampleheight.md) ·
[Multiple cells with selectors](grid_parallel_pelldiskmiddenserectsignsamplemany.md)

## One rotation

Write \(Y=B^D,\ N_\pm=Y^2\pm Y+1,\ M=N_+N_-=Y^4+Y^2+1\).
The two candidates are coprime. Their common residue ring contains
the involution \(J=Y^3\), equal to one on the plus component and
minus one on the minus component. Since \(Y^4=-1-Y^2,\ Y^6=1\)
in this ring,
\[
 J(a+bY+cY^2+dY^3)=(d-b)-cY-bY^2+(a-c)Y^3.
\]
This is a linear rearrangement on four radix-Y digits. The replay
decomposes each intermediate using integer division. An implementation
already using the four digits would avoid this conversion.

Let \(P\) be the selected product in the
[prime proof](grid_parallel_pelldiskmiddenserectsignsample.md#a-single-product-check).
Compute the ordinary binary digits of \(e_-=(N_--1)/P\), and a
signed binary expansion of \(\Delta=2Y/P=e_+-e_-\).
Scan from the top. Square once per bit and double if the bit in
\(e_-\) is one. For a nonzero difference digit k, let
\(t=|k|,\ \epsilon=\operatorname{sign}(k)\) and replace x by
\[
 \frac{(x+\epsilon Jx)2^t+x-\epsilon Jx}
      {2^{1+\max(0,-k)}}\pmod M .
\]
This multiplies the plus component by \(2^k\) and the minus component
by one. For division by \(2^a\), add the unique multiple jM with
\(0\le j<2^a\) that clears the low a bits of the numerator, then shift.
This correction also matters at positive k because a representative
of \(Jx\) can differ in parity from x. Induction gives the desired
two residues after the final bit.

A second method generates \(2^{2^j}\bmod M\) in increasing j,
multiplying it into each separate accumulator on that exponent's set
bits. This version accepts arbitrary exponents and uses no rotation.

## The actual first pair

In row order the first cell surviving with both signs has
\(s=35055,\ q=270811,\ P=33309753\). The replay constructed the
166,108,792-bit Y and the 166,108,768-bit difference. This experiment
measured the schedule. Each full proof would still need the modular
arithmetic that follows the schedule.

| Difference representation | Largest absolute shift | Rotations |
|---|---:|---:|
| Ordinary binary | 1 | 83,059,448 |
| Signed width 2 | 1 | 55,371,016 |
| Signed width 5 | 15 | 27,685,576 |
| Signed width 8 | 127 | 18,455,892 |
| Signed width 16 | 32,767 | 9,770,605 |

For width w, an odd suffix takes its centered digit modulo \(2^w\).
Its next \(w-1\) digits are zero. The carry into the next free bit
is the original preceding bit. Thus one can count the rotations by
covering the ones of \(\Delta\operatorname{xor}(2\Delta)\) greedily
with intervals of width w, starting at the first uncovered one.
The replay streams 16-bit words. It compares the counts with a
literal signed expansion on 1,004 separated short inputs per width
for widths 2, 3, 5 and 8. The width-two result also equals the
population of \(\Delta\operatorname{xor}(3\Delta)\).

The signed expansion minimizes the number of nonzero shifts for this
digit bound. To see this, take any shortest sum of signed shifted
integers of absolute value below \(2^{w-1}\). Move factors of two
into the shifts. Two odd terms at the same position can be replaced
by at most one term at a higher position. For two terms at distance
\(0<j<w\), their unshifted sum \(a+2^jb\) has absolute value below
\(2^{2w-2}\). Replace it by its centered odd digit modulo \(2^w\)
and at most one term at distance at least w. The remaining coefficient
after division by \(2^w\) has magnitude at most \(2^{w-2}\).
This isolates the lowest digit after finitely many replacements.
Continue above it to obtain the signed expansion. Larger shifts
can cost more per step.

## Timing and coverage

Every third original column at the first row was tested at D equal
to 3 and 9. The two residues also matched independent GMP powers.
There were 1,898 composites, 36 direct prime proofs and two primes
proved with fallback witnesses. The rotation identity itself was
checked at every residue for Y equal to 3, 9 and 21.

For the first pair, use D equal to 9, 27 and 81. These are medians
of three timings in milliseconds of CPU time on one thread for both
residues, excluding the final short order checks. The two binary
loops and the rotation use Python control flow and GMP integers.

| Bits per label | GMP powers | Two binary loops | Rotation, width 8 | Low to high |
|---:|---:|---:|---:|---:|
| 626 | 0.095 | 0.253 | 0.366 | 0.484 |
| 1,876 | 2.124 | 3.460 | 5.992 | 9.186 |
| 5,627 | 42.827 | 55.444 | 94.801 | 150.055 |

The [modeled 50% prefix](grid_parallel_pelldiskmiddenserectsignsampleaudit.md) contains 1,755,013
single signs and 611,454 pairs. Even free simultaneous processing
of the second sign reduces 2,977,921 loops to 2,366,467, a 20.53%
decrease. The implementation here pays for the wider modulus.
Use the replay's `--timing` option to include the timing comparison.
