# How far do the visible prime-grid patterns carry?

On the [verified 5,997,837-position mask](grid_parallel_pelldiskmiddenserectwheel.md)
**every 17-column by 11-row patch contains pairwise coprime surviving
numbers**. The densest one has 38 survivors. Their proximity cannot
produce a shared prime divisor. Across the grid, two independent
power tables checked the only 328 possible larger prime divisors
that could occur at the short offsets defined below.

A separate calculation concerns using nearby divisibility reports to
choose the next candidate. For any fixed 10 by 7 patch, even an adaptive
ordering has **zero expected improvement** in the probability of
passing the fresh sieve, under the [independent random shift
model](grid_parallel_pelldiskmiddenserectcondition.md#an-adaptive-bound-that-allows-collisions).
Across the entire grid the same model limits the improvement after
14 reports to **less than 0.068%**. The probabilities refer to sieve
survival. The remaining labels have unknown primality.

[Replay](grid_parallel_pelldiskmiddenserectpatches.py) ·
[Input mask](grid_parallel_pelldiskmiddenserectwheel.bits)

## A dense patch of the actual grid

The first maximum for a 17 by 11 patch starts at zero-based
\((i,j)=(2901,1506)\). Columns increase to the right and rows down.
An X marks a remaining label. Dots are proven composites.

~~~text
.X..X..X..X.....X
X..X.XX..X.....X.
..........X.....X
................X
........X..XX....
.X..X.....X..X..X
....X..X..X......
X....XX.....X.X..
.......X..X.....X
.X..X............
..X...........XX.
~~~

Write \(n_{ij}=1+D16^i81^j,\ D=2^{166096406}3^{104795165}\).
For two different positions let \((a,b)\) be their displacement,
up to overall sign with \(a\ge0\) and \(b>0\) when \(a=0\). Put
\[
 U=2^a3^{\max(b,0)},\qquad V=3^{\max(-b,0)} .
\]
A common prime divisor p must divide
\[
 U^4-V^4=(U-V)(U+V)(U^2+V^2)
\]
by cancelling powers of two and three in the label difference. The
replay covers all 968 shifts with \(\max(U,V)<2^{32}\). The three
absolute factors each fit in 64 bits since \(U\le2^{31}\) for
negative b and otherwise \(V=1\), while \(V\le3^{20}\).
All factorizations were verified by multiplication and prime checks.

There are 501 distinct possible primes above \(2^{26}\). A label
is \(1+3t^2\), so any such divisor has a square root of minus three
and must be one modulo three. This leaves 328 primes. At each one
compare all column powers \(2^{166096406+4i}\) with all row powers
\(-3^{-104795165-4j}\). A second pass inverts both sides and uses
blocks of 128 instead of running recurrences. The only prime to hit
any label was 102,036,673. All 630 of its raw positions were already
cleared in the [earlier screen](grid_parallel_pelldiskmiddenserectsparse.md).

Thus no divisor is shared by any two survivors at these displacements.
For a width w and height h, the condition
\(2^{w-1}3^{h-1}<2^{32}\) suffices to include every displacement.
The largest area under this condition is \(17\cdot11=187\).
Larger actual patches can also have coprime survivors.

## Which shifts can never share a forbidden residue?

Now replace D by \(Dt\), keeping t equal to one at earlier screening
primes. At each fresh prime \(p>2^{26}\), draw t uniformly and
independently. The forbidden residues at two positions agree precisely
when p divides the fourth-power difference above. Coincidences are
possible for a shifted grid even where the fixed grid has no actual
common divisor.

For the following seven maximal patch shapes every placement has
distinct forbidden residues at every prime above the cutoff.
The 177 displacements involved have largest prime divisor 42,521,761.
The scan used an integral image modulo 256 to count all placements.
Each patch is smaller than 256, so subtraction of prefix sums gives
the exact count. The replay verifies the maxima at their reported
origins directly against packed row bits.

| Width × height | Most survivors | First origin | Placements with at least 15 survivors |
|---|---:|---|---:|
| 1 × 13 | 9 | (4615, 44) | 0 |
| 2 × 11 | 11 | (4615, 44) | 0 |
| 4 × 9 | 13 | (4615, 45) | 0 |
| 10 × 7 | 20 | (1144, 5392) | 15,353 |
| 13 × 4 | 17 | (2317, 3415) | 110 |
| 14 × 3 | 14 | (8028, 6296) | 0 |
| 20 × 1 | 10 | (3388, 6490) | 0 |

Together with the separate 17 by 11 calculation these cover 535,855,414
placements. The cutoff alone suffices for the seven shapes. For the
17 by 11 shape, the same zero-gain argument applies if t is also
fixed to one at all 501 additional primes.

To see maximality, every shape outside the seven bounds admits at
least one of these displacements. The replay checks \(16^a81^b=1\bmod p\),
primality of p, and that both the listed start and its translate
are in the saved mask. These are witnesses to repeated forbidden
residues for suitable t.

| Shift | Prime p | Start |
|---|---:|---|
| (0, 13) | 4,795,973,261 | (25, 2) |
| (1, −11) | 31,381,059,613 | (349, 12) |
| (2, 9) | 247,949,113 | (225, 1) |
| (4, 7) | 244,888,013 | (280, 0) |
| (10, 4) | 6,879,707,137 | (67, 0) |
| (13, −3) | 67,109,593 | (38, 4) |
| (14, 1) | 483,183,821 | (145, 0) |
| (20, 0) | 4,278,255,361 | (129, 1) |

At distinct forbidden residues, when previous probes reveal a hit
at p the next label is safe at p. If all h probes pass, the next
failure probability is \(1/(p-h)\). These conditional effects cancel
in expectation even with adaptive choices by the
[stopping argument](grid_parallel_pelldiskmiddenserectcondition.md#an-adaptive-bound-that-allows-collisions).
This requires a fixed patch and a final unseen choice within it.
For arbitrary choices across the rectangle, substituting \(Z=2^{26}\)
and 14 reports in the same bound gives the multiplier
\[
 \exp\!\left(\frac{14\cdot4\cdot8191\log6}{(Z-14)\log Z}\right)
 <1.000680.
\]

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectpatches.py
~~~
