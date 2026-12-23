# Direct wheel compression of the GFN progression mask

## Protocol · December 21, 2026

The [equal-degree census](gfn_phi6.md#equal-degree-wheel-count)
suggests reducing the mask on the original family
before changing polynomials. Keep the
[existing segmented gate](gfn_progression_gate.cuh)
with 8,192 slots per block, odd primes below
8,192 and at most eight strikes per split row.
Take the 65,535 wheel and an agent's 15,015 and
255,255 suggestions. Include 105 as a small control.

Measure row visits and atomic OR operations separately.
Require identical survivors and a reduction above 50%
in both counts for the largest wheel. Validate arbitrary
starting phases, including the first and last strided
blocks, and short tails by literal divisibility.
Count total mask strikes exactly from \(2^{72}\)
through \(5\cdot2^{81}\) by inclusion-exclusion.
Check the independently calculated period averages
and quantify the share of screen time that would
have to improve to save .1% of the entire campaign.
Keep all Euler, join, proof and retry charges. Use
one low-priority CPU thread and no device work.

## Indexing the same positions

Use \(q=1+2^{24}k\), block width \(H=8192\).
For a squarefree wheel w made of old mask primes,
tabulate each \(0\le a<w\) satisfying
\(\gcd(1+2^{24}a,w)=1\). In a segment beginning at u
of length Hw, take one block per such residue. Its
first position is \(f=u+((a-u)\bmod w)\). Visit
\(k=f+wj\) for \(0\le j<H\), clipping at the
segment end. Every k surviving these wheel primes
occurs exactly once because the split is by its
unique residue. The rejected positions would
already have been struck in the old mask.

For any other old mask prime p, put
\(c_p=(-2^{24})^{-1}\bmod p\), \(v_p=w^{-1}\bmod p\).
Strike
\[
 j\equiv c_pv_p-(f\bmod p)v_p\pmod p .
\]
Take \(h_p=\lceil H/(8p)\rceil\) and split this
progression into \(h_p\) rows with stride \(p h_p\),
so each visits at most eight offsets. Store
\(c_p v_p\bmod p+ip\) with the modular reduction
applied before adding \(ip\), \(0\le i<h_p\).
Both this and \(v_p\) fit in 13 bits. Their packed
representation fits one original 32-bit row field.
The variable product is below \(2^{26}\).
This changes the first-strike arithmetic and block
order. It preserves the exact survivor set and hence
the Euler passes and subsequent deterministic joins
given full processing of the interval.

## Exact count over the high bands

Use the half-open k range
\([2^{48},5\cdot2^{57})\). There are 1,027 original
mask primes and 2,696 split rows. For full segments
the row-visit ratio is
\[
 \frac{\varphi(w)}{w}
 \frac{\sum_{p\nmid w} h_p}{2696}.
\]
The phase-averaged OR ratio replaces the row counts
by \(1/p\) and their corresponding total. For the
actual interval let \(C(d)\) count k with \(d\mid q\)
using its first residue and a difference of floors.
Then the exact number of strided OR operations is
\[
 \sum_{p\nmid w}\sum_{d\mid w}\mu(d)C(pd).
\]
All prime sums here range over the original mask.
This counts repeated strikes even when the bit
has already been set. Charge the last partial segment
a full set of mask rows. Its residual width exceeds
w in each case.

| Wheel | Blocks per full segment | Rows per block | Row visits vs original | ORs vs original |
| ---: | ---: | ---: | ---: | ---: |
| 105 | 48 | 2,002 | 33.946588% | 29.950196% |
| 65,535 | 32,768 | 2,084 | 38.650441% | 34.802088% |
| 15,015 | 5,760 | 1,829 | 26.025014% | 21.849658% |
| 255,255 | 92,160 | 1,768 | **23.677213%** | **19.481288%** |

The largest wheel reduces row visits from
237,050,034,024,087,552 to 56,126,841,506,611,200
and ORs from 1,412,414,491,157,288,286 to
275,156,528,647,707,004. These reductions are
4.2235× and 5.1331× in the respective operation
counts. The independent researcher reproduced the
full-period ratios. The first six odd primes give
the best counters under \(Hw<2^{31}\). A seventh
does not fit. Replacing a prime with a smaller
omitted one decreases \(\varphi(w)/w\) and removes
at least as many rows and more reciprocal mass.
Repeated factors cannot improve the counters.
With 16-bit offsets the analogous choice is 15,015,
requiring 11,520 table bytes. The 255,255 table
requires 368,640 bytes as 32-bit offsets.

The [host replay](gfn_strided_mask.py) compared
80,627 actual mask bits over twelve strided blocks
with direct gcd against the product of all 1,027
primes. It included nonaligned starts and final
lengths of 5,617, 2,559, 1,070 and 5,845. Literal
strike totals on four further 1,031-position
intervals agreed with inclusion-exclusion. These
checks validate the integer mapping and counts.
The CPU replay uses arbitrary-precision integers.

## Timing threshold

At the [slower paired price](gfn_warp_variants.md#price-sensitivity-after-the-failed-stability-check),
.1% of 125,907.976 T4-years is 125.908 years.
Spread across the specified high positions, the
net saving required is **5.516291 ns per raw k**.
Against the common 1,953.682-year screening and
selection charge this requires 6.444651% off that
charge. Under ideal linear scaling with row visits,
the affected work would need to consume at least
8.443940% of the original charge. Under OR scaling
alone the threshold is 8.003916%. The two counters
overlap in one mask stage. Do not add the savings.

The [prior measurements](gfn_progression.md#t4-receipts)
include Euler tests, full joins and transfers. A
strided block now compacts more survivors, and
tearing down the mask sooner can leave the Euler
work less balanced. Table indexing, first-strike
multiplication, partial blocks and replay all need
timing. Current credited total saving is zero.
Before any device run, compare survivor tails and
warp-level Euler work for both layouts on the same
small windows, and check the packed 32-bit arithmetic
against direct positions including every clipped
edge. Reprice only after a full matched measurement.

Run the [offline command](gfn_rank_visibility.md#reproduction-and-decision)
with gfn_strided_mask.py. The M4 run used .70 CPU /
.72 wall seconds, peak RSS 26,886,144 bytes. No GPU,
cloud work, or new physical primality tests.
