# Bounded-memory evaluation of the two-base grid

The [blocked calculation](principal_coset_block.py) matched the [original grid](principal_coset_grid.md) in all 900 checks. On the largest timing sample the fastest block size cut the CPU time from 89.28 to 52.57 ms. At prize size the calculation would still move far too much data. No prize candidate was eliminated by these checks.

## How to reuse a short convolution

Use A and B from the grid and let \(T(t)=t(t-1)/2\). For \(i=0\), replace the product over \(j=\pm1,\ldots,\pm k\) by \(\prod_{j=1}^k(1-B^j)^2\). The ratio is a unit since B is a unit. Split the positive rows and the columns \(-k,\ldots,k\) into intervals of length at most W. In a tile starting at row u and column v with d rows, put
\[
 P_d(X)=\prod_{t=0}^{d-1}(1-A^tX)=\sum_{i=0}^d c_i X^i,\qquad
 z=A^uB^v .
\]
Multiply the polynomial with coefficients \(c_i z^i B^{-T(i)}\) at positions \(d-i\) by the common kernel with coefficients \(B^{T(j)}\) at positions \(0\le j\le2W-1\). At position \(d+s\) the result is
\[
 \sum_i c_i z^i B^{T(i+s)-T(i)}= B^{T(s)}P_d(zB^s).
\]
Accumulate these coefficients for the actual columns of the tile. All extra factors are units, so this preserves the gcd even for repeated prime factors. Advance by a full column tile by multiplying each scaled coefficient by \(B^{Wi}\). The kernel can be shortened when the total row or column count is smaller than W. All full row slabs share one \(P_W\).

## Checks and cost

The replay used 18 small exponents, 10 rectangles each including empty axes, and widths 1, 3, 8, 13 and 64. It compared every selected coefficient with direct multiplication and every gcd with the full calculation. It recorded 570 unit gcds, 285 proper gcds and 45 full gcds. The run took 2.35 user CPU seconds and peaked at 52,346,880 bytes of resident memory. Median CPU times in milliseconds over three trials follow.

| p | h | k | Full | W=16 | W=32 | W=64 | W=128 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 521 | 163 | 111 | 3.880 | 4.892 | 3.482 | 3.317 | 3.822 |
| 1,279 | 384 | 256 | 28.152 | 57.894 | 40.257 | 26.635 | 26.999 |
| 2,203 | 384 | 256 | 89.282 | 145.631 | 84.984 | 61.016 | 52.566 |

For \(p=332268407,\ h=104818515,\ k=71550047\), one p-bit slot takes about 41.53 MB. With full tiles the two polynomial inputs and their product have \(W+1,\ 2W,\ 3W\) dense slots respectively. The storage column prices only those slots at p bits per slot. Working arrays, allocator overhead and multiplication workspace add to this estimate.

Assume each of the \(\lceil h/W\rceil(2k+1)\) selected coefficients is written once to external memory at a sustained 320 decimal GB/s. This counts neither reads nor arithmetic. A fused algorithm that avoids materializing coefficients would need its own cost model.

| W | Three arrays, GB | Selected coefficients | Days just for writes | Multiple of [20.386 s](../../broad-screen/cuda/summary.json) |
|---:|---:|---:|---:|---:|
| 16 | 4.03 | 937,471,332,160,010 | 1,408,294 | 5,968,577,730 |
| 32 | 8.02 | 468,735,666,080,005 | 704,147 | 2,984,288,865 |
| 64 | 15.99 | 234,367,904,590,050 | 352,074 | 1,492,144,888 |
| 128 | 31.94 | 117,183,952,295,025 | 176,037 | 746,072,444 |
| 256 | 63.84 | 58,592,047,697,560 | 88,019 | 373,036,678 |

The full rectangle guarantees coverage through 82-bit factors. Even a fast implementation of that screen would still need to address surviving composites. The [constant-space walk](principal_coset_walk.md) measures a separate approach that avoids the dense polynomials.
