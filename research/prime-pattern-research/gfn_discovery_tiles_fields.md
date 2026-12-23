# Narrow fields for generalized Fermat transform tiles

## Supply at the retained endpoint · December 21, 2026

Use \(n=2^{21}, B=896520550016,C=B^4\) from the
[retained grid](gfn_carry_mid_fields.md#guard). The
[all-half floor](gfn_packing_floor.md#a-fixed-input-rules-out-undersized-lifts)
requires \(Q>\sqrt n(C/2-1)^2\), or over 326.144 bits.
Use \(Q\ge5443C^2\), 330.055 bits rounded, as the working
[coefficient threshold](gfn_skip_scale_split.md#short-projections-and-unique-lift).
This checks the product size only. A new basis requires its own
scale, carry, guard, projection, alarm and restart analysis.

With a direct terminal of length d, the outer scalar NTT needs
a root of order \(2n/d\). Enumerating every prime \(q<2^{24}\)
equal to one modulo that order gives 2, 4, 10 and 20 primes at
caps 4, 8, 16 and 32. The first three total only 46.508, 92.722
and 229.873 bits respectively. The 14 largest at cap 32 total
328.965 bits. Letting prime fields be replaced by extensions
does not increase the CRT contribution of each characteristic.

As a generous comparison, also allow \(-1\) modulo the order.
The smallest irreducible degree of \(X^n+1\) is the orbit size
of a primitive \(2n\)-th root under Frobenius, i.e.
\(\operatorname{ord}_{2n} q\). For \(q\equiv1\bmod4\)
this is \(\max(1,2n/2^{v_2(q-1)})\). For \(q\equiv3\bmod4\)
use \(\max(2,2n/2^{v_2(q+1)})\). This follows by squaring,
since each further square after the first raises the valuation
of the difference from one by exactly one. The conjugate comparison
grants the same cost as native binomials for each dense square in
that degree. It omits any extra transform or reduction work.

### Direct square cost with mixed terminal lengths

For unrolled symmetric schoolbook squares count
\(n\sum_q(d_q+1)/2\) products before wrap, scaling and reduction.
The [checker](gfn_discovery_tiles_fields.py) maximizes Q at each
integer cost \(\sum(d_q+1)\) by including or skipping each field.
A first feasible prefix bounds the necessary costs. An omitted degree
plus the cheapest possible companions already exceeds the optimum,
using the minimum field count from the bit threshold. Layers count
\(\sum\log_2(n/d_q)\) in one direction. MiB refers to one ideal
byte-packed image of n coefficients per field.

| Basis | Largest d | Fields | Direct products | Layers | MiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Current octets](gfn_skip_layers.md#signed-range-certificate) | 8 | 11 | 103,809,024 | 198 | 88 |
| 24-bit native | 32 | 15 | 309,329,920 | 256 | 90 |
| 24-bit with conjugates | 16 | 15 | 202,375,168 | 265 | 90 |
| 16-bit native | 8,192 | 23 | 122,967,556,096 | 207 | 92 |
| 16-bit with conjugates | 4,096 | 22 | 66,595,061,760 | 215 | 88 |
| Eight retained wide octets and four narrow fields | 8 | 12 | 104,857,600 | 218 | 88 |

The last row uses the eight largest production fields plus all
four native narrow fields at cap eight. These four have shortest
degrees 4, 4, 8, 8. Even ten copies of the largest production
modulus and an ideal 24-bit field would fall below the all-half
floor. That hybrid needs at least one extra field when the other
moduli stay within the production cap.

At the weaker all-half threshold, native 24-bit and 16-bit
minima are still 291,504,128 and 114,376,572,928 products.
The direct terminal's last coefficient has d unwrapped terms.
Taking each centered input at its positive maximum attains
\(d\lfloor q/2\rfloor^2\). This alone requires up to 52 and
44 signed bits respectively on the native working bases.

The [two rectangular conversions](gfn_skip_scale_split.md#two-rectangular-residue-conversions)
with s first and t second fields cost
\(t\lceil s/2\rceil+s\lceil(t+1)/2\rceil\) paired wide
products per position for their main matrices. At 6+5, 8+7,
12+11 and 6+6 this gives 33, 60, 138 and 42 respectively.
These are illustrative split counts. Even one narrow prime
breaks the old signed 32-bit reciprocal weight \([2^{60}/q]\).
The 24-bit native image rises to 120 MiB if stored as full
words. A separate full read and write of the packed 90 MiB
image would cost 0.590 ms at 320 GB/s before addressing,
shuffles and cache effects. That is a charge per such pass.

### Cancelling weights inside byte tiles

Give each scalar Fourier tile arbitrary nonzero row and column
scales, including twists before and after the tile. Relax every
signed weight to magnitude at most 128. This covers a single
matrix of short field representatives, with multiple jobs as
independent data columns. Wider weights, extra additions or
separate diagonal operations can evade this test.

Let \(D=\{\pm a/b:1\le a,b\le128\}\) in the field,
\(i^2=-1\), \(T=D\cap iD\). Ratios between adjacent rows
of a four-point Fourier matrix run through \(t i^j\).
Thus \(T\ne\emptyset\) is necessary. Conversely, if t and
it have short representatives \(c/a,d/b\), use row scales
\(1,t,1,t\) and column scales \(a,b,a,b\). The resulting
rows use only \(\pm a,\pm b,\pm c,\pm d\). For 14 of the
20 native fields through d=32 the checker finds an actual
signed-byte witness whose absolute row sums times
\(\lfloor q/2\rfloor\) fit signed 32 bits. The other six
fail even the relaxed test. The 14 together total only
316.875 bits. For eight points a primitive eighth root z
requires t and zt both in T. All twenty fail.

For two adjacent radix-four stages put \(w\) of order 16,
\(i=w^4\). Decompose input index \(c+4d\) and output
\(a+4b\). The kernel is \(w^{ac}i^{ad+bc}\). At their
interface the four-by-four link weights \(w^{ac}\) must
factor as row scales of the first tiles times column scales
of the second, allowing additional separable row and column
factors. Each opposite-parity row ratio in a first tile
and column ratio in a second lies in T by the same test.
Hence an uncorrected rectangle with opposite parities on
both axes requires \(w^{(a-a')(c-c')}\in T^4\), a product
of four members of T. Inversion and multiplication by i
preserve T, so this requires \(w\in T^4\).

Only 786433 and 1179649 pass this necessary test. For the
others each of 16 opposite-parity rectangles needs a changed
link if both tiles use single byte weights. A link belongs
to four rectangles. At least four of the sixteen links must
therefore have extra corrections or the tile model must change.
Inverting roots leaves the obstruction intact.

### A short terminal coefficient is possible

With \(X^d=w\), replace X by \(zY\) and \(Y^d=t\).
It suffices that \(w/t=z^d\). For these twenty fields the
map \(x\mapsto x^{(q-1)/d}\) sends the required primitive
order \(2n/d\) roots onto exactly the primitive d-th roots.
Equality of codes is equivalent to the existence of z.
Sixteen fields cover all their classes by \(1\le t\le127\).
A 15-field basis covers them with \(t\le107\), attains
347.090 bits and preserves the 309,329,920 direct products.
The unreduced coefficient magnitude is bounded by
\((1+(d-1)t)\lfloor q/2\rfloor^2<2^{63}\).

Standalone conversion scales each terminal input by \(z^j\)
and output by \(z^{-j}\). Skipping index zero still charges
57,540,608 modular scalings per square. Absorbing them into
neighboring tiles would need compatible weights. No measured
device or campaign saving follows from this cancellation.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u gfn_discovery_tiles_fields.py
~~~

The M4 run used .15 CPU seconds, .17 elapsed and 20,791,296
bytes peak RSS. Including all supply, compatibility and twist
pilots, about 1.44 CPU seconds and 28,442,624 bytes peak.
No accelerator, cloud or target primality run.
