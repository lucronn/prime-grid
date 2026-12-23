# One sweep for both weighted lines

The [two-line calculation](grid_order_new_theta36_circle.md) admits a shared
cutoff and a single lookup per first coordinate. In a seven-run comparison
over 45 million reduced labels, median CPU time fell from 77.988 to
35.664 ms. The word was 0x1976583454a55, which
[decodes to no candidate](grid_order_new_theta36_spacing.py) on this dense
example. The dense partner table still has d entries. This change gives
no feasible prize-size extraction.

## Reweight at insertion

For any starts \(0\le k_j<d\) and common length L, set
\(T_j=k_j+(L-1)d\) and \(T=\max_j T_j\). Every next address
\(k_j+Ld\) exceeds T, so the cutoff \(a+b\le T\) works for all
lines simultaneously, even when starts coincide. Use
\[
 a=(x^2-1)/24,\qquad b=(y^2-1)/2
\]
for positive x coprime to six and positive odd y. Descend in x, inserting
each b once when it first satisfies the common cutoff. For \(r=b\bmod d\)
and line j, XOR the following tag into the indicated location.
\[
 H[(k_j-r)\bmod d]\mathrel{+{=}}
 u^{jL+\lfloor b/d\rfloor+[r>k_j]}.
\]
Indeed, for a matching a, its residue plus r equals \(k_j\) or
\(k_j+d\), with the second case precisely \(r>k_j\). Thus the desired
word is the running sum of \(u^{\lfloor a/d\rfloor}H[a\bmod d]\),
reading H at each current cutoff. The decreasing exponents permit
Horner evaluation. The [native code](grid_order_new_theta36_symmetry.cpp)
tracks two powers as y increases and skips multiples of three when
stepping x. For more lines the insertion cost grows with their count.

Integer linear symmetries of \(x^2+12y^2\) alone cannot further identify
distinct positive pairs. A preserving matrix must send \((1,0)\) to
an integral vector of norm one, hence to \((\pm1,0)\). Orthogonality
and norm twelve then force \((0,1)\) to map to \((0,\pm1)\).
This argument concerns the full integer lattice.

## Reduced controls

The [replay](grid_order_new_theta36_symmetry.py) compares the old two
prefixes and the new shared table against the independent segmented
divisor sieve. All 1,024 small cases passed, including equal starts,
reversed starts, unit stride, length one and starts separated by \(d-1\).
The larger tests use the original reduced \(q=131071,\ d=7q\) inputs.
Times are single-thread CPU medians in milliseconds over seven trials
alternating which reader ran first. Ratios include the loop changes.

| Labels | Two prefixes | Shared table | Ratio |
|---:|---:|---:|---:|
| 131,072 | 2.456 | 0.956 | 2.569× |
| 2,097,152 | 10.711 | 4.411 | 2.428× |
| 45,000,000 | 77.988 | 35.664 | 2.187× |

At full size \(d>2^{332192810}/12\). Either reader requires exponential
space for the dense array and visits on the order of \(\sqrt{T}\)
coordinates. The timing comparison applies to these reduced readers
only. Both the weighted answer and the conditions for successful decoding
are identical.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_symmetry.py
~~~
