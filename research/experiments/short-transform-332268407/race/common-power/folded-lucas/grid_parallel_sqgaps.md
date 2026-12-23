# A product test for repeated spacing on the exponent grid

Of the [7,146,230 earlier survivors](grid_parallel_sqlines.md), **56 more are provably composite**. For each of the **7,146,174 left**, its label is coprime to every other original label within 180 positions in r, including positions already screened out. This certifies 174,600,842 pairs in which both positions remain open. The test covers all 9,431,548,470 such pairs on the original grid by checking their possible common factors.

The scan uses an entire gap as a modulus and works even when its factorization is unknown. The gap stage took 12.04 and 12.17 CPU seconds in two runs starting with the saved earlier mask and 32.15 CPU seconds in the full replay, each on one low-priority thread. The incremental reduction was 0.000784%. The [model for a perfect shared-factor screen](grid_parallel_sqallhits.md) and the [unconditional LCM bound](grid_parallel_sqlcm.md) address the scope for larger gains.

[Program](grid_parallel_sqgaps.py) · [Saved candidate bitmap](grid_parallel_sqgaps.bits)

## Reducing a pair to its spacing

Use \(R=52{,}397{,}582,\ H=83{,}048{,}203,\ \beta=(\log_2 3-1)/2\). For \(1\le r\le R\), put \(k=\lfloor\beta r\rfloor,\ v=H-r-2k\). The balanced labels have the exact expression
\[
 N_r=1+36(3^r2^v)^4=1+C A^r B^k,\qquad
 C=36\cdot2^{4H},\qquad A=81/16,\qquad B=2^{-8}.
\]
For any two positions differing by s the change t in k is either \(\lfloor\beta s\rfloor\) or one more. At a common divisor, both \(CA^rB^k\) values are minus one and every denominator is invertible. Thus every common divisor divides
\[
                 F_{s,t}=|3^{4s}-2^{4s+8t}|.
\]
For each of the 360 possibilities with \(1\le s\le180\) remove all powers of primes up to 32 million using a primorial and gcds. The previous screen has ruled out every such prime. This leaves 334 nontrivial moduli f. Every remaining f is much smaller than a label. A factor found in any f certifies compositeness even when the partner position is outside the grid.

## One geometric progression per gap

Let \(m=\gcd(s,t),\ (a,b)=(s/m,t/m)\), and choose \(x,y\) with \(ay-bx=1\). Write
\[
 (r,k)=j(a,b)+d(x,y),\qquad d=ak-br,\qquad
 J=A^aB^b,\quad W=A^xB^y.
\]
Then \(J^m=1\bmod f\). If a divisor of f divides a label on this line, it divides
\[
                         1-(-C)^m (W^m)^d.
\]
This implication holds for the complete gcd of f and the label, so refining the possible hits against the original N preserves repeated factors. Taking the m-th power can create extra matches. The original divisibility test resolves them.

The [earlier rounding bound](grid_parallel_sqprimitive.md) gives \(L=5395326771760153551,\ S=2^{64}\), with \(L/S<\beta<(L+1)/S\). Two exact Euclidean floor sums agree on the endpoint choices for every \(1\le r\le R\). Use \(\delta=aL-bS\). At fixed d the conditions are
\[
 1\le r\le R,\qquad Sd\le\delta r\le Sd+a(S-1),\qquad r=xd\bmod a .
\]
They determine an interval and a single progression within it. The outer interval of line numbers runs from
\(\lceil(\min(\delta,\delta R)-a(S-1))/S\rceil\) through
\(\lfloor\max(\delta,\delta R)/S\rfloor\).

## Computing the products

For a run of n consecutive d, absorb the starting offset into h and put \(q=W^m\). Use width \(u=\lfloor\sqrt n\rfloor\) and \(\lceil n/u\rceil\) rows. The factors are \(1-hq^i\) for \(0\le i<n\). Build the polynomial
\[
 P_u(X)=\prod_{i=0}^{u-1}(1-hq^i X)
\]
by doubling \(P_{2b}(X)=P_b(X)P_b(q^bX)\) and appending a final linear factor for odd lengths. Put \(w=q^u,\ T(i)=i(i-1)/2\). The row products are \(P_u(w^j)\). Using \(T(j-i)=T(j)+T(i+1)-ij\), one polynomial convolution gives
\[
 \sum_i [X^i]P_u(X)\ w^{T(i+1)} w^{-T(j-i)}
                  =w^{-T(j)}P_u(w^j).
\]
The multiplier is a unit, so every gcd with f is preserved. In a positive row, descend to individual line numbers and then to their actual grid positions. Ignore padding beyond the final d.

The calculation covered 6,393,237,238 line numbers using 2,643,715 summed widths and row counts. There were 531 positive line numbers and 907 gap incidences including repeats and earlier strikes. Independent direct substitution verified all 56 new exclusions. A second pass using the original 16,288 strips at all 24 newly useful primes produced exactly the same set. The largest was **3,465,820,873** at \(r=26{,}010{,}049\).

Controls checked 255 convolution outputs against direct products and a [separate geometric evaluator](grid_radial_chirp.py). All 12,450 reduced grid gcds agreed with direct integer calculations, including 1,658 nontrivial gcds.

## Reusing the result

The saved bitmap is 6,549,698 bytes in ascending r. Bit \(r-1\), least significant bit first in each byte, is one for an unresolved position. The two halves contain 3,572,296 and 3,573,878 positions. Its SHA-256 is
~~~text
f0be51175ba247ea29887eef653f63eb01ef7b3a10ff21ce3634156ddedbe235
~~~

Load it without repeating the sieves.

~~~python
from grid_parallel_sqgaps import survivor_flags
import numpy as np

positions = np.flatnonzero(survivor_flags()) + 1
~~~

The full replay reconstructs the earlier screens from the installed grid, sets bit 3 of the old byte mask for fresh exclusions, and compares the packed result byte for byte. The SHA-256 of the full row-major byte mask is
~~~text
63da2ec717892a1cd355d444d070c9bf058000ee8977d3fd547faae7ef77cf9f
~~~

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqgaps.py
~~~
