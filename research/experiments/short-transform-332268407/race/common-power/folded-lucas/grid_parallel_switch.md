# An exact cyclic square for every Proth grid label

The [replay](grid_parallel_switch.py) runs a full repeated-square test with one
shared pair of transform plans per field. It checks **24,848 intermediate
states** in 256 tests with \(m=64\), including the 16 primes identified by
FLINT, and another 630 boundary and random inputs. The multiplier, digit
weights and arithmetic data still depend on each label. On the three
reduced cases matching the prize layout's transform-length ratios, the
packed transform took **1.34–1.64×** as long as a padded scalar transform
in Python.

## A shift that works indefinitely

Use the [product grid](grid_parallel_quotient.md),
\(W=2^m,\ h=u_xv_y,\ n=1+hW\). Represent \(3^e\) by
\(0\le Z<n\) with \(hZ\equiv3^e\bmod n\). Since \(h^{-1}=-W\bmod n\),
the initial state for \(e=0\) is \(n-W\). Read each bit \(b\) of the
desired exponent with \(Z'=3^b h Z^2\bmod n\). The final state must be
\(W\) for the Proth test to pass.

Write \(Z=A+tW,\ 0\le A<W,\ 0\le t\le h\). Then
\[
 h Z^2 \equiv h A^2-2tA-t^2W\pmod n.
\]
Only A needs the transform. The high digit t costs two short products and
a shift. For power-of-two \(4\le L\le m\), write
\(e_i=\lceil mi/L\rceil,\ A=\sum_{i<L} a_i2^{e_i}\) with
\(0\le a_i<2^{e_{i+1}-e_i}\). For each \(0\le k<L\), define
\[
 C_k =
 h\sum_{i+j=k}a_ia_j\,2^{e_i+e_j-e_k}
 -\sum_{i+j=k+L}a_ia_j\,2^{e_i+e_j-e_k-m}.
\]
All exponents in these two sums are zero or one. Thus
\(\sum C_k 2^{e_k}\equiv hA^2\bmod n\), and
\(|C_k|<2hL\,2^{2\lceil m/L\rceil}\).

After subtracting the two top-digit terms and multiplying by \(3^b\), write
the resulting signed integer as \(r+W(qh+d)\) with \(0\le r<W,\ 0\le d<h\).
Then \(r+Wd-q\) is the new state modulo n. The exponents \(e_i\) are distinct
and below m, so \(\sum_{i<L}2^{e_i}<W\). Hence
\[
 |q|\le 3(2L\,2^{2\lceil m/L\rceil}+2+h)+1.
\]
This is less than n in the tested and prize layouts. At most one addition
or subtraction of n restores the required range. The resulting state has
exactly the original input format.

## Sharing the two transform plans

Use the two primes
\(p=2^{61}-1,\ q=2^{61}-5\cdot 2^{28}-1\).
In either field, denoted here by \(F_p\), we have \(p=3\bmod4\)
and \(L\mid p+1\) for the lengths used. Let \(a=-1/(Wh)\)
in this field. There is a sign \(c\in\{1,-1\}\) such that \(ca\)
is a square. The square subgroup has odd order, so
\[
 r=(ca)^{L^{-1}\bmod ((p-1)/2)},\qquad r^L=ca.
\]
Apply this formula independently to \(-1/W,\ 1/u_x,\ 1/v_y\).
The three roots and signs multiply. This gives all one million labels
from 2,049 root/sign pairs per field.

Define \(w_i=2^{e_i}r^i\) and square the polynomial
\(\sum w_i a_i z^i\) modulo \(z^L-c\). Multiply coefficient k by
\(h/w_k\) to recover \(C_k\bmod p\). Indeed a wrapped term contributes
\(hcr^L=-1/W\), which implements the second sum above. Only the sign
distinguishes cyclic and negacyclic plans.

To implement each square, use \(F_p[i]\) with \(i^2=-1\) and a primitive
L-th root \(\xi\) in the norm-one subgroup of order \(p+1\). Set
\(c=(-1)^s,\ z_j=\xi^{2j+s}\) for \(0\le j<L/2\).
Write the polynomial as \(E(z^2)+zO(z^2)\). One packed transform of
length \(L/2\) yields \(U_j=E(z_j)+iO(z_j)\). The conjugate of
\(U_{-j-s\bmod L/2}\) gives \(E(z_j)-iO(z_j)\) since
\(\bar z_j=z_j^{-1}\). Use these to compute
\[
 E(z_j)^2+z_jO(z_j)^2+i\,2E(z_j)O(z_j)
\]
and invert the packed transform. Real and imaginary coefficients supply
the even and odd output positions. Centered reconstruction using both
fields recovers the signed integer coefficients exactly.

## Prize-size layout check

At \(m=332192810,\ L=2^{24}\) the widest digit has 20 bits, the
coefficient bound has 107 bits, and the product of the fields has
122 bits. The replay checks primality of the fields, the transform
roots, all row and column root/sign factors, and these size bounds. The
counts below cover the original unscreened grid.

| Field | Cyclic | Negacyclic |
|---|---:|---:|
| p | 524,368 | 524,208 |
| q | 524,864 | 523,712 |

A competing plan fits all of Z in L ordinary 20-bit digits. One field
\(p_0=2^{64}-2^{32}+1\) suffices because
\(L(2^{20}-1)^2<p_0\) and \(2L\mid p_0-1\). This plan squares Z with
a padded length-\(2L\) transform, then folds the high half at bit m.
For one forward and one inverse transform per field, the packed plan
uses \(2(L/2)\log_2(L/2)=23L\) extension-field butterflies versus
\(2L\log_2(2L)=50L\) base-field butterflies. An extension multiplication
in this replay uses four base products, or three with a standard
rearrangement. Both plans have further work outside the butterflies.
These counts provide no prize-size speed estimate.

## Measurements

The reference implementations use Python for both transforms and a
separate native FLINT full modular square as a control. CPU microseconds
per step below are medians of five groups of five steps on one low-priority
thread, with plans prepared before timing. Each group starts from the same
random state for a given width and checks all three final residues.
The final three rows have 32-bit packed input digits, causing a jump in the
padded transform length. The first three have 20-bit packed input digits.

| m | Packed length in each of two fields | Padded length | Packed µs | Padded µs | FLINT µs |
|---:|---:|---:|---:|---:|---:|
| 1,274 | 32 | 128 | 404.2 | 247.2 | 0.80 |
| 5,098 | 128 | 512 | 1,916.0 | 1,271.6 | 6.20 |
| 20,474 | 512 | 2,048 | 9,328.0 | 6,972.6 | 38.20 |
| 2,034 | 32 | 256 | 427.4 | 579.4 | 2.40 |
| 8,154 | 128 | 1,024 | 2,063.8 | 2,832.4 | 11.20 |
| 32,758 | 512 | 4,096 | 9,861.2 | 16,234.2 | 79.60 |

The edge checks use \(m=126,254,510,1022,2034\), nine labels spanning the
grid at each width, both exponent-bit multipliers, six boundary states
and one random state. They cover all four sign combinations across the
two fields. The Python code reconstructs integers by explicit shifts for
these reduced tests. A prize-size implementation would need linear carry
passes, native transforms and separate benchmarking. The construction
shares roots, schedules and digit boundaries across labels. Each label
still needs its own transform pair per field at every exponent bit.
