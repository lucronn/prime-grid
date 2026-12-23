# A cancellation in the ranks breaks after CRT lifting

The [five-wise sampler](grid_order_new_theta36_axisfive.md) has an exact
shortcut for the tag sums in 4,096 bins. Thirteen determinants of size
12 give all of them in about 7 ms on the [synthetic stream fixture](grid_order_new_theta36_axisstream.md).
The shortcut uses the 12 low bits of the rank. The CRT permutation
changes the pattern even at the second bit of the address.

| Full fixture, 33,554,431 occurrences | Tag XOR |
|---|---:|
| Every individual rank class modulo 4,096 | 1,061,094,275,225,354 |
| Every individual rank class modulo 2,048 | 0 |
| Address class 0 modulo 4 | 449,842,307,255,443 |
| Address class 2 modulo 4 | 449,842,307,255,443 |

The [replay](grid_order_new_theta36_axistags.py) checked each bin by
streaming the full fixture. All sampled addresses are even here. These
numbers count tags without consulting any primality bits. The required
[marked sum](grid_order_new_theta36_axisparity.md) still needs those bits
or another way to obtain their aggregate.

## Why the bins agree

Let \(n=2h+1\), \(K=\mathbf F_{2^n}\), and take all \(j\in K\).
The extra input \(j=0\) has zero tag. Each projected output bit is
\[
 z_i(j)=c_i+\operatorname{Tr}(a_i j+b_i j^3)
\]
by nondegeneracy of the trace pairing. Squaring is binary linear,
so this bit has Boolean degree at most two. The indicator of any
pattern on \(k\) projected bits is a product of \(k\) affine functions
of those bits. Multiply by either tag \(j\) or \(j^3\). For \(k<h\)
the degree is at most \(2k+2<n\), so every term omits at least one
input bit and sums to zero over the binary cube. This holds for any
Boolean function of degree below h in the output bits.

At \(k=h\), only the product of all h bits can contribute. Every
pattern has this product with coefficient one. Hence all bins have
the same tag XOR. Write \(B_s=(b_i^{2^s})_{i=1}^h\) and
\(A_s=(a_i^{2^s})_{i=1}^h\). The two field coordinates of that XOR are
\[
 W_1=\det(B_1,B_3,\ldots,B_{2h-1}),\qquad
 W_3=\sum_{\substack{s=2\\s\ {\rm even}}}^{2h}
 \det(B_2,B_4,\ldots,B_{s-2},A_s,B_{s+1},B_{s+3},\ldots,B_{2h-1}).
\]
An empty segment contributes no columns.

To see this, expand each trace in Frobenius powers. The sum of
\(j^e\) over K for positive e is one if \(2^n-1\mid e\) and zero
otherwise. Represent e by tokens on a cycle of n binary positions.
A linear term puts one token at s and a cubic term puts a pair at
\(s,s+1\). Carrying two tokens at one position to one token at its
successor preserves the residue and reduces the total. A positive
multiple of \(2^n-1\) must finish with exactly one token per position.

With the tag j at position zero, the only possible covering uses h
adjacent pairs starting at \(1,3,\ldots,2h-1\). With the tag \(j^3\)
at zero and one, using all h additional pairs would require exactly
one carry. The repeated position would have to precede an empty one.
Both pairs covering the repeated position would then also cover its
predecessor, giving a second repeated position. This is impossible.
The remaining possibility uses one singleton at an even s from 2
through \(2h\), with each side tiled by pairs. Summing over assignments
of the h chosen terms to the h rows gives a determinant in characteristic
two. The replay compared this formula with 992 bins over fields of
degrees 3, 5, 7, 9 and 11, including singular projections.

## Where the cancellation stops

In the full fixture, \(2^{18}\mid S\), so the low 12 bits survive
reduction of the 96-bit word modulo S. Write
\(P(t)=\sum_j (j,j^3)t^{z_j\bmod S}\) over binary coordinates.
Modulo \((t+1)^{4096}=t^{4096}+1\), the common nonzero bin sum W
gives
\[
 P(t)\equiv W(1+t+\cdots+t^{4095})=W(t+1)^{4095}.
\]
Thus the common root multiplicity at one is exactly 4,095. After
replacing the exponent by the CRT address, the last two table rows
give \(W'(1+t^2)=W'(t+1)^2\bmod (t+1)^4\) for nonzero \(W'\).
The address polynomial has multiplicity exactly two.

A Boolean selector using only the 12 rank bits can return only zero
or W as its weighted sum. On a reduced line with \(A=65661\), \(B=67\),
\(T=210\), \(S=48\), and \(n=9\), the analogous four-bit selector
missed the aggregate for 64 of 64 seeded matrices. This held for both
the common endpoint and the exact moving endpoint.

Grouping identical addresses also has little effect at \(37\#\).
Every rank has mass at most \(m=1/\varphi(37\#)+2^{-96}\).
For \(r=2^{25}-1\), five-wise independence gives at most
\(\binom r2m<510.095\) expected equal pairs. No nonempty set of at
most four tags can XOR to zero, by independence of the corresponding
columns with the leading bit added, including the zero input when
the set has odd size. Complete cancellation at any address therefore
requires a quintuple, of probability at most
\(\binom r5m^4<2.390\cdot10^{-13}\).

## A limit on low-degree predictors

Fix a line and let \(g(z)\) be the common-endpoint mark on the address
obtained by reducing the full 96-bit word z and applying the CRT map.
Write w for its density over all words. Under the
[line estimates and conditioning](grid_order_new_theta36_axisfive.md#extra-marks-and-final-bound)
at \(37\#\), with their \(a,C,e,T\), the mean density satisfies
\[
 \mathbf E w\le
 \frac{C((1+2^{-52})a+e)}{1-2^{-800}}+T2^{-96}
 <2.937\cdot10^{-8}.
\]
The numerator uses the single-prime upper bound and the per-address
extra-mark bound. Conditioning Z on the admissible line divides by
\(S\Pr(H\mid V)\ge T(1-2^{-800})/C\) for the sum over all T indices.
The last term allows for the incomplete final block of ranks.

A nonzero degree-at-most-d Boolean polynomial has density at least
\(2^{-d}\). Fix all variables outside a highest-degree monomial.
Its coefficient remains one, so each such restriction takes the value
one at least once. Consequently, if \(w<2^{-13}\), every nonzero
degree-at-most-12 predictor has Hamming error at least
\(2^{-12}-w>w\). Markov's inequality puts the probability of an
exception below 0.000241. On over 99.9759% of lines, zero is the
unique best predictor of that degree by this metric. The probability
that g is nonzero and exactly representable with degree at most 24
is bounded by \(2^{24}\mathbf E w<0.49262\). The weight argument works
for any bijection from ranks to survivors, even if selected separately
for each line. These bounds concern the full truth function on words.
A direct algorithm for the sampled aggregate could use a different
representation.
