# Pruning the cyclic square on the screened grid

The [screened positive square](grid_parallel_pellpositivesquare.md) has
**4,788,331 requested outputs** on the positive grid. An output-pruned
radix-two inverse still visits all \(D=2^{332192833}\) frequencies and
exactly **\(D+2,895,538,977\)** butterflies. Every Fourier sample of the
screened input is nonzero. At least \(D-2^{34}\) of their squares are
pairwise distinct. The separate sparse row method also faces at least
\(2^{55,365,425}\) nonzero pairs at *each* requested position.

These counts apply to traversing the transform and enumerating exact
terms. A threshold-aware method could discard many terms at once.
In particular, every pair in the last bound is a wraparound that
contributes too little to decide compositeness.

## Inverse work and exact reuse

Write \(m=332192807,\ Q=2^m,\ A=2^{28},\ X=AQ,\ d=Q/4,\ D=Ad\).
A positive label \(N=1+rQ\) uses \(r=2+3t\) and index
\(d(sr\bmod A)\), with \(s=146812181\). Let \(c_b\) count occupied
classes modulo \(2^b\) among the surviving t. Multiplication by \(3s\)
and translation by \(2s\) preserve these counts. The [replay](grid_parallel_pellpruned.py)
reconstructed the [screened mask](grid_parallel_pellsquareband.py) and
folded its halves by bitwise OR.

| Bits b | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 to 28 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(c_b\) | 262,144 | 524,270 | 1,041,423 | 1,920,101 | 2,959,520 | 3,812,178 | 4,352,551 | 4,637,746 | 4,788,331 |

After \(\ell\) even/odd input splits of the inverse, each of the
\(2^\ell\) branches needs the same outputs reduced modulo \(D/2^\ell\).
The two signs of a butterfly share an index modulo \(D/2^{\ell+1}\).
A butterfly counts once even if only one sign is requested.
For \(\ell\ge28\) every branch requests just index zero. Hence the count is
\[
 \sum_{\ell=0}^{27}2^\ell c_{27-\ell}+D-A
 =3,163,974,433+D-A.
\]
The last \(D-A\) nodes can use additions alone. A full inverse would
take \(332192833\,D/2\) butterflies. This saving concerns the inverse
stage only.

In frequency form, let \(\widehat U\) be the unnormalized DFT of the
screened input. Group the squared samples by residue modulo A,
\[
 G_h=d^{-1}\sum_{b=0}^{d-1}\widehat U_{h+Ab}^2.
\]
The normalized A-point inverse of G gives exactly the coefficients of
\(U^2\) at multiples of d, since all frequencies in one group have the
same inverse phase there. This leaves the cost of producing G.

## Exact Fourier support

Rescale by the leading weight of U. For \(Y=18,021,848,737\) the first
code is 68. Exactly 2,582,651,679 integers \(Y<x<3\cdot2^{33}\)
are coprime to six. Each has weight one and occurs in the support.
All higher codes together have weight below
\[
 \sum_{j\ge1}2^{68+j}2^{-Kj}<2^{70-K},\qquad K=2^{24},
\]
since code \(68+j\) contains fewer than \(2^{68+j}\) integers.

At a root of order \(R\ge2\) dividing D, reduce the polynomial modulo
the cyclotomic \(Z^{R/2}+1\). Each coefficient is a difference of two
opposite folded coefficients. The leading count is odd, so at least one
of these differences has nonzero integer leading part. The tail cannot
erase it. Irreducibility over the rationals gives a nonzero value at
every primitive root of that order. The order-one sample is positive.

For \(R\ge2^{35}\) the leading representatives are distinct modulo \(2R\)
up to sign, since each x is below R. Equivalently their exponent indices
are distinct modulo \(R/2\). Let \(\zeta\) be any primitive R-th root.
If the square \(U(\zeta)^2\) had a nontrivial stabilizer in the
cyclotomic Galois group, the stabilizer would contain an involution,
as this group has power-of-two order. There are three possibilities.
Each would have to send \(U(\zeta)\) to itself or its negative.

* Sending \(\zeta\) to \(-\zeta\) changes the signs of odd powers only.
  The representatives 18,021,848,741 and 18,021,848,743 are 5 and 7
  modulo eight, respectively. Their indices are odd and even, so both
  global signs fail.
* Sending \(\zeta\) to either \(\zeta^{-1}\) or \(-\zeta^{-1}\)
  takes the first index to its negative modulo \(R/2\). Its inverse
  representative up to sign modulo \(2^{36}\) is 32,615,538,387,
  above the leading interval. A leading partner modulo \(2R\) would
  also have to match modulo \(2^{36}\).

In each case the difference at one reduced coefficient has leading
magnitude at least one, while the two tails together have weight below
one. Thus each squared sample has full orbit and degree \(R/2\).
Distinct orders in this range have distinct degrees. The orders
below \(2^{35}\) account for only \(2^{34}\) samples. This excludes
compression by literal equality across the large orders. Conjugacy
and symbolic formulas for whole group sums can still be used.

## Sparse row products

Write \(U(Z)=\sum_{a<d}Z^a U_a(Z^d)\). The polynomial of coefficients
spaced d apart in the cyclic square is exactly
\[
 U_0(W)^2+W\left(U_{d/2}(W)^2+
 2\sum_{a=1}^{d/2-1}U_a(W)U_{d-a}(W)\right)\pmod{W^A-1}.
\]
The index modulo d identifies x up to sign modulo Q. The screened
support \(Y<x<3X/(4Y)<Q/2\) puts at most one monomial in each row.
Thus every occupied opposite pair sends one product to one output.

For any chosen r, set \(u=(m-11)/3=110730932\). Take
\(0<v<2^{55365466}\), with \(v=0\bmod3\) and
\[
 v^3=2^{11}r-3\bmod 2^{39}.
\]
Cubing permutes odd residues of this power of two, so exactly one
class modulo \(3\cdot2^{39}\) qualifies. This gives at least
\(2^{55365425}\) choices. Put
\[
 a=2^u v,\quad x=1+a,\qquad y=1-a+a^2+3\cdot2^{3u}.
\]
Both x and y are coprime to six. Since \(a^2<Q/2048\), they satisfy
\(Y<x<y<Q/512<3X/(4Y)\), and \(4x^2<3X\) also allows the short input.
Now
\[
 xy=1+2^{3u}(v^3+3)+3\cdot2^{4u}v
 \equiv 1+rQ\pmod X
\]
because \(4u\ge m+28\). Each product exceeds X. Different v give
different smaller representatives x and hence different unordered
row pairs. This explains how the exact sum can be enormous in term
count while the decision depends only on products that pass the
[code threshold](grid_parallel_pellpositivesquare.md#why-two-leading-bits-suffice).

## Checks

The replay used six reduced grids. Over the integers all 480 projected
coefficients matched the full cyclic squares. Among 223 screened label
occurrences, the threshold agreed with FLINT on every decision including
105 prime occurrences. A separate exact transform modulo 65,537 compared
the grouped and pruned inverse against the full integer answers modulo
that prime and counted 77,509 inverse butterflies, matching the formula.
Cyclotomic reduction verified 76,416 nonzero Fourier samples and full
squared orbits for all 76,392 samples of order at least eight.
At \(m=335,\ A=256\) the first and last constructed pairs passed the
support and product checks for each of 256 positions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellpruned.py
~~~
