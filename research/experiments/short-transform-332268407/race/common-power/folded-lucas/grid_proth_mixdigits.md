# Binary decimation of the two finite square products

At the cut \(t=166096417,\ L=2^t\), over **98.62%** of the
compatible low residues remain linearly independent in the weighted
[mixed score](grid_proth_mixearly.md). Keeping independent high indices
on the two sides takes more than \(2^{166096414}\) separable terms.
The negative progression alone already forces this bound. Both signs
can nevertheless share every compatible positive row.

The proof uses the actual caps on both square series. It extends the
[odd-square section method](grid_record_cartier13.md) to signed shifts,
multiple weights, finite caps and the collisions between the six series.
[Replay](grid_proth_mixdigits.py)

## The filter

Write \(B=2^{332192807}\). Then \(L^2=2^{27}B\), and the two caps
satisfy
\[
 N_+=6L^2-B+1,\qquad N_-=28L^2-10B-1.
\]
Use \(X\) with positive \(x^2\le2N_-\). The shifts \(e\) of \(Y_\sigma\)
and their weights are

| Sign | Variables | Shifts | Weights |
|---|---|---|---|
| \(+\) | positive j | \(16j^2,8j^2,-8j^2\) | 2, 3, 2 |
| \(-\) | positive odd u | \(3u^2,6u^2,-2u^2\) | 2, 3, 2 |

Each shift has \(|e|\le N_\sigma\). At targets congruent to \(\sigma\)
modulo L only its own shifts contribute by reduction modulo eight.

For each \(0\le r<L\) form a column \(X_r(a)\) by counting
\(x^2=La+r\). Form a row \(Y_{\sigma,r}(b)\) by counting shifts with
weight when \(e=Lb+\sigma-r\). This normalization includes the carry
and permits negative b. Define
\[
 H_\sigma(a,b)=\sum_r X_r(a)Y_{\sigma,r}(b),\qquad H=H_++H_- .
\]
Summing \(H_\sigma\) along \(a+b=(n-\sigma)/L\) gives the required
coefficient. A method preserving both outputs simultaneously must
also be able to produce their sum.

For every square residue r take one root \(L\le x<2L\). Its a block
contains exactly one square since the adjacent gaps exceed L. Thus
the matrix of X columns contains an identity minor. We can compute
the ranks directly on the corresponding rows of Y, including after
addition. This holds over any field.

## Full weights

Over the rationals, for either \(H_-\) or H,
\[
 \boxed{\quad
 5L/32-2\lceil L/928\rceil\ \le\ {\rm rank}\ \le\ 5L/32 .
 \quad}
\]
The upper bound also works for the two outputs stored side by side.
For the positive shifts r is one modulo eight. Negative shifts give
either the same class or four modulo eight. A square in the latter
class is four modulo 32. These give at most \(L/8+L/32\) rows.

First take negative-sign odd \(L<u<2L\) in the shifts \(-2u^2\)
and \(6u^2\). Their r values fill the classes 1 and 9 modulo 16,
respectively, since every residue one modulo eight is an odd square.
The negative exponents are distinct terms of \(-2y^2\), with y odd
for this sign and even for the other. Adjacent gaps exceed L.
The positive shifts \(6u^2\) are above the entire positive-sign cap
by more than L and below \(24L^2\). Each b block contains at most
one such term. A competing \(3v^2\) can only enter the rows four
modulo 32. Restricting to odd r therefore gives \(L/8\) pivots.

For the other rows use \(u=9L/4+3+16i,\ 0\le i<L/32\), with
\(e=3u^2\). These shifts lie strictly between \(15L^2\) and
\(23L^2\). They give every r four modulo 32 once. Indeed \(u=3\bmod16\)
and the difference of two such squares has valuation
\(5+\nu_2(i-i')\). Each b block contains one such shift and the only
possible competition is \(6v^2\) with v odd. A collision implies
\[
 |3u^2-6v^2|<L,\qquad
 |u-\sqrt2v|<\frac{L}{3(u+\sqrt2 v)}<1/13 .
\]
For the last inequality use \(\sqrt2v>u-1\) and \(u>9L/4\).
Two collisions j positions apart, with \(1\le j\le28\), require
\[
 |16j-2\sqrt2 h|<2/13,\qquad h=|v-v'|/2.
\]
The only possible pair is \(j=3,h=17\). The replay checks
\((208j-2)^2<2(26h)^2<(208j+2)^2\) for \(1\le h\le160\),
which covers this range. Three collisions among 29 consecutive
positions would require every pair to be three positions apart.
Discarding at most two per block leaves the stated number of pivots.
Each retained column in this second group has zero entries on the
odd rows, so the combined minor is triangular.

## Parity and exact overlap

In characteristic two the only surviving shifts are \(8j^2\) and
\(6u^2\). Let \(S(a)\) count square residues including zero modulo
\(2^a\). Classifying by the valuation of the square gives
\[
 S(a)=1+\sum_{i=0}^{\lfloor(a-1)/2\rfloor}
                   2^{\max(a-2i-3,0)} .
\]
For the actual even \(a=t-5\), \(S(a)=(L/64+4)/3\).
The binary ranks are exactly

| Output | Rank |
|---|---:|
| Positive | \(L/64+S(t-5)\) |
| Negative | \(L/16\) |
| Both | \(L/16+S(t-5)\) |

The negative pivots above now have no competing terms. Positive odd j
give \(r=57\bmod64\), already covered by the negative pivots.
Even j give \(r=1-32(j/2)^2\), disjoint from them. All positive
residues occur with \(L/4\le j<3L/4\) since translation by \(L/2\)
preserves the residue. Their shifts are below \(4.5L^2\), with gaps
above L. Projecting away the negative rows gives the extra pivots,
so adding the two signs saves exactly \(L/64\) rows relative to the
sum of their ranks. Parity here describes an intermediate filter.
The prime score uses the complete weighted count saturated at 30.

## Controls and scope

The replay used \(M=2t-3\) and scaled progressions of 24 labels per
cut. Each rank triple lists positive, negative and summed tables.

| t | Explicit pivots | Binary ranks | Ranks modulo 101 | Primes |
|---:|---:|---|---|---:|
| 6 | 10 | 3, 4, 6 | 5, 10, 10 | 7 |
| 7 | 20 | 4, 8, 10 | 9, 20, 20 | 7 |
| 8 | 40 | 7, 16, 19 | 15, 40, 40 | 9 |
| 9 | 80 | 12, 32, 36 | 29, 80, 80 | 4 |
| 10 | 159 | 23, 64, 71 | 55, 160, 160 | 4 |
| 11 | 320 | 44, 128, 140 | 109, 320, 320 | 5 |

At the first cut every filtered coefficient agreed with direct Laurent
multiplication. Across 144 labels, all decisions agreed with FLINT and
the separate Proth and Riesel criteria. This includes 36 primes.

The rank bounds apply to decompositions into sums of functions of a
times functions of b, including linear machines that separate the two
high words at this cut. Computing just the requested diagonal sums,
pruning by the final multiplier or processing both words interleaved
could avoid this representation. These controls give no measured
speedup for those operations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_mixdigits.py
~~~
