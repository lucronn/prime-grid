# Predicting the last pixel from two parts of the index

I split the binary index of the [mirror test](proth_interval_mirror.md)
between rows and columns. Each pixel gives one yes or no answer. A
short sum of row features times column features could store a grid
compactly and evaluate individual entries quickly. The required rank
is large even for an approximation measured across the grid.

On the [center diagonal](grid_proth_diagonal.md), \(23,068,673\) is prime
and \(10,485,761\) is composite. Both have \(m=21\). Use \(H=55\), a
common odd multiple of their respective multipliers 11 and 5. For these
two controls set \(T=1\) and
\[
  M_{uv}=[\, [3^{-55(1+u+256v)}]_n +1-n=0\bmod q\,],
  \qquad 0\le u<256,\quad 0\le v<4096 .
\]
The inner brackets give least residues. The final corner uses the actual
common exponent \(55\cdot2^{20}\). Its bit is one for the prime and zero
for the composite at all three tested widths. The [replay](grid_proth_split.py)
checked every transition by multiplication in the opposite direction.

| Number | \(q\) | Matched cells | Energy retained at rank 16 | Rank for half relative RMS error |
|---|---:|---:|---:|---:|
| 23,068,673 | 3 | 349,725 | 39.4% | 134 |
| 23,068,673 | 27 | 38,868 | 12.6% | 165 |
| 23,068,673 | 81 | 12,769 | 10.6% | 164 |
| 10,485,761 | 3 | 343,715 | 39.6% | 131 |
| 10,485,761 | 27 | 38,231 | 13.6% | 161 |
| 10,485,761 | 81 | 12,741 | 11.7% | 159 |

The sum of squared singular values is the energy. Keeping the largest
values gives the optimal approximation at each rank. The table uses
the raw bits. The proof below also allows subtracting the known mean.
The small controls, 576 direct checks of a Fourier identity at 40,961
and the exponent arithmetic took 0.13 CPU seconds in one run.

## A finite bound for each actual prime

Suppose a surviving label is a prime \(p\). Put
\(m=186964201,\ H=L^2,\ q=3^{28},\ b=3^{-H}\bmod p\) using the
[interval](proth_binary_interval.md). The prime condition gives
\(b^{2^{m-1}}=-1\), so \(b\) has order \(2^m\). Use any admissible
\(0<T<p/2\) from the mirror test. Set
\[
 R=2^{13911800},\quad C=2^{173052400},\quad RC=2^{m-1}.
\]
For \(z\in\mathbf F_p\), let \(w(z)\) indicate that its least residue
equals \(p-T\bmod q\). Put \(\tau=p^{-1}\sum_z w(z)\), \(f=w-\tau\).
Consider the real matrix
\[
       M_{uv}=f(T b^{1+u+Rv}),\qquad 0\le u<R,\quad0\le v<C .
\]
Together the entries cover the entire range from the first odd-part
power through the final exponent. The last entry uses \(E=2^{m-1}H\).
Any real or complex rank-\(r\) approximation with Frobenius error at most
\(\|M\|_F/2\) must have **\(r>2^{13911690}\)**. This applies to a sum
of products of arbitrary functions of the two index parts. It leaves open
algorithms targeting only the last corner, aggregating different labels
directly, or using other nonlinear forms of compression.

### Row correlations

Use normalized additive Fourier coefficients on \(\mathbf F_p\).
The ones of \(w\) form an arithmetic progression with invertible step
\(q\). Hence \(\|\widehat f\|_1\le B=2+\log p<2^{28}\).
Indeed, after permuting frequencies by the step, each nonzero frequency
with representative \(|a|\le p/2\) is bounded by \(1/(2|a|)\) by the
geometric sum. Also \(|\tau-1/q|\le1/p\).

Define \(G=MM^*/C\), and the comparison matrix
\[
    K_{uj}=\mathbb E_{z\in\mathbf F_p} f(b^u z)f(b^j z).
\]
In \(K\) a pair of nonzero frequencies \(a,d\) survives only when
\(a b^u+d b^j=0\). At fixed \(u,a,d\) there is at most one such \(j\).
Consequently every absolute row sum is at most \(B^2\), which bounds
the spectral norm by symmetry.

The entries of \(G\) average the same products over
\(z=Tb(b^R)^v\) with \(0\le v<C\). This is half the orbit of \(b^R\).
For any nonzero \(a\), the sum of \(\exp(2\pi i az/p)\) over this
half has absolute value at most \(B\sqrt p\). Expand the half-interval
indicator on \(\mathbb Z/(2C)\), with Fourier absolute sum at most
\(2+\log(2C)\le B\) by the same geometric estimate. Every complete
twisted sum on the subgroup has magnitude at most \(\sqrt p\). To see
this, extend its character in all ways to the multiplicative group.
Averaging their Gauss sums gives the subgroup sum. The trivial character
contributes magnitude one and the others have magnitude \(\sqrt p\),
by expanding the squared magnitude and grouping by the ratio.

Each product in the definition of \(K\) has Fourier absolute sum at most
\(B^2\). The constant frequency cancels in the comparison. Thus
\[
 |G_{uj}-K_{uj}|\le B^3\sqrt p/C=\epsilon<2^{-6955895}.
\]
Here \(p<2^{332192842}\). In particular
\(\operatorname{tr}G/R\ge\tau(1-\tau)-\epsilon>1/(2q)\).

### Captured energy

For the orthogonal projector \(P\) onto the columns of an approximant
of rank at most \(r\), Cauchy–Schwarz gives
\[
 \operatorname{tr}(PG)/R\le r B^2/R+\sqrt r\,\epsilon .
\]
This uses \(\|P\|_F\le\sqrt r\) and \(\|G-K\|_F\le R\epsilon\).
With \(r\le2^{13911690}\), the upper bound is below
\(2^{-54}+2^{-50}<3/(8q)\). Half relative RMS error requires capturing
at least three quarters of the energy, which exceeds this bound.

For the raw bits the mean squared entry equals the sampled mean of
\(w\), at most \(\tau+\epsilon<1.01/q\) by the same half-orbit
estimate on each row. Subtract the constant matrix from a raw
approximant. This increases rank by at most one and preserves its
absolute error. Half relative RMS on the raw bits would then require
captured energy per entry above \((0.5-1.01/4)/q\) for the centered
matrix. Even doubling the rank threshold above only allows
\(2^{-53}+2^{-49}\), which is smaller.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_proth_split.py
~~~
