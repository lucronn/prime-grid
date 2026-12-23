# Reusing a shifted sieve mask and choosing arbitrary additive phases

Rephasing an existing 16,384-position sieve mask by 128 positions
gave total variation distance **0.007524454** from the new uniform survivor
law. The operation reuses the known overlap. Fresh positions are
unresolved. Keeping the 8,192 strongest frequencies gave distance
**0.114714107**.

On the [full progression](grid_rough_draw.md), allow an arbitrary
mixture of squared amplitudes with at most R terms in each amplitude,
\[
 P(k)=|f(k)|^2,\qquad f(k)=\sum_{j=1}^R c_j e^{2\pi i\theta_j k},
 \qquad \sum_{k=0}^{M-1}|f(k)|^2=1 .
\]
The real frequencies and complex coefficients can be chosen after
seeing every answer, with different supports in every component.
The following bounds allow arbitrarily close frequencies and large
canceling coefficients.

* To approximate the uniform survivor law through \(2^{98000000}\)
  to distance 0.02 requires **more than \(2^{92292828}\) terms**
  in at least one component.
* For direct prime selection, \(R\le2^{1460000}\) gives probability
  below **49.9896% in 14 draws**, even allowing fresh choices after
  each outcome. With \(R\le2^{12100000}\) a single draw is below 49.876%.

These bounds concern normalized sampling on the whole progression.
They count terms in the amplitude. A product, circuit or table can
represent many terms implicitly. Selecting a peak or restricting the
output to a chosen subinterval changes the sampling law.
[Replay](grid_rough_recycle.py) · [Earlier denominator bounds](grid_select_extension.md)

## Shift experiment

The [reduced progression](grid_select_fourier.md#small-checks) starts
at 33,556,075 with step 1,798. Set the amplitude to one at each of its
3,986 positions surviving through 128, and zero elsewhere. Compute
the discrete Fourier transform once. For shift j multiply frequency l
by \(\exp(2\pi i jl/M)\), invert and sample by squared amplitude.
The full table gives the original mask rotated left by j, agreeing
with the shifted block on the first \(M-j\) positions. For partial
tables keep the largest original coefficient magnitudes.

| Shift | Actual survivors | TV at 64 terms | TV at 1,024 | TV at 8,192 | Full table |
|---:|---:|---:|---:|---:|---:|
| 0 | 3,986 | 0.465744 | 0.297492 | 0.108803 | 0 |
| 11 | 3,986 | 0.465725 | 0.297600 | 0.109314 | 0.000753 |
| 128 | 3,987 | 0.465893 | 0.299231 | 0.114714 | 0.007524 |
| 1,900 | 3,996 | 0.481434 | 0.342526 | 0.193067 | 0.100100 |

For uniform distributions on two nonempty sets, the distance is one
minus the intersection size divided by the larger size. Here it is at
most j divided by the original survivor count. The check uses a
primorial gcd at the source and separate residue comparisons at each
destination. Shifting a draw by index arithmetic alone also realizes the
full cyclic rotation. Rechecking the newly entered strip suffices for
an exact new mask. This requires an initial mask at the desired depth.

## An additive matrix bound

Use \(N=332192810,\ X=2^N,\ m=2q\) with the same product q of distinct
512-bit primes as in the full progression. There are \(M\ge2^{221243944}\)
labels \(n_k=n_0+mk\) in \((X,2X]\), M a power of two.
Take \(A\le M/2,\ B=M-A+1\) and a rectangular matrix
\(H_{ij}=f(i+j)\) for \(0\le i<A,\ 0\le j<B\).
Its rank is at most R by separating each phase. Its rows and columns
have squared norm at most one by normalization. Write
\(P_{ij}=|H_{ij}|^2\) here and use \(\|\cdot\|_*\) for nuclear norm.

**Claim.** \(\|P\|_*\le R\).
Write \(H=\sum_l\sigma_l u_l v_l^*\) in singular vectors.
The entrywise square expands into rank-one terms with left vectors
\(u_l\overline{u_j}\), right vectors \(v_l\overline{v_j}\) and
weights \(\sigma_l\sigma_j\), using pointwise products. By the
triangle inequality and Cauchy–Schwarz, the norm is at most the
geometric mean of two sums, one for each side. On the left,
\[
 \sum_{l,j}\sigma_l\sigma_j\|u_l\overline{u_j}\|_2^2
 =\sum_i\Big(\sum_l\sigma_l |u_l(i)|^2\Big)^2
 \le \sum_i \Big(\sum_l\sigma_l^2|u_l(i)|^2\Big)
                \Big(\sum_l |u_l(i)|^2\Big)\le R.
\]
The first factor is the squared row norm. The other side follows
from the column norms. This proves the claim.

Set \(w_k=\#\{(i,j):i+j=k\}/A\). This weight is at most one,
and equals one on the interior \(J=[A-1,M-A]\). For any real
sequence \(D(k)\) and matrix \(\mathcal D_{ij}=D(i+j)\),
\[
 \left|\sum_k w_k |f(k)|^2 D(k)\right|
 \le R\|\mathcal D\|_{\rm op}/A.                                    \tag{1}
\]
No lower bound on the conditioning of the exponentials is needed.

## Distance from a uniform deeply screened draw

Use \(A=M/2^{64}\) and count the trial primes in the last band,
\[
 F(k)=\sum_{2^t<p\le2^b}[p\mid n_k],\qquad
 \mu=\sum_{2^t<p\le2^b}1/p .
\]
In each row below \(4t>N+1\), hence \(0\le F\le3\).
It vanishes on all survivors S. The parameters give
\(\mu>\log(b/t)-2^{-45}\) by the
[explicit log Mertens bound](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening),
subtracting at most \(1/(2\cdot2^t)\) for higher prime powers.

For \(D=F-\mu\), a prime in \(2^u<p\le2^{u+1}\) gives \(p-1\)
additive frequencies with coefficients of magnitude \(1/p\).
Multiplication by m permutes these nonzero numerators as \(p\nmid m\).
All frequencies of this band have circular spacing at least
\(2^{-2(u+1)}\). The band matrix factors into the two rectangular
exponential arrays and the diagonal of coefficients. By the
[separated-frequency estimate](grid_circle_vaughan.md#mean-square-for-linear-sums)
the squared operator norm of either array of length L is at most
\(4\pi L+2^{2(u+1)}\). Here \(2^{2b}\le A\le B\). Summing the band
norms from t to \(b-1\) gives
\(\|\mathcal D\|_{\rm op}<28\sqrt{AB}\,2^{-t}\).
Thus (1) is below \(2^{-59}\) when \(R\le2^{t-96}\).

Since \(F\le3(1-1_S)\), (1) gives
\[
 P(J\cap S)\le \sum_{k\in S}w_k P(k)
 \le (1-\mu/3)\sum_k w_k P(k)+2^{-59}/3
 \le 1-(\mu-2^{-59})/3 .
\]
The uniform target Q on S has \(Q(J\cap S)>1-2^{-36}\)
for every good q, since the [prime count](grid_select_fourier.md#full-interval)
alone ensures \(|S|>2^{-27}M\). This same event works for every
mixture component, so \(Q(J\cap S)-P(J\cap S)\) bounds total
variation from below even for mixtures.

| b | t | Allowed \(\log_2 R\) | TV above |
|---:|---:|---:|---:|
| 93,159,591 | 87,734,398 | 87,734,302 | 0.02000000289 |
| 96,878,845 | 91,237,060 | 91,236,964 | 0.02000000099 |
| 98,000,000 | 92,292,924 | 92,292,828 | 0.02000000103 |
| 110,600,000 | 104,159,157 | 104,159,061 | 0.02000000131 |

## Controlling endpoints for a direct prime search

For a prime search the output could concentrate near an endpoint.
Merge equal frequencies modulo one and let d be the actual count.
Write \(V_j\) for the Vandermonde matrix of the first j positions
at the distinct unit nodes, \(G_j=V_j^*V_j\), and
\(\ell_j=\mathbf1^*G_j^{-1}\mathbf1\) for \(j\ge d\).
This bounds the fraction of squared mass at position zero by
Cauchy–Schwarz. It decreases with j. Deleting the first row
leaves \(V_{j-1}\) up to unit column phases, so
\[
 \det G_{j-1}/\det G_j=1-\ell_j\qquad(j>d).
\]
For \(d<j\le M\), every d-row minor of \(V_j\) is at most
\(d!\,M^{d(d-1)/2}|\det V_d|\) in magnitude. To see this, replace
successive node columns by their Newton divided differences of orders
\(0,\ldots,d-1\), dividing the determinant by the Vandermonde product.
For a monomial of degree k, the order-l difference is the sum of
all monomials of degree \(k-l\) in the first \(l+1\) nodes, or zero
when \(k<l\). This follows by taking divided differences of
\(1/(1-uz)\) and comparing powers of u. Its magnitude is at most
\(\binom{k}{l}\le M^l\). Expand the resulting determinant.
Cauchy–Binet, with at most \(M^d\) minors, now yields
\[
 (j-d)\ell_j\le\log(\det G_j/\det G_d)\le3d^2\log M .
\]
From any position take the longer side including that position and
reverse the sequence if needed. Its length is at least \(M/2\);
the same argument applies to the shifted or inverted nodes.
For \(R<M/4\) this proves \(P(k)\le12R^2\log M/M\) everywhere.

## Direct probability bound

Take \(R\le2^r,\ A=M/2^{2r+96}\) and \(h=221243944-2r-96\).
The mass off J is then below \(24\log M/2^{96}<2^{-62}\).
Use the [Selberg square and operator estimate](grid_half_selection.md#a-majorant-with-small-correlations-across-the-cut)
with its auxiliary mask set to one. Put \(t=2r+96\),
\(s=\lfloor(h-3584-t-8)/(2+4/t)\rfloor\).
That estimate gives a nonnegative square W equal to one at primes,
with
\[
 G^{-1}\le e^\gamma(t/s)(1+0.2/(t\log 2)^2)(1+2^{-492}),\qquad
 \|\mathcal D\|_{\rm op}<\sqrt{AB}\,2^{7-t}/G
\]
for \(D(k)=W(n_k)-1/G\). Both axes have length at least \(2^h\).
In the earlier proof the second coordinate carried an extra power of
two in its frequency. Here both axes use the same separated frequencies,
so the same estimate applies. Thus (1) bounds the prime probability
by \(u=(1+2^{-41})/G+2^{-62}\), using
\(2^{7-t}R\sqrt{B/A}\le2^{-41}\).
This holds for every permitted q. If each conditional law after the
prior outcomes is such a mixture, 14 attempts have success probability
at most \(1-(1-u)^{14}\).

| Allowed \(\log_2 R\) | Single draw below | 14 draws below |
|---:|---:|---:|
| 128 | 0.000570% | 0.007980% |
| 4,096 | 0.013349% | 0.186718% |
| 1,460,000 | 4.829065% | 49.989551% |
| 12,100,000 | 49.875131% | 99.993680% |

## Checks

The replay reconstructed a test band from 334 individual additive
frequencies and checked the matrix estimate on 24 random complex
amplitudes of up to 28 terms on a 96 by 417 rectangle. It checked
the determinant identity by QR on 4,096 positions with two different
frequency gaps, including \(10^{-6}\). The numerical ceilings use
160-bit interval arithmetic. On one low-priority thread the replay
used 0.56 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_rough_recycle.py
~~~
