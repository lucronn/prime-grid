# Can short Fourier sums predict the 23-bit grid reply?

Give a predictor every start modulo the entire 96,805,547-bit wheel
of the [two-round grid](grid_order_new_theta36_axisrounds.md). Allow
its 23 output bits to depend on all 512 rows simultaneously. If
each conditional bit probability uses at most \(2^{128}\) Fourier
modes when any one row varies, its chance of nominating a prime is
below **0.005046%**. On draws where the exact answer certifies a prime,
the predicted word is within three wrong bits less than **19.381%**
of the time. The frequencies may range across the entire spectrum.

A different predictor can use adaptive modular comparisons, including
individual bits of large residues, and arbitrary joint processing.
Even with 731 comparisons per row and 731 final nominations,
its success probability is below **45.898%**.

| Inputs beyond the disclosed wheel | One choice, below | 731 choices, below |
|---|---:|---:|
| Shared 256-bit summaries, \(2^{256}\) modes per summary value | 0.001498% | 1.09494% |
| 23 conditional bits, \(2^{128}\) modes each per row | 0.005046% | 3.68819% |
| 256 adaptive modular comparisons per row | 0.022425% | 16.39194% |
| 731 adaptive modular comparisons per row | 0.062788% | 45.89744% |

For **hard rounding** of the sparse scores with a uniform quarter
margin, one choice succeeds with probability below **0.883%**. The
margin matters. A thresholded Fourier sum can have many more modes
than its score. The bounds concern the access models below. Exact
arithmetic on a hidden start can escape them.

[Interval arithmetic and four-row experiment](grid_order_new_theta36_axisjoint.py) ·
[Earlier periodic squared scores](grid_select_extension.md) ·
[Monotone and rounded address observations](grid_order_new_theta36_axisends.md)

## Conditioning on every row except one

Use the 256-row schedule in each group, width 16,350, cutoff \(Y=2^{26}\),
\(L=\prod_{19<p\le Y}p\), \(S=4\cdot9699690q\), \(r=1+S/2\),
\(K=\lceil2^{332192810}/S\rceil\). Fix any eligible certified q,
stride B divisible by L and all public randomness. Reveal every
\(A_i\bmod L\). The accepted starts are independent, conditionally
uniform on their own progressions inside \([K,2K)\), because acceptance
is determined by the residue. Abort counts as failure.

For one row, fix every other start at its full value. Write the hidden
start \(A_i=a_i+Lz\) with \(0\le z<M\). The wheel bit count and lower
bound on K give \(M\ge2^m,\ m=124438372\). At column j the candidate
is the linear form \(n(z)=r+S(a_i+jB+Lz)\).
A useful feature of this conditioning is that other rows can have
arbitrary influence on which frequencies or tests are used.

Follow the path on which every nomination fails. Let \(f_{ij}\)
denote the probability that this path includes slot \((i,j)\),
averaging over any private randomness. Then \(0\le f_{ij}\le1\)
and \(\sum f_{ij}\le g\) pointwise for g nominations. Success is
covered by a prime somewhere on this path. On the one-row slice,
allow a finite expansion
\[
 f_{ij}(z)=\sum_\alpha c_\alpha e(\alpha z),
 \qquad e(x)=\exp(2\pi i x),\qquad A_{ij}=\sum_\alpha |c_\alpha|.
\]
Frequencies can be arbitrary real numbers. Only the behavior in its
**own** hidden row is charged to each slot. Suppose the sum over slots
of the mean \(A_{ij}\) is at most \(2^b\), averaging over the variables
fixed above. For the five cutoffs t used below, the bound is
\[
 \Pr(\text{any prime})\le
 g\,\frac{e^\gamma t}{61000000}
       \left(1+\frac{0.2}{(t\log2)^2}\right)
 + 2^{b+112-t}.                                                     \tag{1}
\]
This applies to separable predictors and to interactions between rows.
The proof uses no constraints on the joint Fourier support.

## A sieve with small correlation at every real frequency

Put \(T=2^t,\ Z=2^s,\ s=61000000\). Use squarefree divisors through
Z with every prime factor above T. These primes are coprime to SL
since \(t>512\). For the [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with local proportion \(1/p\), set
\[
 G=\sum_d1/\varphi(d), \qquad
 W(z)=\left(\sum_{d\mid n(z)}\lambda_d\right)^2 .
\]
Both sums use the stated support. The weights satisfy
\(\lambda_1=1,\ |\lambda_d|\le1\), and W has constant Fourier
coefficient \(1/G\). Every prime here exceeds Z, so W majorizes
the prime indicator. In the harmonic sum through Z, separate all
prime factors through T and group the rest by their radical.
This gives \(\log Z\le G\prod_{p\le T}p/(p-1)\). The
[explicit product estimate](https://arxiv.org/pdf/1002.0442#page=11)
gives the first coefficient in (1).

Each pair of weights produces an indicator of one residue class modulo
\(l=\operatorname{lcm}(d,e)\), whose Fourier coefficients have
magnitude \(1/l\). At a fixed reduced denominator \(v>1\) every
coefficient of W therefore has magnitude at most
\[
 \sum_{v\mid l}\frac{3^{\omega(l)}}l
 \le \frac{3^{\omega(v)}}{v}(1+2\log Z)^3 .
\]
Here \(l\le Z^2\) is squarefree, and each prime in l can occur in
the first divisor, second or both. After removing v, bound the sum
by \(\sum_{abc\le Z^2}1/(abc)\). All v are larger than T and
\(3^{\omega(v)}\le v^{2/t}\).

For \(2^k<v\le2^{k+1}\) the distinct reduced frequencies have circular
spacing at least \(\delta=2^{-2(k+1)}\). Order them by distance to
\(-\alpha\). The j-th distance is at least \((j-1)\delta/2\) by
packing points in an arc. The normalized exponential sum on the
M positions is bounded by \(\min(1,1/(2M\|\alpha+\theta\|))\).
Thus its absolute values summed over this band are at most
\[
 1+2^{2(k+1)-m}(1+(2k+2)\log2).
\]
Even exact resonance with one frequency costs at most the initial
one. Summing all bands gives the uniform bound
\[
 \left|E_z\, e(\alpha z)(W(z)-1/G)\right|
 \le (1+2\log Z)^3\sum_{k=t}^{2s-1}
  2^{-k+2(k+1)/t}
 \left[1+2^{2(k+1)-m}(1+(2k+2)\log2)\right]
 <2^{112-t}.
\]
Indeed the first summand term decreases and the second increases.
Use \(2s,1+2\log Z<2^{27}\) and
\(2s+1+4s/t-m+27<-t\), checked for each cutoff. Expanding \(f_{ij}\)
now gives \(E[f_{ij}1_{\rm prime}]\le E f_{ij}/G+2^{112-t}A_{ij}\).
Average over the other rows and sum to obtain (1).

## How the predictors fit

**Shared row summaries.** Each row independently emits a summary
of up to 256 bits, with public information and coins available to
all rows. Allow any nonlinear decoder of all 512 summaries. For
each value v require its probability \(p_v(z)\) on its own row
to have at most \(2^{256}\) nonzero coefficients in the normalized
length-M DFT. Fixing the other starts leaves
\(f_{ij}(z)=\sum_v c_v p_v(z)\) with \(0\le c_v\le1\).
By Parseval and two applications of Cauchy–Schwarz,
\[
 A_{ij}\le2^{128}\sum_v\sqrt{E_z p_v^2}
 \le 2^{256}\sqrt{\sum_v E_z p_v}\ =2^{256}.
\]
Use \(b=23+256,\ t=513\) in (1). If these summaries are used to
predict the 23-bit answer, the same radius-three argument below
gives a conditional accuracy ceiling of **5.754%**.

**Sparse conditional replies.** After any earlier reply bits, require
the probability of the next one, conditional on the starts, to have
at most \(2^{128}\) terms in the normalized length-M DFT of each row
slice. Allow binary deterministic replies as well. The probability
of zero has the same support bound since the constant mode of a
nonzero probability is present. By Parseval and Cauchy–Schwarz each
probability has coefficient sum at most \(2^{64}\).
For any particular 23-bit response multiply 23 successive probabilities.
The coefficient sum of a product is bounded by the product of these
bounds by convolution. Postprocess the response and public data
arbitrarily. Summing over fewer than \(2^{23}\) slots and at most
\(2^{23}\) responses allows \(b=46+23\cdot64=1518,\ t=1728\).

The exact decoder certifies with probability above 0.5331743. When a
prediction differs by at most three bits on such a draw, decoding
all \(\sum_{j=0}^3\binom{23}{j}=2048\) nearby words includes a prime.
Apply (1) with \(g=2048\) and divide by 0.5331743 for the conditional
accuracy. Complete word error is at least \(0.5331743-0.00005046\)
unconditionally, by the one-slot result.

**Hard rounding.** Let each score be in \([0,1]\) with the same DFT
restriction after earlier rounded bits. Require distance at least
\(1/4\) from \(1/2\) on the actual paths. Simulate each decision by
the majority of 201 independent Bernoulli trials with that score.
Hoeffding's inequality and a first-disagreement union bound cost at
most \(23e^{-201/8}\). A majority outcome sums at most \(2^{201}\)
products of 201 probabilities, so \(b=46+23\cdot65\cdot201\) and
\(t=302080\) suffice. Add the disagreement cost to (1).

**Joint modular comparisons.** On any path, after fixing other rows,
allow at most h nonconstant adaptive questions about the remaining
row. Each asks whether \((az+c)\bmod D\) is in a cyclic interval,
with arbitrary integer coefficients and \(D\le2^{332192837}\).
This includes individual residue bits and comparisons on joint
expressions that are affine in each row separately, including products
of distinct starts. Arbitrary local row summaries computed by such
questions can be shared across the entire grid. Other computations
use public information, coins and earlier answers.

Each answer indicator has coefficient sum at most
\(2+\log D<2^{28}\). Indeed its normalized Fourier magnitudes on the
residue circle at nonzero k are at most \(1/(2\min(k,D-k))\) by
the geometric sum. The complement is another cyclic interval.
Substituting the affine input preserves the bound even if frequencies
merge. A row slice has at most \(2^h\) leaves, each with h or fewer
factors. Consequently \(b=23+29h\). The two rows use
\((h,t)=(256,7680),(731,21504)\). No comparison is required to be
monotone in the hidden start.

## Small controls

The replay checked the rational Selberg expansion at \(T=4,\ Z=64\)
with 19 weights and 163 nonconstant denominator groups. On 8,192
labels, 1,370 prime, direct squared weights agreed with reconstruction
from squarefree Ramanujan sums to within \(4.45\cdot10^{-15}\).
Four modular indicators passed the finite Fourier correlation check.

For the joint test use \(q=32749,\ S=24q,\ L=5,\ K=80,\ B=180\),
two groups of two rows of width 12. Assign the four legal residues of
A modulo 5 to the four rows in ascending order. Each has 16 possible
starts. Exhaust all \(16^4=65536\) inputs, compute exact positive norm
parities, the actual pilot and the 22-bit ring word. The order proof
and independent FLINT check gave 2,636 successful exact nominations.

Fit the full population directly. For each of the 23 bits multiply
its four-dimensional DFT by the product of the four triangular
weights \((1-|k|/r)_+\), using circular distances. The inverse gives
a score in \([0,1]\) by positivity of the Fejér kernels. The last
column is the expected number of complete agreements when sampling
the 23 bits independently from the scores.

| r | Modes per row | Rounded word agrees | Rounded nomination certified | Sampled agreements |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 0.140 |
| 3 | 5 | 162 | 14,103 | 1.221 |
| 6 | 11 | 853 | 7,805 | 11.656 |
| 12 | 16 | 42,684 | 2,942 | 433.023 |
| 64 | 16 | 65,536 | 2,636 | 21,939.256 |

Here a wrong reply can be a better nomination. The short rows have
high mark density, so the exact XOR often combines several marks
into an unusable address. These in-sample rounded decisions impose
no margin. A separate two-question control used
\((A_1A_2+A_3A_4)\bmod79<17\), then \((A_1+A_2A_3+A_4)\bmod D<30\)
with D equal to 83 or 89 according to the first answer. The optimal
single-slot choice on each reply gave 24,675 certificates in total.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisjoint.py
~~~
