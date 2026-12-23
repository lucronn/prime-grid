# A global bound after reciprocal cancellation

For **any 40 or more positions** of the [packed grid](grid_axis_packed.md),
let H be the positive denominator of the sum of their reciprocals in
lowest terms. Then
\[
                     \log_2 H>6,738,163,097 .
\]
This requires at least **842,270,388 bytes**. The bound includes every
cancellation between blocks and applies to the 8,388,094 unresolved
positions. The exact width and the prime count remain unknown.

The [exact reciprocal test](grid_axis_reciprocal.md) extracts the product
of the prime labels as \(\gcd(H,3^E+1)\). In a model with three full
convolutions per modular square, moving the transform arrays alone costs
over **1.3576 T4-years**. The argument below specifies the operations
charged. An evaluator with less memory traffic or a direct computation of
the gcd's low bits would need a separate analysis.

[Replay](grid_axis_gram.py) · [Signed sums](grid_axis_signed_gram.md) ·
[Changing the whole grid's scale](grid_axis_poles.md)

## One denominator controls a determinant

Use \(M=2^{23},\,x_j=t_j^2,\,l=x_0,\,U=x_{M-1},\,T=lU\).
The complementary products give \(u_j=x_{M-1-j}=T/x_j\).
Write \(N=QF^2,\,C=NT,\,n_j=1+Nx_j\). Both sets of coordinates
more than double in their respective increasing orders. The endpoint
checks in the replay give
\[
 Nl\ge 2^{332192810},\quad l<2^{8050},\quad U<2^{8396658}.
\]
The last width belongs to the largest square. The sum of all squares
uses one additional bit.

Take any selected set J with at least \(2m\) elements and positive
integer weights \(w_j\le B\). Define
\[
 S=\sum_{j\in J} w_j/n_j,\quad H=\operatorname{den}(S),\quad
 f_j=(u_j^{m-1},\ldots,u_j,1,x_j,\ldots,x_j^m)^\top,\quad
 G=\sum_{j\in J}\frac{w_j}{n_j} f_j f_j^\top.
\]
Each \(n_j\) is coprime to N. Choose one representative of \(-N^{-1}\)
modulo the LCM of the selected labels. Modulo each \(n_j\), \(x_j\)
equals that representative and \(u_j=-C\), since \(u_j n_j=u_j+C\).
Substituting these constants into f gives one integer vector c with
\(G-Scc^\top\) integral. The determinant is linear in S, since taking
two columns of \(Scc^\top\) gives a zero determinant. Thus \(H\det G\)
is an integer.

Multiplying each evaluation column by \(x_j^{m-1}\) gives consecutive
powers of \(x_j\) up to nonzero row constants. The Vandermonde
determinant shows any \(2m\) columns are independent. Positive weights
give \(\det G>0\), hence \(H\ge1/\det G\). This argument uses the LCM
only in the proof.

## Bounding all the minors at once

For a choice of \(2m\) positions, relabel their coordinates in increasing
order \(x_1<\cdots<x_{2m}\). Its term in the Cauchy–Binet expansion is
\[
 T^{m(m-1)}\prod_{i<j}(x_j-x_i)^2
           \prod_{j=1}^{2m}\frac{w_j}{x_j^{2m-2}n_j}
 < \frac{B^{2m}T^{m(m-1)}}{N^{2m}}
           \prod_{j=1}^{2m} x_j^{2j-2m-1}.
\]
Replace each of the first m coordinates by \(T/u_j\). This gives
\[
 \frac{B^{2m}}{N^{2m}T^m}
       \prod_{j=1}^{m}(u_j x_{2m+1-j})^{2m+1-2j}.
\]
The first m positions count from the low end, and the last m from the
high end. On each side the jth chosen value in decreasing order is at
most \(U\,2^{-(j-1+d_j)}\) with \(d_j\) the number of skipped positions
before that choice. The \(d_j\) are nonnegative and nondecreasing.
Allow every such sequence on each side independently to upper-bound
the sum. The mandatory decrease contributes
\[
 A_m=2\sum_{j=1}^m(j-1)(2m+1-2j)
\]
bits. Increasing \(d_j,\ldots,d_m\) by one costs \((m-j+1)^2\)
more bits on that side. The two sums over optional skips therefore
give a factor at most
\(\prod_{r=1}^m(1-2^{-r^2})^{-2}<8\), since the product without
inversion over \(r\ge2\) is at least \(1-\sum_{k\ge4}2^{-k}=7/8\).

Using \(T=lU\) gives
\[
 \det G < 2^{3-A_m} B^{2m}
            \frac{U^{2m^2-m}l^m}{(Nl)^{2m}} .
\]
At \(m=20\), \(A_m=4940\), so the resulting bound is
\[
 \log_2 H >
 40\cdot332192810 - 780\cdot8396658 -20\cdot8050 + 4940 -3
 -40\log_2 B = 6,738,163,097 -40\log_2 B .
\]
Setting all weights to one proves the original assertion. The
[signed extension](grid_axis_signed_gram.md) uses a different choice
of rows to handle cancellation of positive and negative minors.

## Pricing a full Montgomery implementation

Suppose each of the 340,589,466 binary squarings of the common power
uses three full integer convolutions. These compute the square, the
product of its low part with the precomputed Montgomery inverse, and
the product of the resulting multiplier with H. In this model each
product is evaluated at full length even when only part of its output
is used. The current operand has d unsigned radix-\(2^b\) limbs,
\(d\ge100\), \(db\ge\log_2 H\).

For each product use an uncompressed exact transform with at least
\(2d-1\) slots and enough residue capacity per slot to exceed the
worst-case coefficient \(d(2^b-1)^2\). Each slot therefore needs at
least \(2b\) bits. Count four full transfers through external memory
per convolution, the forward transform output, pointwise input,
pointwise output and inverse transform input. This omits accesses
inside each transform, extra operands, carry work and all setup.
The model charges at least
\[
  3\cdot4\,(2d-1)\,2b/8
  \ \ge\ 3\cdot4\cdot1.99\cdot2\log_2(H)/8
\]
bytes per squaring. Even the denominator floor requires over
40,226,833,689 bytes per step. At 320 decimal GB/s throughout a
365-day year this exceeds 1.3576 years for that single calculation.
Fused stages, truncated products and alternative reduction algorithms
can change this estimate. The [signed cost](grid_axis_signed_gram.md)
uses the same assumptions.

## Can random weights cause more cancellation?

On the fixed survivor set let \(L=\operatorname{lcm}_j n_j\). Draw 23
independent integers \(z_i\) uniformly from 1 through 151,000,000
and put \(w_j=\prod_{i:\,j_i=1}z_i\). These weights preserve the exact
prime product, since all prime divisors of the labels exceed that
cutoff and every prime label occurs in just one denominator. They
also retain the product formula for the full complementary moments,
\(\sum_j w_j u_j^r=\prod_i(A_i^{2r}+z_i\,\mathrm{OFF}^{2r})\).
Subtract the 514 excluded terms for the survivor set.

For each prime \(p\mid L\), the polynomial \(LS=\sum_j (L/n_j)w_j\)
is nonzero modulo p. A label attaining the largest valuation contributes
a unit coefficient and every monomial is distinct. The polynomial
zero bound of Schwartz and Zippel gives \(\Pr[p\mid LS]\le23/151000000\).
Even charging the entire prime power whenever this happens yields
\[
 \mathbb E\log_2(L/H)\le (23/151000000)\log_2 L .
\]
By Markov's inequality, the probability that \(H<L^{0.99}\) is at
most \(2300/151000000\). The [block LCM bound](grid_axis_reciprocal.md#cost-on-the-8388094-survivors)
gives \(\log_2 L>59,193,386,495,965\). Thus with probability above
99.99847%, H needs more than **7.325 TB**. Even a single full write
per squaring then takes over **247 T4-years**. This probability is over
the choice of weights. The all-ones case uses the deterministic proof above.

## Reproduction

The replay checked 404 exact determinants on smaller grids, including
both uniform and varying weights, and compared 402 of them with explicit
sums of squared minors. The dimension-40 controls used square evaluation
matrices at the outer 20 positions on each end of a 64-position grid.
The full-size step rebuilt the split-prime product, extrema and common
exponent, and checked the archived exclusions. The run took 8.40 CPU
seconds after imports on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_axis_gram.py
~~~
