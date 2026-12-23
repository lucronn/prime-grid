# How well can a fitted model choose a prime slot?

On the [37# sampler](grid_order_new_theta36_axisfive.md), a model can
use the entire prime table of the line as training data in these bounds.
The variable input is the fresh 4,896-bit matrix M. With one billion
distinct Walsh frequencies shared by the final slot selection
probabilities, the discovery ceiling is **0.093% for one guess** and
**2.498% for 731 guesses**. The [replay](grid_order_new_theta36_axisapprox.py)
also checks polynomial predictors and adaptive linear projections.

| Dependence of final decisions on M | One guess, below | 731 guesses, below |
|---|---:|---:|
| One billion nonconstant Walsh frequencies | 0.093% | 2.498% |
| 512 fixed binary linear measurements | 0.288% | 10.496% |
| 256 adaptive binary linear measurements | 8.663% | 9.755% |
| Real multilinear degree 50 | 0.00729% | 0.376% |
| Real multilinear degree 100 | 0.341% | 13.124% |

These are separate restrictions on the final choice of slots. Arbitrary
nonlinear decoding of the observed bits is allowed in the measurement
rows. A hard maximum over polynomial scores may have high degree in
the final decisions. A compact algorithm can generate dense spectra,
and reading M directly is cheap. The bounds concern using compressed
predictions to replace the [weighted coefficient](grid_order_new_theta36_axisparity.md).
They give no general lower bound on runtime.

## What can depend on the input?

Use \(r=2^{25}-1\), \(u_j=(1,j,j^3)\) in binary coordinates,
\(z_j=Mu_j\) and the actual CRT address map, including reduction
modulo S. For each fixed accepted line let \(G(z)\) be the indicator
that the resulting label is **prime**. Write \(p=E_z G(z)\) for
a uniform 96-bit z. Every slot sees this density. Under the
[single-position estimates](grid_order_new_theta36_axisfive.md#controlling-the-slope),
with \(T=37\#,\ C=T/\varphi(T),\ a=1/(N\log 2)\),
\[
 E p\le C(1+2^{-52})a/(1-2^{-800})+T2^{-96}
 <\rho=2.9202\cdot10^{-8}.
\]
Indeed the uniform-rank density is P/S on that line. At fixed V,
\(S\Pr(H\mid V)\ge T(1-2^{-800})/C\), while the unconditioned
mean prime count is at most \(Ta(1+2^{-52})\). The incomplete final
block adds at most \(T2^{-96}\). Charge \(\eta=2^{-39}\) for setup
exceptions as in the original bound, and treat aborts as failures.

Let \(f_j(M)\) be the probability that slot j belongs to the proposed
list, with \(0\le f_j\le1,\ \sum_j f_j\le g\) pointwise. This also
covers the all-failure path when choices can depend on earlier
prime/composite answers. A success must hit a prime on this path.
The model parameters may depend on the line, including its complete
truth table, before M is drawn. Every success is covered by
\(\sum_j E_M[f_j(M)G(Mu_j)]\) conditional on that line. The
[731-slot budget](grid_order_new_theta36_axis.md#draw-and-cost) is an
optimistic comparison allowing one dense write per square.

## Sparse and approximate predictions

Normalize real Walsh coefficients by expectation, using signs
\((-1)^{\langle D,M\rangle}\). The lift of a frequency b of G is
the binary matrix \(D=b u_j^\top\). Therefore
\[
 E_M[f_j(M)G(Mu_j)]
 =p w_j+\sum_{b\ne0}\widehat f_j(bu_j^\top)\widehat G(b),
 \qquad w_j=E_M f_j.
\]
Every nonzero lifted frequency identifies its slot by any nonzero
row. Thus the sets of relevant frequencies are disjoint.

For each line retain any s nonzero frequencies across all slots.
Write \(s_j\) for the number relevant to j, so \(\sum_j s_j\le s\).
Nonnegativity gives \(|\widehat f_j|\le w_j,\ |\widehat G|\le p\).
The full contribution also cannot exceed p. With the absolute error
from the omitted terms added separately, the retained bound is
\(p c_j\) for \(c_j=\min(1,(1+s_j)w_j)\). For \(B=\sum_j c_j\),
Cauchy–Schwarz gives
\[
 B^2\le g\sum_{w_j>0} c_j^2/w_j\le g(B+s).
\]
Define \(\Delta^2\) as the mean over lines of the sum, over slots and
their omitted relevant frequencies, of \(|\widehat f_j|^2\).
Parseval gives \(\sum_{b\ne0}|\widehat G(b)|^2=p(1-p)\).
Cauchy–Schwarz over omitted terms and lines gives the success bound
\[
 \eta + \rho\,\frac{g+\sqrt{g^2+4gs}}{2}
       + \sqrt{r\rho}\,\Delta .
\]

For a 50% chance with \(\Delta=0\), the necessary number of
frequencies exceeds \(x^2/g-x\) at \(x=(0.5-\eta)/\rho\).
This requires at least **293,166,802,333,929** for one guess or
**401,031,878,509** for 731. If s is one billion, reaching 50%
requires \(\Delta>0.50418\) or \(\Delta>0.47987\), respectively.
For approximation by arbitrary functions with that combined support,
the root mean squared Euclidean error in the inclusion probabilities
is at least \(\Delta\), by Parseval. This bounds the accuracy needed
to imitate a successful policy, with errors measured on fresh seeds.

## Adaptive binary linear measurements

Let a model ask at most d linear questions about the entries of M.
Condition on any private randomness. At a node with previous query
span W, the consistent matrices form a uniform affine space. The
number of known independent bits of \(z_j\) is
\[
 k_j=\dim\{b:b u_j^\top\in W\}.
\]
The posterior prime probability at that slot is at most \(2^{k_j}p\).
A new question increases \(k_j\) by at most one, and the increase
is known before the answer.

For threshold k, the vectors \(u_j\) with \(k_j\ge k\) span dimension
at most \(m=\lfloor d/k\rfloor\). Indeed, for linearly independent
vectors the corresponding matrix spaces are in direct sum, using
at least k dimensions each. The sums of distinct pairs are all
different by the [cubic tag identity](grid_order_new_theta36_axisfive.md#address-calculation).
Each pair sum is a nonzero vector with leading coordinate zero.
The number of crossed slots is therefore at most L, the largest
integer up to r with \(\binom L2\le2^{m-1}-1\), taking L = 0 if m = 0.

For fixed questions this set is fixed, so its chance of containing
any prime is at most Lp. For adaptive questions, charge each slot
once just before it reaches k. At that node its conditional
probability is at most \(2^{k-1}p\). There are at most L charges
on every path. All other final selections have posterior probability
at most \(2^{k-1}p\) each. The resulting ceilings are
\[
 \eta+\rho(L+g2^{k-1})\quad\text{and}\quad
 \eta+\rho\,2^{k-1}(L+g)
\]
respectively. Minimizing over k excludes fewer than 1,128 fixed
questions or 325 adaptive questions for one guess, and fewer than
675 fixed or 312 adaptive questions for 731 guesses, at a target of 50%.

## Real polynomial decisions

Suppose each \(f_j\) has real multilinear degree at most d on the
individual matrix bits. Let \(h_j\) be the Hamming weight of \(u_j\).
The conditional expectation \(F_j(z)=E[f_j(M)\mid Mu_j=z]\) is
nonnegative, has mean \(w_j\) and degree at most
\(\lfloor d/h_j\rfloor\). Its frequency b has coefficient
\(\widehat f_j(bu_j^\top)\), which vanishes for \(h_j|b|>d\).
This use of real degrees differs from the
[binary polynomial identities](grid_order_new_theta36_axistags.md).

At any fixed z, average \(F_j\) at distance x from z. This is a real
polynomial of the same or smaller degree in x, since the probability
that any i specified bits flip is \(\binom xi/\binom{96}i\). It is
nonnegative at every integer layer. The replay constructs a
quadrature on at most \(l+1\) integer layers including zero for each
degree \(0\le l\le10\). Exact rational weights are verified
nonnegative and match all moments \(E\binom Xi=\binom{96}i/2^i\)
through degree l for \(X\sim\operatorname{Bin}(96,1/2)\). If the
zero layer has weight \(1/C_l\), then \(F_j(z)\le C_l w_j\).
For larger degrees use \(1/C_l=0\).

Each contribution is at most \(p\min(1,C_l w_j)\). For any \(b>0\)
this minimum is at most \(b w_j+(1-b/C_l)_+\). Hence the ceiling is
\[
 \eta+\rho\left(bg+\sum_{j=1}^r
    (1-b/C_{\lfloor d/h_j\rfloor})_+\right).
\]
The replay evaluates the sum with the complete field histogram and
takes the smallest value over the eleven finite choices \(b=C_l\).
At degree 239 and one guess it gives 42.263%. At degree 143 and 731
guesses it gives 41.917%. These are sufficient exclusions.

## Exact reduced checks

At \(A=253,\ B=14,\ T=6\), the CRT ranks give 253, 295, 281 and 323,
of which only 281 is prime. With seven cubic tags over the eight-element
field, the replay enumerates all 16,384 binary 2 by 7 matrices.
There are 14,197 seeds with at least one prime slot. It checks the
21 nonzero lifted frequencies, all conditional coefficients, the
integer Walsh score and the sparse inequality for three policies.
Five fixed projection bits led to 4,096 successful choices. Five
adaptive bits led to 4,224. Reading the full table at the actual
addresses led to 14,197. These policies test the formulas on this
fixture. For the large field a native enumeration used all
33,554,431 slots, with 512 independently checked cubes and an
independent total-weight check from the bijectivity of cubing.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axisapprox.py
~~~
