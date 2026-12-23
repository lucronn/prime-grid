# The first missing principal coefficient occurs at the least prime divisor

The [complete phase table](grid_heritage_phase.md) leaves one
particularly useful entry. Let \(U_h\) count ordered h-tuples of units
summing to one modulo N. The pair count \(U_2=N-2\) is equivalent to
primality. I tried to recover a contradiction by applying generating
series, finite fields and permutation symmetries to the count predicted
at a prime.

* The first nonintegral coefficient of the predicted series occurs
  **exactly at the least prime divisor** of N. On the
  [screened grid](grid_heritage_window.md) every coefficient through
  1,099,511,627,776 passes.
* Over a field of size Q and characteristic coprime to N, the proposed
  root test fails somewhere precisely when \(\gcd(N,Q-1)>1\).
  The same conclusion holds when checking all orders of local
  derivatives at regular nonzero values.
* All predicted counts with coordinate equalities, inequalities
  between distinct blocks and prescribed phases satisfy the required
  permutation divisibilities. The result applies as long as every
  nonempty sum of the coordinate weights is a unit. A nonunit weight
  sum already exposes a gcd, possibly N itself.

These tests check the prime prediction internally. Computing the actual
principal entry efficiently remains open. [Reduced replay](grid_heritage_principal.py)

## A generating series with an exact failure index

At a prime the additive Fourier expansion gives
\[
     U_h^*=\frac{(N-1)^h-(-1)^h}{N}.
\]
This is an integer for every N. Exponentiate the series of cyclic
counts to form
\[
 Z(T)=\exp\left(\sum_{h\ge1}U_h^*T^h/h\right),\qquad
 Z(T)^N=\frac{1+T}{1-(N-1)T}.
\]
Put \(X=T/(1+T)\). The constant-one branch is
\[
 Z=(1-NX)^{-1/N}=\sum_{k\ge0}
    \frac{\prod_{j=0}^{k-1}(1+jN)}{k!}X^k .
\]
The denominator of coefficient k in X, in lowest terms, equals
\(\prod_{p\mid N}p^{v_p(k!)}\) over prime p. A prime dividing N
divides none of the numerator factors. Otherwise in every complete
block of \(p^a\) consecutive j exactly one factor vanishes modulo
\(p^a\). Summing over a provides at least the valuation in \(k!\).
The changes of variable in both directions have integer coefficients
and linear term one. Hence the first nonintegral coefficient in T
also occurs at the least prime divisor, with that divisor as its
denominator. Testing integrality through degree K is equivalent to
\(\gcd(K!,N)=1\).

## Projecting to a small extension

Take \(Q=\ell^a\) with \(\ell\nmid N\). The fractional linear
expression for \(Z^N\) is a bijection of the projective line over
\(\mathbf F_Q\) since its determinant is N. Of the \(Q-1\)
parameters with finite nonzero image, exactly
\[
              (Q-1)/\gcd(N,Q-1)
\]
admit an Nth root, by cyclicity. Each root at such a parameter
lifts uniquely to every order in the local variable, since the
coefficient \(N Z^{N-1}\) is a unit. The zero and pole have order
one for both prime and composite N.

For \(N=65,\ Q=16\), three of 15 regular nonzero values admit a root,
exposing the same divisor five as \(\gcd(65,15)\). On the screened
grid every \(Q\le2^{40}\) passes automatically. Larger extension
sizes can be checked directly with \(\gcd(N,\ell^a-1)\).
This statement concerns root existence and local lifting.

## All coordinate permutation tests at once

Let \(m=2D,\ N=1+B^D\) and take the characters of the
[dyadic table](grid_heritage_phase.md#the-formula). Write
\(N=\prod_{i=1}^n q_i\) with factors repeated. As a reference use
the product of the n fields of sizes \(q_i\), using separate factors
even at a repeated prime. Its h-tuple principal count is
\[
              N U_h^{\rm ref}=\prod_i((q_i-1)^h-(-1)^h).
\]
Let \(A_h\) be its count in a prescribed vector of h phase bins.
Let \(A_h^*\) be the prime prediction from inverse Fourier transform.
The phase formula gives
\[
   A_h^*=\eta^{h-1} A_h+d_h,\qquad
   \eta=(-1)^{n+1},\qquad d_h=(U_h^*-\eta^{h-1}U_h^{\rm ref})/m^h.
\]
This also works for \(\sum_i w_i x_i=1\) with unit weights, by
shifting each phase by that of \(w_i\). Expanding the product shows
the offset has a useful expression as a sum of integer powers,
\[
 N d_h=L^h+\sum_{\emptyset\ne S\subseteq\{1,\ldots,n\}}
              (-1)^{|S|}L_S^h,\qquad
 L=\frac{N-1}{m},\quad
 L_S=\frac{(-1)^{|S|+1}\prod_{i\in S}(q_i-1)}m .
\]
Each \(q_i=1\bmod m\). The empty subset cancels the other constant.

### Excluding coincidences

Fix k phase bins \(b_i\) and weights \(w_i\) for which each nonempty
subset sum is a unit modulo N. This implies \(k<\min q_i\), since the
\(k+1\) prefix sums including zero must be distinct modulo each q.
For the original equation with all weights one it is exactly that
condition. A prescribed equality pattern first merges each equal
block, adding its weights. The remaining variables must be distinct.

Let \(\Gamma\) permute coordinates having identical pairs
\((b_i,w_i)\). Its size is a product of factorials. In a genuine
distinct tuple count its action is free, requiring divisibility by
\(|\Gamma|\). To calculate the predicted distinct count \(V^*\),
sum over permutations preserving the phases. For each permutation
with h cycles, merge the coordinates in each cycle, add their weights
and use the shifted \(A_h^*\), with sign \((-1)^{k-h}\).
This is inclusion-exclusion because the sum of permutation signs
on a repeated-value block vanishes.

The contribution of the offsets times N is obtained by replacing
each power \(z^h\) above by
\[
       P(z)=\prod_c(z)_{\underline{n_c}},\qquad
       n_c=\#\{i:b_i=c\},
\]
using falling factorials. Indeed signed cycle counting of permutations
of \(n_c\) letters gives the falling factorial polynomial. At every
integer z it is divisible by \(n_c!\) for each corresponding factor,
including negative z by generalized binomial coefficients. Thus the
product is divisible by \(|\Gamma|\).

For \(\eta=1\), the reference contribution is its true distinct
count, divisible by \(|\Gamma|\). For \(\eta=-1\) each permutation
has the same combined sign \((-1)^{k-1}\). Each reference tuple x
now contributes up to this sign the product of the factorials of
its value multiplicities. This product is divisible by its stabilizer
size in \(\Gamma\). Summing over each orbit again gives a multiple
of \(|\Gamma|\). The phase theorem gives integer predictions, and
\(\gcd(N,|\Gamma|)=1\), so \(|\Gamma|\mid V^*\).

### Positivity and available space

At a prime the counts are genuine. For a composite, \(k<\sqrt N\).
Each nonprincipal Fourier term has magnitude at most
\(N^{(h-1)/2}\), so
\[
 |A_h^*-L^h/N|\le N^{(h-1)/2}.
\]
Using the same cycle sum with absolute values gives rising factorials,
\[
 |V^*-P(L)/N|\le\frac1{\sqrt N}
               \prod_c(\sqrt N)^{\overline{n_c}} .
\]
For \(k\ge2\) and \(\sqrt N>16m^2\), true throughout the target grid,
\[
 \frac{P(L)}{\prod_c(\sqrt N)^{\overline{n_c}}}
 \ \ge\left(\frac{L-\sqrt N}{2\sqrt N}\right)^k
 \ \ge\left(\frac{\sqrt N}{4m}\right)^k>\sqrt N .
\]
Consequently \(0<V^*<2P(L)/N<P(L)\). With one coordinate the weight
already determines the unique possible phase. These results let each
equality pattern pass its own integer, capacity and permutation
checks. Simultaneous realization by one addition law across all
predicted tuples remains a separate question.

## Reduced checks

The replay used \(65,257,1025,5185,4097,16777217\). It checked 404
denominators in X through three places beyond each first failure.
Direct exponentiation in T confirmed each first failure. In 42 field tests
all 1,152 projective parameters with finite nonzero image were checked.
All 228 missing roots occurred in the six tests with a common divisor.
The Fourier predictions were inverted directly and checked against
independently counted field tuples. All 2,368 symmetry counts passed,
including 1,092 with a nontrivial group and 472 with weights
greater than one and coprime to N.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_principal.py
~~~
