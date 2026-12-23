# Which moving prime patterns survive in the real dyadic tower?

The small prime \(66\,128\,383\) occurs at \(m=9\) from
\(1+T_1+T_{R/8+2}+T_{R/8+3}\), with \(R=2^m\) and
\(T_j=\zeta^j+\zeta^{-j}\) at a primitive R-th root of unity.
I checked all **288** templates
\[
  1+T_1\pm T_j,\qquad 1+T_1\pm T_j\pm T_k
\]
where the additional indices are distinct, between 2 and \(R/4-1\),
and within three of a multiple of \(R/8\). Write N for the absolute
norm in the maximal real field. For **every \(m\ge10\)** five
templates give \(N=1\) and the other 283 satisfy
\[
                        \log_2 N>R/17>3m .
\]
The two-discriminant certificate needs \(1<N<R^3/2\). Among these
templates at \(m=9\), only the example above falls in that window.
[Construction and certificate](grid_parallel_realnorm.md) · [Replay](grid_real_tower.py)

## Arbitrary coefficients and rational shifts

Here is a wider exclusion. Write \(r=2^b,\ 1\le b<m,\ Q=R/r,\ q=r/2\)
and \(\xi=\zeta^Q\). Let \(\alpha\ne0\) be an algebraic integer in
the maximal real field and N its absolute norm there. Suppose an odd
reindexing \(\zeta\mapsto\zeta^a\) of \(\alpha\), multiplied by a unit
in the full field, equals \(F(\zeta)\) for a Laurent polynomial F
over \(\mathbf Z[\xi]\) of exponent span L. Put \(n=\max(1,qL)\).
Then
\[
 Q\ge 2^{52}(m+1)n^{12}
 \quad\Longrightarrow\quad
 \text{the odd part of N is either 1 or greater than }R^3.
 \tag{1}
\]
This permits the coefficients, the shifts and the number of terms to
vary with the conductor.

For a direct certificate with \(N\ge10^{100000000}\), the size window
requires \(m\ge110730937\). At every such level, (1) covers any integer
linear combination of traces whose indices lie within A of multiples
of \(R/D\), for integers \(A,D\ge1\) with
\[
                             DA\le 2^{8517000}.
\]
Indeed write \(D=2^v t\) with t odd, use the automorphism with exponent t
and take \(b=\max(1,v)\). The new indices are within \(tA\) of
multiples of Q. The inverse powers in a trace give \(L\le 2tA\).
Both r and n are at most \(2DA\). At the minimum m,
\(13\cdot8517001+52+27\le m\) and \(m+1<2^{27}\). The ratio
\(2^m/(m+1)\) increases thereafter.

This bound concerns the odd part of the whole norm. Extracting
individual prime divisors from larger norms and using exponents
without the stated representation are separate questions.

## Removing powers of two

Multiply F by a monomial so its lowest exponent is zero. Divide its
coefficients by their common power of \(1-\xi\), calling the result G.
These changes preserve the odd part of the full norm, which is the
square of the odd part of N. Both fields are totally ramified at two,
with uniformizers \(1-\xi\) and \(1-\zeta\). This follows from the
Eisenstein polynomials obtained by translating the two cyclotomic
polynomials by one. In the full field \(1-\xi\) has valuation Q.

Expand \(G(1+Y)=\sum c_jY^j\). At least one \(c_j\) is a unit at
\(1-\xi\). The nonzero terms at \(Y=\zeta-1\) have valuations
\(Qv_{1-\xi}(c_j)+j\), all distinct since \(L<Q\) by (1). Thus
\[
   v_2\bigl(|\operatorname{Norm}_{\mathbf Q(\zeta)/\mathbf Q}
                   G(\zeta)|\bigr)\le L .
\]

## Bounding the remaining norm

For each odd a modulo r, let \(G_a\) send \(\xi\) to \(\xi^a\) in
the coefficients. Set \(H=\prod_a G_a\in\mathbf Z[X]\) and
\(\mu=\log M(H)\), the natural logarithm of its Mahler measure.
The degree of H is \(qL\le n\). Put \(W=|\operatorname{Norm}G(\zeta)|\)
in the full field. The extensions of each embedding send \(\zeta\)
to the Q roots of \(X^Q-\xi^a\), giving
\[
  W=|\operatorname{lc}H|^Q
       \prod_a\prod_{\beta:\,G_a(\beta)=0}|\beta^Q-\xi^a|.
 \tag{2}
\]
Roots are counted with multiplicity.

If \(\mu=0\), the leading coefficient of G is a unit and every root
is torsion by Kronecker's theorem. An odd prime dividing W would force
\(\zeta\) and some root of G to coincide upon reduction at a prime
above it. The order of that root would be divisible by R since
reduction preserves R. Its degree would be at least \(R/2>qL\).
Hence the odd part is one.

Otherwise \(\mu>1/(40n^2)\) by applying the elementary Mahler bound to
a noncyclotomic factor, or using \(\log 2\) for nonunit integer content.
For nonzero \(\beta\) put \(w=\beta\) when \(|\beta|\le1\) and
\(w=1/\beta\) otherwise. Its primitive minimal polynomial divides H
or its reciprocal and has maximum coefficient at most \(2^n e^\mu\).
[Mahler estimate](principal_norm.md#an-elementary-mahler-measure-estimate)

For a nontorsion root take j nearest to \(R\arg(w)/(2\pi)\). The
linear form \(\Lambda=R\log w-2j\log(-1)\ne0\) uses principal logs.
The two-logarithm bound with heights \(\exp(\mu+n),e\), degree at
most n and coefficient bound \(2R\) gives
\[
  \log|\Lambda|>-C,\qquad C=(32n)^8(\mu+n)(m+1).
\]
Here \(\log(2R)<m+1\).
[Baker–Wüstholz, Theorem 7 in Ouaknine and Worrell](https://arxiv.org/pdf/1309.1550v3#page=16)

Since \(\operatorname{Re}\Lambda\le0\) and
\(|\operatorname{Im}\Lambda|\le\pi\), the identity for
\(|1-e^{-x+iy}|^2=(1-e^{-x})^2+4e^{-x}\sin^2(y/2)\)
gives \(|1-w^R|\ge\min(1,|\Lambda|)/4\).
Taking the difference of r-th powers gives
\[
 \frac{|\beta^Q-\xi^a|}{\max(1,|\beta|)^Q}
   \ge |1-w^R|/r\ge e^{-C}/(4r).
\]
For a torsion root of order t, \(\varphi(t)\le n\) gives \(t\le2n^2\)
by the prime-power formula for \(\varphi\). Its distance factor in (2)
is at least \(4/(rt)\), since the two roots are distinct and their
quotient has order dividing rt. This also exceeds \(e^{-C}/(4r)\).

Summing over at most n roots, and using \(1<40n^2\mu\), gives
\[
 \log W\ge Q\mu-n(C+\log(4r))
         > Q\mu-2^{47}(m+1)n^{12}\mu
         \ge \tfrac{31}{32}Q\mu .
\]
Subtracting \(L\log 2\) still leaves more than \(Q\mu/2>6m\),
proving (1) after taking the square root.

## Exact cutoff for the 288 templates

Here \(r=8,\ L\le6,\ n\le24\), so (1) applies from \(m=117\)
onward. Every norm in this family is odd since each trace reduces to
zero modulo \(1-\zeta\). The five units have the following identities
after a monomial shift.

* The extra terms \(+T_2,\ +T_3,\ +T_2+T_3\) give
  \(\Phi_5,\ \Phi_5\Phi_6,\ \Phi_7\), respectively.
* The other two are \(\pm(T_{2Q-2}+T_{2Q-1})\). The two shifted
  polynomials are \(X+X^2+X^3\pm i(1+X-X^3-X^4)\).
  Their product is \(\Phi_3^2\Phi_{12}\).

These factors give units by the same order argument as for \(\mu=0\).
For all remaining templates the replay isolates the roots in (2)
using complex balls for \(a=1,3\). The other embeddings are complex
conjugates, canceling the square from the full norm in the log sum.
Repeated squaring evaluates the powers Q with interval error bounds.
The 30,281 comparisons give \(\log_2 N>R/17\) for \(10\le m\le116\).
At \(m=116\) the replay checks \(2\log_2 N-24>0.99Q\). Each root
in (2) contributes at most one bit beyond its Mahler contribution.
Consequently \(\mu>0.99\log2\) for each fixed template. The bound on
W above gives \(\log_2 N>(31/32)(0.99)R/16>R/17\) thereafter.

The replay compares the intervals to 1,152 exact folded norms at
levels 8, 9, 10 and 12. It independently checks 576 trace resultants
at levels 8 and 9 and 84 two-adic valuations by full resultants.
It took 2.04 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_real_tower.py
~~~
