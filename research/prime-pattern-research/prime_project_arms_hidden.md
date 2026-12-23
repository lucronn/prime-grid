# Predicting parity with dispersed missing anchor bits

## Independent completions of the same visible input

Use the **full** [first arm](prime_project_arms.md) with
\(n=2^{22}\) slots on the [23-shift grid](prime_cube_compact.md).
Write \(H=332192808,\ K=2^{166096854},\ B=2^{20}\).
Assume Dirichlet GRH. Give the predictor all the shifts,
denominators, numerators and every anchor bit except a
fixed set of \(b\) arbitrary positions chosen independently
of this draw. The error bound averages over the grid and
anchor. It allows arbitrary computation of these inputs.

Write \(Z(a)\) for the true prime count on this arm,
\(O(a)=[Z(a)\ {\rm odd}]\) and \(\mathcal V\) for the
visible information. Complete the hidden bits twice
independently to obtain \(a,a'\). Put
\(z=E(Z\mid\mathcal V),\ o=E(O\mid\mathcal V)\). Then
\[
 E z^2=E[Z(a)Z(a')],\quad o\le z,\qquad
 \inf\Pr(\text{error on }O)=EO-E(2o-1)_+ .
\]
The independent completions compute an exact second
moment of the posterior. The prime flags can be dependent.
If \(\operatorname{Var}z\le V\) and \(Ez\le1/2-\eta\),
\(\eta>0\), Cauchy–Schwarz gives
\[
 E(2o-1)_+\le E|z-1/2|+E(z-1/2)
                  \le \sqrt{\eta^2+V}-\eta .                \tag{1}
\]

Work first with independent sampled denominators.
Use \(p=m/(\varphi(m)\log X)\) with \(m\) the progression
step, \(X=2^H,\ np\in(.44978575,.44978576)\), and
\(\epsilon=2^{-42},\ \xi=2^{-25}\). The [grid
transfer](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
gives Fourier discrepancy \(\epsilon\) for each rounded
shift against a uniform integer in \([0,Y)\). The
[endpoint bounds](prime_cube_seven.md) give marginal
prime rates in \((1\pm\xi)p\) on intervals of length
\(Y,K,K+Y\) here. A product of two such marginal upper
bounds also fits \((1+\xi)p^2\), using the underlying
single-coordinate relative errors below \(2^{-27}\).
Charge the coupling to distinct denominators and capped
sampling once on the final bounded error probability.

## A common shift smooths the same-slot terms

Let \(D\) be the subset of hidden positions at which
\(a,a'\) differ, \(t=|D|\). Condition on \(D\) and the
bits of \(a\) there. This fixes the ordinary integer
difference \(\delta=a'-a\), leaving \(a\) uniform on
a set \(S\) of size \(K/2^t\). In particular the hidden
positions where the two draws agree are **still fair**.
The law of \(t\) is binomial with parameters \(b,1/2\).
Only \(t=0\) gives zero lag.

For a nonzero lag define
\[
 R(\delta)=\prod_{\ell\mid\delta,\ \ell>B\ {\rm prime}}
             (1-1/\ell)^{-1},\qquad
 A=2(H/83047000)^2p^2+2^{-2600}.
\]
The [two-form sieve](prime_cube_joint.md) bounds the
prime-pair frequency at this lag by \(A R(\delta)\)
on any needed interval of length at least \(Y\).
All labels in the enlarged intervals exceed \(X/2\),
since \(|\delta|<K,\ mK<X/128\). With the larger
wheel the same sieve proof removes all primes through
\(B\) and uses the new \(m/\varphi(m)\).

Every address on the first arm has its arm bit set.
Freeze all shifts except the one on that bit, \(\Delta\).
For a fixed address and lag let \(f_\delta(u)\) be the
product of the two prime indicators at indices \(u\)
and \(u+\delta\), including the frozen displacement.
The desired product is \(f_\delta(a+\Delta)\).
A uniform shift already gives the sieve bound for
each \(a\). For the replacement by the rounded shift,
zero-extend \(f_\delta\) from \([0,K+Y)\) and use
Parseval on the group of length \(2K\). The change
is at most
\[
 \epsilon\frac{\|1_S\|_2\|f_\delta\|_2}{|S|}
 \le \epsilon\sqrt{2^{t+1}A R(\delta)} .                     \tag{2}
\]
This uses the counting norm and the same sieve on
the longer interval. There is no wrap since \(Y<K\).
Thus fixing scattered bits costs a square-root density
factor on the small discrepancy alone. Dropping the
conditions and summing over the signed lags would
inflate the main term.

## Averaging the singular product

Use \(1\le b\le40\). Uniformly \(R(\delta)<1.43\) for
\(0<|\delta|<K\). Indeed split at \(2^y\) and bound
the small primes by the [Rosser–Schoenfeld
products](quadratic_line_radius_strip_square_budget.md).
The log contribution above \(2^y\) is at most
\[
 L_y=\frac{166096854}{y(2^y-1)}.
\]
At \(y=27\) the bound
\[
 \frac{y}{20}\,
 \frac{1+1/(2(y\log2)^2)}{1-1/(2(20\log2)^2)}\,e^{L_y}
 <1.42
\]
suffices. At \(y=32\) the logarithm of the product
bound excluding \(e^{L_y}\) is below .474 and
\(L_y<.00121\).

For each prime \(\ell>B\), character orthogonality
and Hölder over the missing bit positions give
\[
 \Pr(\ell\mid\delta)
 =\frac1\ell\sum_{a=0}^{\ell-1}
     \prod_{i\ {\rm hidden}}\cos^2(\pi a2^i/\ell)
 \le\frac1\ell\sum_{a=0}^{\ell-1}\cos^{2b}(\pi a/\ell)
 =\binom{2b}b4^{-b}=:c_b .
\]
Every \(2^i\) acts by a permutation, and \(b<\ell\)
leaves just the central term in the binomial expansion.
This includes zero lag on the left. On nonzero lags
the secant of the exponential on \([0,\log1.43]\)
gives \(R\le1+1.21\log R\). Consequently
\[
 E[1_{\delta\ne0}R(\delta)]\le S_b=
 \min\{1.43(1-2^{-b}),\
       1-2^{-b}+1.21(.474c_b+.00121)\}.
\]
Combining this with (2), the whole same-slot
contribution to \(E z^2\) is at most
\[
 D_b=n\left[
   2^{-b}(1+\xi)p+A S_b+
   \epsilon\sqrt{2\cdot1.43 A}\,(1.208^b-2^{-b})
          \right].                                        \tag{3}
\]
Here \(E 2^{t/2}=((1+\sqrt2)/2)^b\). For 32 omitted
bits \(S_b<1.05845\) and \(D_b<1.635\cdot10^{-6}\).

## A standalone first-order comparison

For two different addresses freeze all but a separating
shift. Orient them so the shifted one uses \(a'\).
After averaging over \(a\) given \(a'\), the unshifted
indicator \(f\) becomes the conditional average of \(f\)
on its visible-bit cell. This is a contraction in the
counting \(L^2\) norm. For the uniform shift the two
marginal interval bounds apply successively. Parseval
with that contraction bounds the replacement error by
\(\sqrt{1+Y/K}\,(1+\xi)\epsilon p\). The entire
off-diagonal contribution is therefore at most
\[
 C=n(n-1)(1+\xi)(p^2+2\epsilon p)<.202308046 .
\]
Use \(V=C+D_b-((1-\xi)np)^2\) in (1) and
\(\eta=1/2-(1+\xi)np\). The [first-arm sign
calculation](prime_project_arms.md) supplies \(EO>.29651\).
Debit \(4.30\cdot10^{-7}\) for all possible ordinary
extra marks on this arm by the [wheel tail](prime_cube_compact.md),
and \(2^{-35}\) for sampler and transfer slack.
Conservative lower bounds on the resulting average
error for ordinary parity are

| Arbitrary fixed bits omitted | Error above |
| ---: | ---: |
| 8 | .28129 |
| 12 | .29540 |
| 16 | .29641 |
| 20 | .29648 |
| 32 | .296484 |

For example \(b=32\) gives \(V<2.48\cdot10^{-6}\)
and \(\eta>.0502142\). Revealing all but any fixed
32 of a larger missing set can only help the predictor,
so the last line holds for every larger set as well.
The difference from the best constant-zero rule on
true parity is at most the right side of (1). These
calculations concern prediction on the specified draw.
An exact arithmetic reader can use every anchor bit.
