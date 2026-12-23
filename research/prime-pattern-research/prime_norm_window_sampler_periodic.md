# Scores with unrelated periods after TF32

On one [300-row cubic draw](prime_norm_window_sampler_cubic.md),
three proposals from the class below have probability below
**.465392** of including a prime. The bound increases to **.488494**
with .02 expected total error in the nomination probabilities.
For a threshold on normalized mixtures of 64-bit rational phases
with absolute margin at least \(1/48\), the three-proposal bound
falls below **.00000383**. These are unconditional arithmetic
ceilings with free computation and verification.

The selector may deliberately align the frequencies, use arbitrarily
many distinct denominators, and choose functions after inspecting
complete TF32 strike lists on up to eight rows. The bound charges
each periodic term separately. The least common multiple across
the whole sum can exceed the candidate size.

## Scope of the comparison

Reveal seven of the eight cubic coefficients and the wrap decisions
as in the [intercept calculation](prime_norm_window_sampler_observe.md).
The remaining random intercept \(x=a_0\) is uniform on \([0,L)\)
with \(L=2^{219000000}-3\), or \(2^{219000000}(1-2^{-64})\)
conditional on passing the coefficient guard. There are at most
300 wrap intervals. Inside each, every slot has known form
\(n_t=A_t+mx\) with the [original wheel](prime_norm_window_sampler_bulk.md)
supported on primes through \(W=2^{20}\).

For a target \(t\), write \(Q_t\in[0,1]\) for the probability of
nominating it on the given input. A list rule uses its inclusion
probabilities. If there is only pass/fail feedback, use the list
from the all-failure path. Every first success belongs to that list.
Allow a nonnegative approximation \(F_t\) with
\[
             \sum_t\mathbb E|Q_t-F_t|\le\Delta .
\]
This is total error over the whole draw, including discarded
positions. When the rule only acts on TF32 survivors, include the
survival indicator in the gate. The bound applies separately to
each target, so its choice of rows may be different.

Freeze independent coins and training as needed. Give the gate
the full struck-position lists, including blanks, at
\(W<p\le2^{32}\) on up to eight rows. Rows may be chosen
adaptively using earlier lists and the fixed data. For an ordered
row tuple and a transcript \(T\) on it, allow the gate to be
\[
    f_T(x)=\sum_j g_{T,j}(x),\qquad
    g_{T,j}(x+r_j)=g_{T,j}(x),\qquad
    \sum_j r_j\|g_{T,j}\|_\infty\le 2^{10000000}.               \tag{1}
\]
The functions and periods can depend on the tuple, transcript,
target, wrap interval and fixed data. Terms can be signed. Require
\(|f_T(x)|\le1\) throughout the interval, including where \(T\)
is inconsistent with \(x\), and \(F_t=f_{T(x)}(x)\ge0\) on the
real input. Every prime dividing any \(r_j\) must be at most
\(2^R\), with \(32\le R\le8000000\). A decimal or binary table,
a rational trigonometric phase, and any function of several
label residues at one modulus are all periodic terms. For instance
an integer polynomial in several labels divided by \(r\) inside
a cosine has period dividing \(r\) in the intercept.

The representation applies to the **final gate**, including
selection, normalization and any tie rule. A bound on the raw
scores alone gives no such guarantee for a sorted shortlist.
Extra information from the other rows has to fit (1). A general
function of the entire 300-row TF32 bitmap would need a separate
argument.

## A square independent of the score periods

Set \(Y=2^R,\ D=2^{92000000}\). Take squarefree \(d\le D\)
supported only on primes above \(Y\), including \(d=1\), and put
\[
     G=\sum_d1/\varphi(d),\qquad
     S(n)=\left(\frac1G\sum_d\frac{\mu(d)c_d(n)}{\varphi(d)}\right)^2
         =\left(\sum_d\lambda_d[d\mid n]\right)^2 .
\]
Here \(c_d\) is the Ramanujan sum. All candidate primes exceed
\(D\) and have \(S=1\). Orthogonality on a full period gives
\(\sum_{d,e}\lambda_d\lambda_e/[d,e]=1/G\), with \([d,e]\)
the least common multiple. Expanding each \(1-p[p\mid n]\)
in \(\mu(d)c_d(n)\) gives
\[
     \lambda_d=\frac{\mu(d)d}{G\varphi(d)}
                 \sum_{\substack{b\le D/d\\(b,d)=1}}1/\varphi(b),
\]
where \(b\) uses the same squarefree support. In \(G\), combine
each such \(b\) with every divisor of \(d\) to see
\(|\lambda_d|\le1\). The
[harmonic lower bound](prime_norm_window_sampler.md) and
[Rosser–Schoenfeld estimate](quadratic_line_radius_strip_square_budget.md)
give
\[
    G\ge\log D\prod_{p\le Y}(1-1/p),\qquad
    1/G\le c=1.784\,R/92000000 .                             \tag{2}
\]

For a product \(q\) of trial primes, enforce a prescribed residue
of \(x\bmod q\) in a wrap interval \(I\), writing \([I]\) for
its membership indicator. Multiply by a single
periodic term \(g(x)\) of period \(r\). After fixing one of the
\(r\) residues, compatible inputs form a clipped progression of
step \([r,q]\). This works even if \(r,q\) overlap. For each
\(d,e\) in the square, \(m[r,q]\) is a unit modulo \([d,e]\).
The actual number of divisibility hits differs from the progression
length divided by \([d,e]\) by less than one. Summing terms gives
\[
   \left|\mathbb E\big([I][x=u\bmod q]g(x)(S(n_t)-1/G)\big)\right|
             \le r\|g\|_\infty D^2/L .                        \tag{3}
\]
The expectation divides by the full \(L\). This is where a
product of periods across the sum is avoided.

## Substituting the complete trial transcript

Fix eight rows, padding shorter sequences. For every trial prime,
the observed list is blank or determined by a single residue of
\(x\), with at most \(s=8\cdot32767\) choices producing a
nonempty list. Simultaneous strikes still give only one such
residue. Represent a transcript by the set \(T\) of its positive
prime and residue pairs. Assign zero to invalid records, including
those whose replay would choose a different row sequence.
Summing over at most \(300^8\) sequences then gives the real gate
once. This extension is applied separately on each wrap interval.

Let \(k=800000\). Replace \(f_T\) by its truncated finite differences
\[
     B_T(x)=\sum_{\substack{J\subseteq T\\ |J|<k}}
              \sum_{U\subseteq J}(-1)^{|J|-|U|} f_U(x).
\]
For \(|T|<k\) this is exact. For \(h=|T|\ge k\) the coefficient
of an individual \(f_U\) of size \(i<k\) has magnitude
\(\binom{h-i-1}{k-i-1}\le\binom{h-i}{k-i}\), by the alternating
binomial sum. Hence
\[
       |B_T-f_T|\le 1+(2^k-1)\binom hk\le 2^k\binom hk=:E_T .
\]
Each event \(J\subseteq T\) is a single residue condition by CRT.
In expanding \(B_T\) and \(E_T\), the total number of terms
counting the signs and multiplicities is bounded by
\[
   J_*=\sum_{i=0}^{k} \binom{2^{28}}i(2s)^i
       \le(k+1)(2e\,2^{28}s/k)^k <2^{23201000}.
\]
The number of trial primes is below \(2^{28}\) by the
[prime count](prime_norm_window_sampler_cubic.py).

The [TF32 product](prime_norm_window_sampler_occupancy.md)
gives \(\sum_{W<p\le2^{32}}1/p<.472\). For a specified hit set
of size \(k\) the unweighted mass in \(I\) is at most
\(|I|/(Lq)+1/L\). Summing the products of reciprocal primes gives
\[
       \mathbb E\big([I]E_T\big)\le
       (2e\cdot .472s/k)^k + J_*/L < 2^{-190000}.
\]
Equation (3) bounds the centered expectation of \(B_T\) by
\(J_*2^{10000000}D^2/L<2^{-1700000}\). It also applies to
\(E_T\) with unit periodic terms. Since \(S\ge0\), the additional
error from the replacement is at most
\(\mathbb E\big([I]E_T(S+1/G)\big)\), at most \(2\mathbb E\big([I]E_T\big)/G\)
plus the endpoint error for \(E_T\). Thus the large transcripts
are controlled **also under the square weighting**.

There are fewer than \(2^{100}\) combinations of interval,
row sequence and target. On the actual inputs \(F_t\ge0\).
Using \([n_t\text{ prime}]\le S(n_t)\), (2) and the summed
error gives
\[
     \sum_t\mathbb E F_t[n_t\text{ prime}]
             \le c\sum_t\mathbb E F_t + 2^{-200}.              \tag{4}
\]
All comparisons hold conditional on the seven revealed
coefficients. Averaging over those coefficients and independent
coins preserves the inequality.

## Search consequences

Write \(X\) for the expected number of prime nominations and
\(B\) for the expected number of composite nominations. Then
\[
      X\le c(X+B)+(1+c)\Delta+2^{-200}.
\]
For three guesses substitute \(X+B\le3\). For the
[four-stage cascade](prime_norm_window_sampler_cascade.md)
use \(B\le300\cdot .005\) and divide the resulting bound by
\(1-c\). In both cases \(X\) bounds the chance of any success,
including when nominations are dependent or the final rule
discards some of them. No training, feature, or proof cost is
charged.

| \(R\) | \(\Delta\) | Three guesses upper | Cascade upper |
|---:|---:|---:|---:|
| 8,000,000 | 0 | .465392 | .275422 |
| 8,000,000 | .02 | .488494 | .302767 |
| 64 | \(10^{-7}\) | .00000383 | .00000197 |

**Thresholded trigonometric mixtures.** Consider a final decision
\([s(x)\ge0]\) for a weighted sum of cosines of rational phases
with denominators at most \(2^{64}\) and sum of absolute weights
at most one. Arbitrary shifts and the cosine parameters may be
chosen from the fixed data and observed transcript. More generally
the component tables can take any real values in \([-1,1]\).
Let \(p=(1+s)/2\). Both \(p\) and \(1-p\) have representations
with cost in (1) at most \(2^{64}\). Represent the decision by
the probability of a strict majority of \(d=150001\) independent
Bernoulli trials of parameter \(p\).

In products the period divides the product of the individual
periods. The cost is therefore submultiplicative and the set
of allowed prime factors stays fixed. Summing over at most
\(2^d\) patterns bounds the cost by \(2^{65d}\), within (1).
The majority polynomial is bounded in \([0,1]\) even off the
realized transcript. For \(|s|\ge1/48\) the error is at most
\(\exp(-d/(2\cdot48^2))\) by Hoeffding. Over 9,830,100 slots
the expected total is below \(7.17\cdot10^{-8}\). This gives
the last row of the table if the margin holds throughout the
scored population. Otherwise add the expected number of scored
slots inside the margin to the error budget. The polynomial
is used for the proof alone.

**A single randomized vote.** Suppose the probability \(g_t\)
of predicting prime is zero on eliminated positions and is
at least .6 on every prime and at most .4 on every composite
survivor. Assume the prediction probabilities have bounded
extensions in \([0,1]\), and the same deterministic transcript
choice is used when repeating the first call. Let each term have
period at most \(2^R\), with total cost in (1) also at most
\(2^R\). The probability of \(j\) positive independent copies
is \(g_t^j\), of cost at most \(2^{jR}\). For \(jR\le10000000\)
apply (4) to these powers. If \(P\) is the expected number of
primes in the grid,
\[
        P\le\frac{9830100\,c(.4)^j+2^{-200}}
                       {(1-c)(.6)^j}.
\]
At \((R,j)=(64,8)\) this is below .476010, and at
\((333333,30)\) below .333520. Thus such a per-input guarantee
would itself imply a sub-half chance of any prime in the draw.
Both implications also conflict with the
[conditional GRH supply estimate](prime_norm_window_sampler_bulk.md).
The unconditional bounds on the selectors in the table do
not require this supply estimate.

## Verification

The [offline replay](prime_norm_window_sampler_periodic.py)
uses 160-bit intervals and exact rational arithmetic. On 143
toy labels it checked both square expansions, their 1,936 Gram
pairs and the prime bound. It compared 12,216 clipped CRT cells,
including 2,676 overlapping-period cases, and checked a
counterexample when a score period includes a comparison prime.
At joint period 762,300 the 1,716 transcript checks included
287 changes under truncation. Exhaustive sampling of five
individual tables gave 241,056 outcomes matching the majority
polynomial.

Two low-priority M4 runs used 1.00 CPU second and 1.06 summed
wall seconds, peak RSS 72,810,496 bytes. The checks used no
physical labels, predictive holdouts, GPU or Colab.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_periodic.py
~~~
